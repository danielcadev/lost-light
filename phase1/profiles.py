"""Empirical comparison against local, similar-brightness recurrent stars."""

from concurrent.futures import ProcessPoolExecutor

import numpy as np
from scipy.ndimage import gaussian_filter, map_coordinates
from scipy.spatial import cKDTree

from science import GX, GY, OUT, PAIRS, jwrite, local, photometry, plates, raw_pixels

R = np.hypot(GX, GY)
AP = R <= 6
CORE = R <= 6.5
METRICS = ["width", "e1", "e2", "core_fraction", "asymmetry", "roughness", "template_error"]
STEPS = np.array([14, 20, 30, 45])
K = 48


def normalize(v):
    ann = (R >= 8) & (R <= 12)
    data = v - np.median(v[:, ann], axis=1)[:, None, None]
    norm = np.sum(data[:, AP], axis=1)
    return (data / np.maximum(norm, 1.0)[:, None, None]).astype("f4"), norm


def centered(plate, raw, patches=None):
    # Linear interpolation is identical for the bank, validation and one-offs.
    images = []
    valid = []
    for start in range(0, len(raw), 512):
        sl = slice(start, start + 512)
        if patches is None:
            values, bad, frac = raw_pixels(plate, raw[sl])
        else:
            values, bad, frac = (part[sl] for part in patches)
        yy = 13 + GY + frac[:, 1, None, None]
        xx = 13 + GX + frac[:, 0, None, None]
        zz = np.broadcast_to(np.arange(len(yy))[:, None, None], yy.shape)
        resampled = map_coordinates(values, (zz, yy, xx), order=1, mode="nearest")
        scaled, norm = normalize(resampled)
        images.append(scaled)
        valid.append((norm > 0) & ~bad[:, R <= 12].any(1) & np.isfinite(scaled).all((1, 2)))
    return np.concatenate(images), np.concatenate(valid)


def features(images):
    pix = images[:, CORE]
    r2 = R[CORE] ** 2
    positive = np.maximum(pix, 0)
    moment = positive @ r2
    width = np.sqrt(moment / (2 * np.maximum(positive.sum(1), 1e-9)))
    e1 = (positive @ (GX[CORE] ** 2 - GY[CORE] ** 2)) / np.maximum(moment, 1e-9)
    e2 = (positive @ (2 * GX[CORE] * GY[CORE])) / np.maximum(moment, 1e-9)
    concentration = images[:, R <= 2.25].sum(1)
    norm = np.maximum(np.linalg.norm(pix, axis=1), 1e-9)
    asymmetric = np.linalg.norm(pix - images[:, ::-1, ::-1][:, CORE], axis=1) / norm
    smoothed = gaussian_filter(images, sigma=(0, 1, 1))
    rough = np.linalg.norm(pix - smoothed[:, CORE], axis=1) / norm
    return np.column_stack([width, e1, e2, concentration, asymmetric, rough])


def embedding(xy, flux):
    return np.c_[xy / 1800.0, np.log(np.maximum(flux, 1.0)) / 0.38]


class Profiles:
    def __init__(self, positions, flux, images):
        self.tree = cKDTree(embedding(positions, flux))
        self.images = images
        self.vectors = features(images)
        self.core = images[:, CORE]

    def template(self, xy, flux):
        # Only for injection experiments, with fixed input flux and no candidate shape information.
        idx = self.tree.query(embedding(xy, flux), k=K, workers=2)[1]
        templates = []
        for start in range(0, len(idx), 128):
            med = np.median(self.images[idx[start : start + 128]], axis=1)
            med *= np.clip((10 - R) / 3, 0, 1)
            med = np.maximum(0, med)
            templates.append(med / np.sum(med[:, AP], axis=1)[:, None, None])
        return np.concatenate(templates)

    def score(self, xy, flux, images):
        distances, neighbors = self.tree.query(embedding(xy, flux), k=K, workers=2)
        vals = features(images)
        z = []
        residual = []
        template = []
        for start in range(0, len(xy), 128):
            sl = slice(start, start + 128)
            idx = neighbors[sl]
            basis = self.core[idx]
            med = np.median(basis, axis=1)
            template.append(med)
            err = np.linalg.norm(basis - med[:, None], axis=2) / np.linalg.norm(basis, axis=2)
            pixels = images[sl][:, CORE]
            err_target = np.linalg.norm(pixels - med, axis=1) / np.maximum(
                np.linalg.norm(pixels, axis=1), 1e-9
            )
            residual.append(err_target)
            controls = np.concatenate([self.vectors[idx], err[:, :, None]], axis=2)
            center = np.median(controls, axis=1)
            scale = 1.4826 * np.median(np.abs(controls - center[:, None]), axis=1)
            test = np.c_[vals[sl], err_target]
            z.append((test - center) / np.maximum(scale, 1e-6))
        z = np.concatenate(z)
        # Width, both ellipticity components and concentration are two-sided.
        # Smoothness, symmetry and agreement with the template have only an upper tail.
        score = np.maximum(abs(z[:, :4]).max(1), z[:, 4:].max(1))
        return (
            score,
            z,
            np.c_[vals, np.concatenate(residual)],
            np.concatenate(template),
            distances[:, -1],
        )


def calibration_scores(scores, snr, keep):
    groups = np.searchsorted(STEPS, snr)
    cuts = []
    for group in range(len(STEPS) + 1):
        selected = scores[(groups == group) & keep]
        if len(selected) < 100:
            raise ValueError(f"Too few controls in group {group} ({len(selected)})")
        cuts.append(np.percentile(selected, [50, 90, 95, 99]))
    return np.array(cuts)


def profile_run(pair):
    label = "-".join(map(str, pair))
    reg = np.load(OUT / f"registration-{label}.npz")
    with plates(pair) as ps:
        for p, q, key in ((ps[0], ps[1], "ia"), (ps[1], ps[0], "ib")):
            n = p.scan.plate
            ids = reg[key]
            rng = np.random.default_rng(n + 785)
            path = OUT / f"oneway-{n}-{q.scan.plate}.npz"
            with np.load(path) as a:
                candidates = a["ids"][a["accepted"]]
                obs = dict(zip(a["columns"], a["values"][a["accepted"]].T))
            train = ids[reg["train"]]
            hold = ids[reg["hold"]]
            tree = cKDTree(p.raw)
            wt = np.sqrt(p.catalog["a"] * p.catalog["b"])
            ref = cKDTree(p.xy[train])
            noise = float(np.load(OUT / f"sky-{n}.npz")["scale"])

            def stars(rows, cap):
                idx = rng.choice(rows, min(len(rows), cap), replace=False)
                idx = idx[tree.query(p.raw[idx], k=2, workers=2)[0][:, 1] > 14]
                widths = local(ref, wt[train], p.xy[idx], k=60)[0]
                phot = photometry(p, p.raw[idx], widths)
                images, good = centered(p, p.raw[idx])
                snr = phot[:, 2] / noise
                good &= (snr >= 8) & (phot[:, 6] == 1) & np.isfinite(snr)
                return idx[good], phot[good, 0], images[good], snr[good]

            base, flux, images, _ = stars(train, 38500)
            bank = Profiles(p.xy[base], flux, images)
            np.savez_compressed(OUT / f"bank-{n}.npz", ids=base, flux=flux)
            valid, flux_v, images_v, snr_v = stars(hold, 22000)
            scores, zv, values_v, _, dist_v = bank.score(p.xy[valid], flux_v, images_v)
            mask = snr_v >= 10
            calibration = mask & (np.arange(len(mask)) % 2 == 0)
            test = mask & ~calibration
            cuts = calibration_scores(scores, snr_v, calibration)
            lim = cuts[np.searchsorted(STEPS, snr_v)]
            flag = scores <= lim[:, 2]
            np.savez_compressed(
                OUT / f"profile-controls-{n}.npz",
                ids=valid,
                snr=snr_v,
                score=scores,
                calibration=calibration,
                test=test,
                cuts=cuts,
                passed=flag,
                z=zv,
                metrics=values_v,
                distance=dist_v,
            )
            stamps, clean = centered(p, p.raw[candidates])
            score, z, metrics, template, d = bank.score(p.xy[candidates], obs["flux_self"], stamps)
            limits = cuts[np.searchsorted(STEPS, obs["snr_detect"])]
            accepted = clean & (score <= limits[:, 2])
            np.savez_compressed(
                OUT / f"profiles-{n}.npz",
                ids=candidates,
                z=z,
                score=score,
                limits=limits,
                metrics=metrics,
                names=METRICS,
                clean=clean,
                passed=accepted,
                core=stamps[:, CORE],
                template=template,
                distance=d,
            )
            summary = dict(
                plate=n,
                template_stars=len(base),
                calibration=int(calibration.sum()),
                test=int(test.sum()),
                test_passed=int(flag[test].sum()),
                n=len(candidates),
                clean=int(clean.sum()),
                accepted=int(accepted.sum()),
                passes_by_percentile=dict(
                    zip(
                        ("50", "90", "95", "99"),
                        (clean[:, None] & (score[:, None] <= limits)).sum(0).tolist(),
                    )
                ),
                thresholds=cuts.tolist(),
                metric_medians=dict(zip(METRICS, np.median(z, axis=0).tolist())),
            )
            jwrite(OUT / f"profile-summary-{n}.json", summary)
            print(
                n,
                len(base),
                int(test.sum()),
                int(flag[test].sum()),
                len(candidates),
                summary["passes_by_percentile"],
                np.round(np.median(z, axis=0), 2),
                flush=True,
            )


if __name__ == "__main__":
    with ProcessPoolExecutor(max_workers=2) as pool:
        list(pool.map(profile_run, PAIRS))
