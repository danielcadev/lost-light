"""Plant empirical stars in native pixels and rerun detection and paired selection."""

import json
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace

import numpy as np
import sep
from scipy.ndimage import map_coordinates
from scipy.spatial import cKDTree

from analyze import array_window
from profiles import STEPS, Profiles, centered
from science import (
    ABSENCE_SNR,
    EXPECTED_SNR,
    GX,
    GY,
    OUT,
    PAIRS,
    POS_SNR,
    bins,
    bright_distance,
    calibration_at,
    jwrite,
    local,
    morphology,
    photometry,
    pixel_to_sky,
    plates,
    raw_pixels,
    spatial,
)
from science_extract import CONFIG, FIELDS, make_mask

LEVELS = [0, 5, 8, 10, 12, 15, 20, 30, 45]
TILE = 576
PAD = 48


def visible(p):
    return np.flatnonzero(np.isfinite(p.xy).all(1))


def profile_sets(p, ids, reg, noise):
    n = p.scan.plate
    # Neither the template library nor the controls used to set the PSF thresholds
    # are used to build the artificial stellar profiles.
    with np.load(OUT / f"profile-controls-{n}.npz") as controls:
        pool = np.setdiff1d(ids[reg["hold"]], controls["ids"])
        cuts = controls["cuts"]
    pool = pool[cKDTree(p.raw).query(p.raw[pool], k=2)[0][:, 1] > 14]
    train = ids[reg["train"]]
    w = np.sqrt(p.catalog["a"] * p.catalog["b"])
    sigma = local(cKDTree(p.xy[train]), w[train], p.xy[pool], k=60)[0]
    measured = photometry(p, p.raw[pool], sigma)
    good = (measured[:, 6] == 1) & (measured[:, 2] / noise > 7)
    pool, flux = pool[good], measured[good, 0]
    stamps, ok = centered(p, p.raw[pool])
    injection = Profiles(p.xy[pool[ok]], flux[ok], stamps[ok])
    with np.load(OUT / f"bank-{n}.npz") as ref:
        train = ref["ids"]
        if np.intersect1d(pool, train).size:
            raise ValueError("Overlapping PSF samples")
        detector = Profiles(p.xy[train], ref["flux"], centered(p, p.raw[train])[0])
    return injection, detector, cuts


def planted_signal(model, frac, width, flux):
    yy = 13 + GY - frac[:, 1, None, None]
    xx = 13 + GX - frac[:, 0, None, None]
    zz = np.broadcast_to(np.arange(len(yy))[:, None, None], yy.shape)
    signal = map_coordinates(model, (zz, yy, xx), order=1, mode="constant")
    r2 = (GX - frac[:, 0, None, None]) ** 2 + (GY - frac[:, 1, None, None]) ** 2
    kernel = np.exp(-r2 / (2 * width[:, None, None] ** 2))
    kernel /= kernel.sum((1, 2), keepdims=True)
    mask = r2 <= 36
    measured = np.sum(signal * kernel * mask, (1, 2)) / np.sum(kernel**2 * mask, (1, 2))
    return signal * (flux / measured)[:, None, None]


def sample_tiles(p, rng):
    ny, nx = p.hdu.shape
    axis = (np.arange(9) + 0.5) * 64
    xx, yy = np.meshgrid(axis, axis)
    for j in range(8):
        for i in range(8):
            for trial in range(2):
                # Disjoint half-strata in x. No preference for empty or uncluttered sky.
                x0 = (
                    int(
                        rng.uniform(
                            275 + (i + trial * 0.5) * (nx - 550) / 8,
                            275 + (i + (trial + 1) * 0.5) * (nx - 550) / 8 - TILE,
                        )
                    )
                    - PAD
                )
                y0 = (
                    int(
                        rng.uniform(275 + j * (ny - 550) / 8, 275 + (j + 1) * (ny - 550) / 8 - TILE)
                    )
                    - PAD
                )
                raw = (
                    np.c_[xx.ravel(), yy.ravel()]
                    + [x0 + PAD, y0 + PAD]
                    + rng.uniform(-10, 10, (81, 2))
                )
                levels = rng.permutation(np.tile(LEVELS, 9))
                yield x0, y0, raw, levels


def plant_extract(a, x0, y0, raw, signal):
    size = TILE + 2 * PAD
    v, bad = array_window(a.hdu, x0, y0, x0 + size, y0 + size)
    ny, nx = a.hdu.shape
    px, py = np.rint(raw - [x0, y0]).astype(int).T
    # Emulsion is negative in these scans. Only the in-memory copy receives light.
    yy = py[:, None, None] + GY
    xx = px[:, None, None] + GX
    v[yy, xx] -= signal
    invalid = bad | (v <= 0) | (v >= 65520)
    mask = make_mask(v, invalid, x0, y0, nx, ny, a.fixed)
    v *= -1
    data = v.copy()
    data[mask] = np.median(data[~mask])
    bg = sep.Background(data, mask=mask, bw=64, bh=64)
    rms = bg.rms()
    obj = sep.extract(
        data - bg.back(),
        CONFIG["threshold_sigma"],
        err=rms,
        mask=mask,
        minarea=CONFIG["minarea"],
        deblend_nthresh=32,
        deblend_cont=0.005,
    )
    points = np.c_[obj["x"], obj["y"]] + [x0, y0]
    d, idx = cKDTree(points).query(raw, k=2)
    found = d[:, 0] <= 3
    subset = obj[idx[found, 0]]
    coords = points[idx[found, 0]]
    x, y = np.rint(coords - [x0, y0]).astype(int).T
    yq = y[:, None, None] + GY
    xq = x[:, None, None] + GX
    cat = np.column_stack([subset[k] for k in FIELDS] + [rms[y, x]])
    cat[:, :2] = coords
    return found, cat, v[yq, xq], invalid[yq, xq], coords - np.rint(coords), d[found, 0]


def simulate(a, b, reg, ia, ib, noise_a, noise_b, generator, bank, cuts, err, qa):
    n = a.scan.plate
    label = f"{n}-{b.scan.plate}"
    rng = np.random.default_rng(6721 + n)
    train = reg["train"]
    register = cKDTree(a.xy[ia[train]])
    translation = b.xy[ib[train]] - a.xy[ia[train]]

    def predict(xy):
        shift, reach = local(register, translation, xy)
        return xy + shift, reach

    calibration = np.load(OUT / f"transfer-{label}.npz")
    tc = calibration["idx"]
    ct = cKDTree(a.xy[ia[tc]])
    widths = [
        np.sqrt(p.catalog["a"][ids[tc]] * p.catalog["b"][ids[tc]]) for p, ids in ((a, ia), (b, ib))
    ]
    results = []
    hits = []
    for tile, (x0, y0, raw, levels) in enumerate(sample_tiles(a, rng)):
        xy = spatial(pixel_to_sky(a.wcs, *a.pattern.transform(*raw.T)))
        valid = np.isfinite(xy).all(1) & a.usable(raw)
        valid[valid] = b.usable(b.back(predict(xy[valid])[0]))
        if not valid.any():
            continue
        xy, raw, levels = xy[valid], raw[valid], levels[valid]
        sigma = local(ct, widths[0], xy, k=60)[0]
        input_flux = levels * err
        model = generator.template(xy, np.maximum(input_flux, err * 5))
        signal = planted_signal(model, raw - np.rint(raw), sigma, input_flux)
        found, *info = plant_extract(a, x0, y0, raw, signal)
        results.append(np.c_[raw, levels, np.full(len(raw), tile), found])
        hits.append(info)
    sample = np.concatenate(results)
    rows, values, bad, frac, displacement = [np.concatenate(col) for col in zip(*hits)]
    cat = dict(zip(FIELDS + ["rms"], rows.T))
    raw = rows[:, :2]
    xy = spatial(pixel_to_sky(a.wcs, *a.pattern.transform(*raw.T)))
    valid = np.isfinite(xy).all(1)
    idx = np.flatnonzero(sample[:, 4])[valid]
    raw, xy = raw[valid], xy[valid]
    patches = (values[valid], bad[valid], frac[valid])
    synthetic = replace(
        a, rows=rows[valid], raw=raw, xy=xy, catalog={k: v[valid] for k, v in cat.items()}
    )
    pred, reach = predict(xy)
    opposite = b.back(pred)
    dist = cKDTree(b.xy[visible(b)]).query(pred)[0]
    nearby = cKDTree(a.xy[visible(a)])
    prior = nearby.query(spatial(pixel_to_sky(a.wcs, *a.pattern.transform(*sample[idx, :2].T))))[0]
    unmatched = b.usable(opposite) & (dist > 4) & (prior > 4)
    sa, sb, r10, _, _, radius, ij, fa = calibration_at(
        ct,
        widths,
        xy,
        calibration["flux"],
        calibration["ratio"],
        lambda sigma: photometry(a, raw, sigma, patches=patches),
    )
    fb = photometry(b, opposite, sb, test_offsets=True)
    shape = morphology(synthetic, np.arange(len(raw)), ia[tc], ij, nearby.query(xy)[0], reference=a)
    snr = fa[:, 2] / noise_a
    good = (fa[:, 6] == 1) & (fb[:, 6] == 1) & (snr >= POS_SNR) & (fa[:, 4] < 2.8)
    expected = fa[:, 0] * r10 / fb[:, 1] / noise_b
    depth = (expected >= EXPECTED_SNR) & (radius < 900)
    blank = fb[:, 3] / noise_b < ABSENCE_SNR
    registration = (reach < 500) & (np.array([qa["cells"][int(c)]["p95"] for c in bins(xy)]) < 3)
    alone = np.minimum(bright_distance(a, raw), bright_distance(b, opposite)) > 22
    with np.load(OUT / f"oneway-{label}.npz") as original:
        clump = cKDTree(a.raw[original["ids"]]).query_ball_point(raw, 25, return_length=True)
    before = unmatched & shape & good & depth & blank & registration & alone & (clump <= 2)
    stamps, clean = centered(a, raw, patches)
    passed = np.zeros(len(raw), bool)
    core = np.zeros(len(raw), bool)
    select = np.flatnonzero(before & clean)
    score = bank.score(xy[select], fa[select, 0], stamps[select])[0]
    limits = cuts[np.searchsorted(STEPS, snr[select])]
    passed[select] = score <= limits[:, 2]
    core[select] = score <= limits[:, 0]
    data = np.zeros((len(sample), 6))
    data[idx] = np.c_[prior > 4, unmatched, before, passed, core, displacement[valid]]
    data[sample[:, 4] == 0, -1] = np.nan
    output = np.c_[sample, data]
    names = [
        "x",
        "y",
        "level",
        "tile",
        "sep",
        "new",
        "unmatched",
        "initial",
        "profile95",
        "profile50",
        "centroid_px",
    ]
    np.savez_compressed(OUT / f"injections-{n}.npz", values=output, columns=names, scale=err)
    table = []
    for level in LEVELS:
        rows = output[output[:, 2] == level]
        item = dict(level=level, n=len(rows), input_flux=level * err)
        for k in (4, 7, 8, 9):
            item[names[k]] = int(rows[:, k].sum())
        item["new"] = int((rows[:, 4] * rows[:, 5]).sum())
        table.append(item)
    return table


def counterpart_test(a, b, noise, library, reg):
    # Add stars to the *comparison* exposure at the predicted locations, displaced
    # by a locally sampled held-out astrometric residual, and repeat the forced fit.
    rng = np.random.default_rng(387 + a.scan.scan)
    data = np.load(OUT / f"oneway-{a.scan.plate}-{b.scan.plate}.npz")
    vals = dict(zip(data["columns"], data["values"][data["accepted"]].T))
    xy = np.c_[vals["other_x"], vals["other_y"]]
    positions = spatial(pixel_to_sky(b.wcs, *b.pattern.transform(*xy.T)))
    local_bins = bins(positions)
    width = vals["local_sigma_other"]
    predicted = vals["flux_self"] * vals["gain_p10"]
    library_psf = library.template(positions, predicted)
    signal_results = []
    before, bad, frac = raw_pixels(b, xy)
    sign = 1 if a.scan.plate in (9307, 9285) else -1
    cells, delta = reg["cell"], reg["hold_after"]
    for repeat in range(12):
        shifts = np.zeros_like(xy)
        for c in np.unique(local_bins):
            sel = local_bins == c
            shifts[sel] = sign * delta[rng.choice(np.flatnonzero(cells == c), int(sel.sum()))]
        shifted = b.back(positions + shifts)
        add = planted_signal(library_psf, shifted - np.rint(xy), width, predicted)
        v = before + add
        fit = photometry(b, xy, width, test_offsets=True, patches=(v, bad | (v >= 0), frac))
        measured = np.where(fit[:, 6] == 1, fit[:, 3] / noise, np.nan)
        signal_results.append(measured)
    snr = np.array(signal_results).T
    np.savez_compressed(
        OUT / f"counter-test-{a.scan.plate}.npz", ids=data["ids"][data["accepted"]], snr=snr
    )
    return dict(
        n=len(snr),
        trials=int(snr.size),
        recovered=int(np.sum(snr >= ABSENCE_SNR)),
        masked=int(np.sum(~np.isfinite(snr))),
        all_passed=int(np.all(snr >= ABSENCE_SNR, axis=1).sum()),
    )


def run(pair):
    label = "-".join(map(str, pair))
    qa = json.loads((OUT / f"pair-{label}.json").read_text())
    with plates(pair) as (a, b), np.load(OUT / f"registration-{label}.npz") as reg:
        ia, ib = reg["ia"], reg["ib"]
        for p, q, i, j in ((a, b, ia, ib), (b, a, ib, ia)):
            n = p.scan.plate
            sky = qa["sky"][str(n)]
            other = qa["sky"][str(q.scan.plate)]
            library, bank, cuts = profile_sets(p, i, reg, sky["noise"])
            result = simulate(
                p,
                q,
                reg,
                i,
                j,
                sky["noise"],
                other["noise"],
                library,
                bank,
                cuts,
                sky["empirical_error"][1],
                qa["astrometry"],
            )
            check = counterpart_test(q, p, sky["noise"], library, reg)
            jwrite(
                OUT / f"sensitivity-{n}.json",
                dict(
                    plate=n,
                    source_profile_count=len(library.images),
                    trials=result,
                    companion_for=q.scan.plate,
                    counterpart=check,
                ),
            )
            print(n, [r["profile95"] for r in result], check, flush=True)


if __name__ == "__main__":
    with ProcessPoolExecutor(max_workers=2) as pool:
        list(pool.map(run, PAIRS))
