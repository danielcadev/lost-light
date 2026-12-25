"""Local cross-match of the frozen Gaia DR3 and PS1 DR2 survey grids."""

import csv
import gzip
import json

import astropy.units as u
import numpy as np
from astropy.coordinates import SkyCoord
from astropy.table import Table
from scipy.spatial import cKDTree

from analyze import sha256, write_rows
from fetch import DATA, PAIRS, ROOT, SCANS, tiles
from field_catalogs import FIELD, GKEYS, PKEYS, files, grid, parse
from science import OUT, distribution, from_spatial, jwrite, local, plates, spatial

RADIUS = 4.0
RADII = (2, 3, 4, 6)
# The smaller shifts stay close to the source. The larger ones probe density variations.
THETA = np.arange(16) * np.pi / 8
SHIFTS = np.concatenate([r * np.c_[np.cos(THETA), np.sin(THETA)] for r in (40, 80, 120)])


def combine(survey):
    paths = [p for task in grid(survey) for p in files(task)]
    keys = GKEYS if survey == "gaia" else PKEYS
    tables = []
    for path in paths:
        d = parse(survey, gzip.decompress(path.read_bytes()))
        params = json.loads(path.with_suffix(".json").read_text())
        if len(d[keys[0]]) != params["rows"]:
            raise ValueError("Unexpected row count in " + path.name)
        if survey == "gaia":
            r, d0, size = map(
                float, params["params"]["QUERY"].split("CIRCLE('ICRS',")[1].split(")")[0].split(",")
            )
        else:
            r, d0, size = (params["params"][key] for key in ("ra", "dec", "radius"))
        sep = (
            SkyCoord(d[keys[1]], d[keys[2]], unit="deg").separation(SkyCoord(r, d0, unit="deg")).deg
        )
        if not np.all(sep <= size + 1e-5) or sep.max() < 0.95 * size:
            raise ValueError("Field coverage error in " + path.name)
        tables.append(d)
    raw_ids = np.concatenate([t[keys[0]] for t in tables])
    ids, first = np.unique(raw_ids, return_index=True)
    data = {k: np.concatenate([t[k] for t in tables])[first] for k in keys}
    del tables
    # Completeness check against the older, independently downloaded nine cones.
    checks = {}
    for tile in tiles():
        if survey == "gaia":
            old = Table.read(DATA / f"gaia-{tile}.xml", format="votable")
            key = next(col for col in old.colnames if col.lower() == "source_id")
            check = np.array(old[key], dtype="i8")
        else:
            old = Table.read(DATA / f"ps1-{tile}.csv", format="ascii.fast_csv")
            mags = old["rMeanPSFMag"]
            check = np.array(old["objID"][(mags > 0) & (mags <= 20.5)], dtype="i8")
        checks[tile] = dict(expected=len(check), overlap=int(np.isin(check, ids).sum()))
    manifest = dict(
        cones=len(paths),
        rows=len(raw_ids),
        unique=len(first),
        crosscheck=checks,
        sha256={p.name: sha256(p) for p in sorted(FIELD.glob(survey + "-*"))},
    )
    return data, manifest


def offset(ra, dec, dx, dy):
    # dx is mu_alpha* dt. The cosine factor is already included in pmra.
    center = SkyCoord(ra, dec, unit="deg")
    return center.spherical_offsets_by(dx * u.mas, dy * u.mas)


def xyz(sky):
    return np.ascontiguousarray(sky.cartesian.xyz.value.T)


def arc(chord):
    return np.rad2deg(2 * np.arcsin(np.clip(chord / 2, 0, 1))) * 3600


def unique_match(a, b, radius, isolation):
    # Mutual nearest on the sphere. Additional neighbors are counted in both lists.
    t = cKDTree(b)
    dist, idx = t.query(a, k=2, workers=3)
    back, rev = cKDTree(a).query(b, k=2, workers=3)
    sel = (
        (rev[idx[:, 0], 0] == np.arange(len(a)))
        & (arc(dist[:, 0]) <= radius)
        & (arc(dist[:, 1]) > isolation)
        & (arc(back[idx[:, 0], 1]) > isolation)
    )
    return np.flatnonzero(sel), idx[sel, 0]


def pair_modern(g, p):
    gs = SkyCoord(g["ra"], g["dec"], unit="deg")
    ps = SkyCoord(p["raMean"], p["decMean"], unit="deg")
    pi, gi = unique_match(xyz(ps), xyz(gs), 2, 2)
    years = 2000 + (p["epochMean"] - 51544.5) / 365.25
    good = (
        g["quality"][gi]
        & (years[pi] > 2007)
        & (years[pi] < 2020)
        & (np.hypot(g["pmra"][gi], g["pmdec"][gi]) <= 100)
    )
    gi, pi = gi[good], pi[good]
    dt = years[pi] - g["ref_epoch"][gi]
    predicted = offset(g["ra"][gi], g["dec"][gi], dt * g["pmra"][gi], dt * g["pmdec"][gi])
    agree = predicted.separation(ps[pi]).arcsec <= 0.6
    pi, gi = pi[agree], gi[agree]
    p["gaia_index"] = np.full(len(ps), -1, "i8")
    p["gaia_index"][pi] = gi
    p["epoch_year"] = years
    return len(pi)


def prepare():
    g, gaia = combine("gaia")
    p, ps1 = combine("ps1")
    g["moving"] = np.isfinite(g["pmra"]) & np.isfinite(g["pmdec"])
    g["quality"] = (
        g["moving"] & (g["ruwe"] < 1.4) & (np.hypot(g["pmra_error"], g["pmdec_error"]) < 3)
    )
    if not np.all(g["ref_epoch"] == 2016.0) or not np.all(
        (g["phot_g_mean_mag"] > 0) & (g["phot_g_mean_mag"] <= 20.5)
    ):
        raise ValueError("Gaia range or epoch mismatch")
    gaia["motion"] = int(g["moving"].sum())
    gaia["quality"] = int(g["quality"].sum())
    ps1["paired"] = pair_modern(g, p)
    jwrite(OUT / "references.json", dict(gaia=gaia, ps1=ps1))
    return g, p


def at_epoch(g, p, epoch):
    # Keep sources with unavailable motion as flags, explicitly labeled and excluded from calibration.
    dt = epoch - g["ref_epoch"]
    gs = offset(
        g["ra"],
        g["dec"],
        dt * np.where(g["moving"], g["pmra"], 0),
        dt * np.where(g["moving"], g["pmdec"], 0),
    )
    pi = np.flatnonzero(p["gaia_index"] >= 0)
    gi = p["gaia_index"][pi]
    dt = epoch - p["epoch_year"][pi]
    ps = offset(p["raMean"][pi], p["decMean"][pi], g["pmra"][gi] * dt, g["pmdec"][gi] * dt)
    return gs, ps, pi


def regions(xy, delta):
    radius = np.max(abs(xy), axis=1) / 3600
    d = np.linalg.norm(delta, axis=1)
    return {
        name: distribution(d[mask], delta[mask])
        for name, mask in (
            ("all", radius >= 0),
            ("center", radius < 1),
            ("edge", radius > 2.35),
            ("intermediate", (radius >= 1) & (radius <= 2.35)),
        )
    }


def independent_rows(plate):
    pair = next(q for q in PAIRS if plate.scan.plate in q)
    path = OUT / f"registration-{pair[0]}-{pair[1]}.npz"
    with np.load(path) as reg:
        matched = reg["ia"] if pair[0] == plate.scan.plate else reg["ib"]
        return matched, reg["train"], reg["hold"]


def absolute(plate, g, p, gs, ps, pi):
    # Use the same post-SEP partition for all local fits. No Gaia assumption about
    # membership in APPLAUSE's original WCS training sample.
    matched, train, hold = independent_rows(plate)
    sky = from_spatial(plate.xy[matched])
    vec = xyz(sky)
    gaia = np.flatnonzero(
        g["quality"] & (g["phot_g_mean_mag"] >= 9) & (g["phot_g_mean_mag"] <= 16.5)
    )
    psel = np.flatnonzero((p["rMeanPSFMag"][pi] >= 9) & (p["rMeanPSFMag"][pi] <= 16.5))
    ii, jj = unique_match(vec, xyz(gs[gaia]), 6.0, 8.0)
    gi = gaia[jj]
    use = np.isin(ii, train)
    source = plate.xy[matched[ii[use]]]
    shift = spatial(gs[gi[use]]) - source
    tree = cKDTree(source)
    tests = {}
    output = {
        "train_sep": matched[ii[use]],
        "train_gaia": g["source_id"][gi[use]],
        "train_offset": shift,
    }
    tests["n_fit"] = len(source)

    def record(name, i, ref, modern, ids):
        held = np.isin(i, hold)
        idx = i[held]
        before = sky[idx]
        ref = ref[held]
        orig = modern[held]
        xy = plate.xy[matched[idx]]
        delta, reach = local(tree, shift, xy)
        after = from_spatial(xy + delta)

        def residuals(observed, reference):
            east, north = reference.spherical_offsets_to(observed)
            return np.c_[east.arcsec, north.arcsec]

        raw = residuals(before, ref)
        corrected = residuals(after, ref)
        fixed_epoch = residuals(before, orig)
        tests[name] = {
            "raw": regions(xy, raw),
            "local": regions(xy, corrected),
            "current_epoch": regions(xy, fixed_epoch),
        }
        for k, values in dict(
            sep=matched[idx],
            id=ids[held],
            xy=xy,
            raw=raw,
            corrected=corrected,
            current=fixed_epoch,
            reach=reach,
        ).items():
            output[name + "_" + k] = values

    record("gaia", ii, gs[gi], SkyCoord(g["ra"][gi], g["dec"][gi], unit="deg"), g["source_id"][gi])
    ip, jp = unique_match(vec, xyz(ps[psel]), 6.0, 8.0)
    pid = pi[psel[jp]]
    raw_ps = SkyCoord(p["raMean"][pid], p["decMean"][pid], unit="deg")
    record("ps1", ip, ps[psel[jp]], raw_ps, p["objID"][pid])
    gaia_ps = p["gaia_index"][pid]
    low = np.hypot(g["pmra"][gaia_ps], g["pmdec"][gaia_ps]) < 5
    record("ps1_low", ip[low], raw_ps[low], raw_ps[low], p["objID"][pid[low]])
    np.savez_compressed(OUT / f"absolute-{plate.scan.plate}.npz", **output)
    return tree, shift, tests


def nearby(sky, ids, mags, propagated, quality, targets, original, shifted):
    ref = cKDTree(xyz(sky))
    d, j = ref.query(xyz(targets), k=2)
    d = arc(d)
    dist_raw = arc(ref.query(xyz(original))[0])
    neighbors = j[:, 0]
    shifted_d = arc(ref.query(xyz(shifted), workers=2)[0]).reshape(len(targets), -1)
    return dict(
        id=ids[neighbors],
        mag=mags[neighbors],
        arcsec=d[:, 0],
        second=d[:, 1],
        wcs_arcsec=dist_raw,
        propagated=propagated[neighbors].astype(int),
        quality=quality[neighbors].astype(int),
    ), shifted_d


def plate_match(plate, rows, g, p, gs, ps, pi, ps_now):
    n = plate.scan.plate
    reg, shift, qa = absolute(plate, g, p, gs, ps, pi)
    obs = np.array([int(r["sep_index"]) for r in rows])
    xy = plate.xy[obs]
    environment = np.load(OUT / f"environment-{n}.npz")
    if not np.array_equal(obs, environment["ids"]):
        raise ValueError("Environment IDs disagree")
    traces = environment["metrics"]
    counts = environment["neighbors"]
    fault = environment["suspect"]
    # Shifted positions preserve the field and arcsecond scales, but break the direct association.
    delta, reach = local(reg, shift, xy)
    corr = xy + delta
    fake = from_spatial((corr[:, None, :] + SHIFTS[None, :, :]).reshape(-1, 2))
    targets = from_spatial(corr)
    original = from_spatial(xy)
    pm = ps_now.copy()
    pm[pi] = ps
    gaia, dg = nearby(
        gs, g["source_id"], g["phot_g_mean_mag"], g["moving"], g["quality"], targets, original, fake
    )
    ps1, dp = nearby(
        pm,
        p["objID"],
        p["rMeanPSFMag"],
        p["gaia_index"] >= 0,
        p["gaia_index"] >= 0,
        targets,
        original,
        fake,
    )
    current = arc(cKDTree(xyz(ps_now)).query(xyz(targets))[0])
    if np.max(np.abs(corr)) + 120 >= 3.04 * 3600:
        raise ValueError("Outside survey grid")
    qa["max_target_coverage_deg"] = float(np.max(np.abs(corr)) / 3600)
    for i, r in enumerate(rows):
        r.update(
            trace_score=traces[i, 0],
            trace_angle=traces[i, 1],
            trace_polarity=int(traces[i, 2]),
            unmatched_100=int(counts[i]),
            suspect=int(fault[i]),
            screened=int(int(r["psf95"]) and not fault[i]),
        )
        r.update(
            ra_local=targets.ra.deg[i],
            dec_local=targets.dec.deg[i],
            gaia_fit_radius=reach[i],
            ps1_epoch_arcsec=current[i],
        )
        for survey, d in (("gaia", gaia), ("ps1", ps1)):
            r.update({survey + "_" + k: v[i] for k, v in d.items()})
        r["match_gaia"] = int(gaia["arcsec"][i] <= RADIUS)
        r["match_ps1"] = int(ps1["arcsec"][i] <= RADIUS)
        r["modern_nearest"] = min(gaia["arcsec"][i], ps1["arcsec"][i])
        r["no_modern_4"] = int(r["modern_nearest"] > RADIUS)
        r["priority"] = int(
            int(r["psf50"])
            and not fault[i]
            and int(r["four_plate_isolated"])
            and r["no_modern_4"]
            and int(r["same_flux_recoveries"]) == 12
            and reach[i] < 900
        )
    np.savez_compressed(OUT / f"shifted-{n}.npz", ids=obs, shifts=SHIFTS, gaia=dg, ps1=dp)
    jwrite(OUT / f"absolute-{n}.json", qa)
    print(
        n,
        qa["n_fit"],
        qa["gaia"]["raw"]["all"]["p50"],
        qa["ps1"]["raw"]["all"]["p50"],
        sum(r["no_modern_4"] for r in rows),
        sum(r["priority"] for r in rows),
        flush=True,
    )
    return np.minimum(dg, dp)


def run():
    with open(OUT / "four-plates.csv") as handle:
        candidates = list(csv.DictReader(handle))
    g, p = prepare()
    verification = json.loads((ROOT / "results" / "verification.json").read_text())
    ps_now = SkyCoord(p["raMean"], p["decMean"], unit="deg")
    shifted = []
    results = []
    for s in SCANS:
        gs, ps, pi = at_epoch(g, p, verification[str(s.scan)]["jyear_utc"])
        rows = [r for r in candidates if int(r["plate"]) == s.plate]
        with plates([s.plate]) as (plate,):
            shifted.append(plate_match(plate, rows, g, p, gs, ps, pi, ps_now))
        results.extend(rows)
        del gs, ps
    write_rows(OUT / "candidates.csv", results)
    write_rows(OUT / "typical.csv", [r for r in results if int(r["psf50"])])
    simulated = np.concatenate(shifted)
    distances = np.array([r["modern_nearest"] for r in results])
    counts = []
    for name in ["all", "psf99", "psf95", "psf90", "psf50", "screened"]:
        keep = np.array([name == "all" or int(r[name]) == 1 for r in results])
        for subset in ("all", "four_plate_isolated"):
            use = keep & np.array([subset == "all" or int(r[subset]) == 1 for r in results])
            for radius in RADII:
                matches = (simulated[use] <= radius).sum(0)
                counts.append(
                    dict(
                        profile=name,
                        subset=subset,
                        radius=radius,
                        n=int(use.sum()),
                        matches=int(np.sum(distances[use] <= radius)),
                        mean_shift=float(matches.mean()),
                        p05_shift=float(np.percentile(matches, 5)),
                        p95_shift=float(np.percentile(matches, 95)),
                    )
                )
    write_rows(OUT / "chance.csv", counts)


if __name__ == "__main__":
    run()
