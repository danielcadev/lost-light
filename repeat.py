"""Use an independent perpendicular digitization of each physical plate."""

import csv
from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from astropy.io import fits
from scipy.spatial import cKDTree

from analyze import image_check, read_rows, write_rows
from fetch import DATA, fits_path
from optics import margin
from scan_inputs import secondary
from science import (
    OUT,
    Plate,
    calibration_at,
    clean_pairs,
    distribution,
    jwrite,
    local,
    noise_controls,
    photometry,
    pixel_to_sky,
    plates,
    spatial,
    train_split,
    transfer,
)
from science_extract import extract


def measure(a, b, entries, noise, ia, ib, train, hold, shifts, tree, widths):
    n = a.scan.plate
    # Estimate the response of the second digitization from training stars alone.
    idx, fc, ratio = transfer(a, b, ia, ib, train, widths)
    phot_tree = cKDTree(a.xy[ia[idx]])
    bw = [v[idx] for v in widths]
    rng = np.random.default_rng(n + 872)
    hold = rng.choice(hold, min(hold.size, 6500), replace=False)
    raw = np.array(
        [
            (r["x"], r["y"]) if int(r["plate"]) == n else (r["other_x"], r["other_y"])
            for r in entries
        ],
        float,
    )
    raw = np.vstack((raw, a.raw[ia[hold]]))
    xy = spatial(pixel_to_sky(a.wcs, *a.pattern.transform(*raw.T)))
    delta, reach = local(tree, shifts[train], xy)
    prediction = xy + delta
    other = b.back(prediction)
    finite = np.isfinite(b.xy).all(1)
    dist = cKDTree(b.xy[finite]).query(prediction)[0]
    _, sig, r10, r50, _, radius, _, ap = calibration_at(
        phot_tree, bw, xy, fc, ratio, lambda w: photometry(a, raw, w)
    )
    bp = photometry(b, other, sig, test_offsets=True)
    naa = float(np.load(OUT / f"sky-{n}.npz")["scale"])
    valid = (
        (reach < 500) & (radius < 900) & b.usable(other) & (bp[:, 6] == 1) & np.isfinite(bp[:, 3])
    )
    expected = ap[:, 0] * r10 / (bp[:, 1] * noise)
    recovered = valid & (dist <= 4) & (bp[:, 3] / noise >= 5)
    absent = valid & (dist > 4) & (bp[:, 3] / noise < 3.5) & (expected >= 10)
    rows = []
    for k, row in enumerate(entries):
        rows.append(
            dict(
                id=row["id"],
                role="source" if int(row["plate"]) == n else "companion",
                plate=n,
                scan=b.scan.scan,
                x=other[k, 0],
                y=other[k, 1],
                scanner_margin=margin(b, other)[k],
                fit_radius=reach[k],
                cal_radius=radius[k],
                usable=int(valid[k]),
                sep_arcsec=dist[k],
                flux=bp[k, 0],
                error=bp[k, 1] * noise,
                snr=bp[k, 2] / noise,
                snr_max=bp[k, 3] / noise,
                expected=expected[k],
                ratio=bp[k, 0] / (ap[k, 0] * r50[k]) if ap[k, 0] > 0 else np.nan,
                recovered=int(recovered[k]),
                absent=int(absent[k]),
            )
        )
    ctl = (
        (np.arange(len(raw)) >= len(entries))
        & valid
        & (ap[:, 6] == 1)
        & (ap[:, 2] / naa >= 10)
        & (expected >= 10)
    )
    result = dict(
        n=int(ctl.sum()),
        recovered=int(recovered[ctl].sum()),
        absent=int(absent[ctl].sum()),
        gain=np.percentile(ratio, [10, 50, 90]).tolist(),
    )
    return rows, result


def run(scan):
    n = scan.plate
    sol = next(
        r
        for r in read_rows(DATA / "orthogonal-solutions.xml")
        if int(r["solution_id"]) == scan.solution
    )
    archive = next(
        r for r in read_rows(DATA / "orthogonal-scans.xml") if int(r["scan_id"]) == scan.scan
    )
    process = next(
        r
        for r in read_rows(DATA / "orthogonal-processes.xml")
        if int(r["process_id"]) == scan.process
    )
    grid = read_rows(DATA / "orthogonal-pattern.xml")
    with open(OUT / "four-plates.csv") as f:
        targets = [r for r in csv.DictReader(f) if n in (int(r["plate"]), int(r["compare"]))]
    with (
        plates([n]) as (a,),
        fits.open(fits_path(scan), memmap=True, do_not_scale_image_data=True) as hdus,
    ):
        if hdus[0].header["DATE-AVG"] != a.hdu.header["DATE-AVG"]:
            raise ValueError("Different exposure timestamps")
        from analyze import scan_geometry

        official = scan_geometry(scan, sol, archive)[0]
        provenance = image_check(scan, hdus[0], archive, official)
        if provenance["native_wcs_max_separation_arcsec"] > 0.001:
            raise ValueError("Disagreement in secondary WCS")
        extract(scan)
        b = Plate.read(scan, hdus, sol, archive, process, grid)
        ia, ib = clean_pairs(a, b)
        train, hold = train_split(a.xy[ia])
        shifts = b.xy[ib] - a.xy[ia]
        tree = cKDTree(a.xy[ia[train]])
        prediction, _ = local(tree, shifts[train], a.xy[ia[hold]])
        residual = shifts[hold] - prediction
        ast = distribution(np.linalg.norm(residual, axis=1), residual)
        widths = [np.sqrt(p.catalog["a"][i] * p.catalog["b"][i]) for p, i in ((a, ia), (b, ib))]
        sky = noise_controls(
            b, ib[train], widths[1][train], destination=OUT / f"sky-rescan-{n}.npz"
        )
        rows, control = measure(
            a, b, targets, sky["noise"], ia, ib, train, hold, shifts, tree, widths
        )
        write_rows(OUT / f"rescan-{n}.csv", rows)
        status = dict(
            plate=n,
            scan=scan.scan,
            process=scan.process,
            solution=scan.solution,
            verification=provenance,
            n_sep=len(b.raw),
            astrometry=ast,
            noise=sky,
            controls=control,
        )
        jwrite(OUT / f"rescan-{n}.json", status)
        print(
            n,
            scan.scan,
            control,
            ast["p95"],
            sum(r["recovered"] for r in rows if r["role"] == "source"),
            flush=True,
        )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--plates", nargs="+", type=int)
    args = parser.parse_args()
    scans = [s for s in secondary() if not args.plates or s.plate in args.plates]
    with ProcessPoolExecutor(max_workers=2) as pool:
        list(pool.map(run, scans))
