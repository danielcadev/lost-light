"""Exploratory checks on scan response, stellar shape, and close peak-matched neighbors."""

from concurrent.futures import ProcessPoolExecutor

import numpy as np
from astropy.io import fits
from scipy.spatial import cKDTree

from analyze import read_rows, write_rows
from fetch import DATA, fits_path
from optics import FLUX_LIMIT, RAD_LIMIT, SEP_LIMIT
from scan_inputs import secondary
from science import (
    OUT,
    Plate,
    calibration_at,
    clean_pairs,
    local,
    photometry,
    plates,
    train_split,
    transfer,
)
from synthesis import read


def run(scan):
    n = scan.plate

    def row(kind, column, value):
        return next(
            t for t in read_rows(DATA / f"orthogonal-{kind}.xml") if int(t[column]) == value
        )

    sol = row("solutions", "solution_id", scan.solution)
    archive = row("scans", "scan_id", scan.scan)
    process = row("processes", "process_id", scan.process)
    grid = read_rows(DATA / "orthogonal-pattern.xml")
    records = [r for r in read("audit") if int(r["plate"]) == n]
    with (
        plates([n]) as (a,),
        fits.open(fits_path(scan), memmap=True, do_not_scale_image_data=True) as hdus,
    ):
        b = Plate.read(scan, hdus, sol, archive, process, grid)
        ia, ib = clean_pairs(a, b)
        train, _ = train_split(a.xy[ia])
        tree = cKDTree(a.xy[ia[train]])
        shifts = b.xy[ib[train]] - a.xy[ia[train]]
        widths = [np.sqrt(p.catalog["a"][i] * p.catalog["b"][i]) for p, i in ((a, ia), (b, ib))]
        idx, fc, ratio = transfer(a, b, ia, ib, train, widths)
        phot_tree = cKDTree(a.xy[ia[idx]])
        bw = [v[idx] for v in widths]
        stars = np.load(OUT / f"optical-controls-{n}.npz")
        ids = stars["ids"]
        sel = stars["train"] | stars["test"]
        # Control membership requires detection on both original plates but
        # does not require detection on the re-scan. Do not reuse its fit stars.
        test = stars["test"] & ~np.isin(ids, ia[train])
        targets = stars["targets"]
        assert np.array_equal(ids[targets], [int(r["sep_index"]) for r in records])
        measured = np.r_[np.flatnonzero(test), targets]
        responses = np.full(len(ids), np.nan)
        for batch in range(0, len(measured), 2048):
            take = measured[batch : batch + 2048]
            obs = ids[take]
            xy = a.xy[obs]
            delta, reach = local(tree, shifts, xy)
            other = b.back(xy + delta)
            _, sig, _, r50, _, radius, _, ap = calibration_at(
                phot_tree, bw, xy, fc, ratio, lambda w: photometry(a, a.raw[obs], w)
            )
            bp = photometry(b, other, sig)
            valid = (
                (reach < 500)
                & (radius < 900)
                & b.usable(other)
                & (ap[:, 6] == 1)
                & (bp[:, 6] == 1)
                & (ap[:, 0] > 0)
            )
            responses[take[valid]] = bp[valid, 0] / (ap[valid, 0] * r50[valid])
        pos = stars["xy"]
        current = cKDTree(pos)
        radius = np.linalg.norm(pos - stars["axis"], axis=1)
        f = stars["flux"]
        width = stars["fwhm"]
        peak = a.catalog["peak"][ids]
        np.savez_compressed(
            OUT / f"followup-controls-{n}.npz", ids=ids, peak=peak, test=test, response=responses
        )
        rows = []
        for r, i in zip(records, targets):
            if int(r["rescan_usable"]):
                assert np.isclose(responses[i], float(r["rescan_ratio"]), atol=1e-6)
            near = np.array(current.query_ball_point(pos[i], SEP_LIMIT))
            mask = (
                sel[near]
                & (abs(radius[near] - radius[i]) <= RAD_LIMIT)
                & (abs(np.log10(f[near] / f[i])) <= FLUX_LIMIT)
            )
            matches = near[mask]
            assert len(matches) == int(r["n_test"]) + int(r["n_fit"])
            ref = responses[matches[test[matches]]]
            ref = ref[np.isfinite(ref)]
            center, q05, q95, tail = [np.nan] * 4
            if len(ref) >= 25:
                center, q05, q95 = np.percentile(ref, [50, 5, 95])
                if np.isfinite(responses[i]):
                    tail = (1 + np.sum(abs(ref - center) >= abs(responses[i] - center))) / (
                        1 + len(ref)
                    )
            # Restrict to an approximately 6 arcminute radius and 0.1 mag
            # difference in instrumental peak height. No expansion for sparse bins.
            star = near[sel[near]]
            close = np.linalg.norm(a.xy[ids[star]] - a.xy[ids[i]], axis=1) <= 360
            aligned = abs(2.5 * np.log10(peak[star] / peak[i])) <= 0.1
            local_ids = star[close & aligned & np.isfinite(width[star])]
            w = np.median(width[local_ids]) if len(local_ids) else np.nan
            rows.append(
                dict(
                    id=r["id"],
                    plate=n,
                    scan_controls=len(ref),
                    response=responses[i],
                    response_local=center,
                    response_p05=q05,
                    response_p95=q95,
                    response_tail=tail,
                    peak_controls=len(local_ids),
                    peak_fwhm=w,
                    peak_width_ratio=width[i] / w if len(local_ids) >= 5 else np.nan,
                    peak_sep_ids="|".join(map(str, sorted(ids[local_ids]))),
                )
            )
        print(n, len(rows), np.isfinite(responses[test]).sum(), flush=True)
        return rows


if __name__ == "__main__":
    with ProcessPoolExecutor(max_workers=2) as pool:
        results = list(pool.map(run, secondary()))
    write_rows(OUT / "followup.csv", sum(results, []))
