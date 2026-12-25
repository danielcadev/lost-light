"""Measure each preliminary candidate on both plates from the other observing night."""

import numpy as np
from scipy.spatial import cKDTree

from analyze import write_rows
from science import (
    OUT,
    SCANS,
    clean_pairs,
    distribution,
    jwrite,
    local,
    photometry,
    plates,
    train_split,
)


def candidate_table(a, b):
    n = a.scan.plate
    path = OUT / f"oneway-{n}-{b.scan.plate}.npz"
    with (
        np.load(path) as orig,
        np.load(OUT / f"profiles-{n}.npz") as ps,
        np.load(OUT / f"counter-test-{n}.npz") as test,
    ):
        take = orig["accepted"]
        ids = orig["ids"][take]
        if not (np.array_equal(ids, ps["ids"]) and np.array_equal(ids, test["ids"])):
            raise ValueError("Candidate IDs disagree")
        rows = []
        obs = orig["values"][take]
        q = ps["score"]
        limits = ps["limits"]
        clean = ps["clean"]
        z = ps["z"]
        successes = (test["snr"] >= 3.5).sum(1)
        for k, i in enumerate(ids):
            row = dict(id=f"LL{n}-{i:06d}", plate=n, compare=b.scan.plate, sep_index=int(i))
            row.update(dict(zip(orig["columns"], obs[k])))
            row.update(
                psf_clean=int(clean[k]),
                psf_score=q[k],
                psf95_limit=limits[k, 2],
                psf50_limit=limits[k, 0],
            )
            for j, quantile in enumerate([50, 90, 95, 99]):
                row[f"psf{quantile}"] = int(clean[k] and q[k] <= limits[k, j])
            row.update({"z_" + str(name): value for name, value in zip(ps["names"], z[k])})
            row.update(same_flux_recoveries=int(successes[k]))
            rows.append(row)
    return ids, rows


def measure(a, c, ids):
    ia, ic = clean_pairs(a, c)
    train, hold = train_split(a.xy[ia])
    shifts = c.xy[ic] - a.xy[ia]
    tree = cKDTree(a.xy[ia[train]])
    pred, _ = local(tree, shifts[train], a.xy[ia[hold]])
    residuals = shifts[hold] - pred
    qa = distribution(np.linalg.norm(residuals, axis=1), residuals)
    xy = a.xy[ids]
    delta, reach = local(tree, shifts[train], xy)
    positions = xy + delta
    raw = c.back(positions)
    finite = np.isfinite(c.xy).all(1)
    nearest = cKDTree(c.xy[finite]).query(positions)[0]
    w = np.sqrt(c.catalog["a"] * c.catalog["b"])
    width, _ = local(tree, w[ic[train]], xy, k=60)
    phot = photometry(c, raw, width, test_offsets=True)
    noise = float(np.load(OUT / f"sky-{c.scan.plate}.npz")["scale"])
    usable = c.usable(raw) & (reach < 500) & (phot[:, 6] == 1) & np.isfinite(phot[:, 3])
    measured = dict(
        plate=np.full(len(xy), c.scan.plate),
        x=raw[:, 0],
        y=raw[:, 1],
        usable=usable.astype(int),
        radius=reach,
        sep_arcsec=nearest,
        flux=phot[:, 0],
        error=phot[:, 1] * noise,
        snr=phot[:, 2] / noise,
        snr_max=phot[:, 3] / noise,
    )
    return measured, qa


def run():
    rows = []
    summary = {}
    with plates([s.plate for s in SCANS]) as all_plates:
        for i, a in enumerate(all_plates):
            b = all_plates[i ^ 1]
            ids, group = candidate_table(a, b)
            other = [c for c in all_plates if c.scan.plate not in (a.scan.plate, b.scan.plate)]
            for j, c in enumerate(other):
                data, qa = measure(a, c, ids)
                summary[f"{a.scan.plate}-{c.scan.plate}"] = qa
                for k, row in enumerate(group):
                    row.update({f"night{j + 1}_{key}": v[k] for key, v in data.items()})
            for r in group:
                tests = [f"night{n}_" for n in [1, 2] if r[f"night{n}_usable"]]
                r["other_covered"] = len(tests)
                r["other_sep"] = sum(r[t + "sep_arcsec"] <= 4 for t in tests)
                r["other_signal"] = sum(r[t + "snr_max"] >= 3.5 for t in tests)
                r["four_plate_isolated"] = int(
                    len(tests) == 2 and r["other_sep"] == 0 and r["other_signal"] == 0
                )
            print(
                a.scan.plate, len(group), sum(r["psf95"] * r["four_plate_isolated"] for r in group)
            )
            for r in group:
                if r["psf50"]:
                    print(
                        r["id"],
                        *[
                            round(r[k], 2)
                            for k in [
                                "snr_detect",
                                "snr_other_max",
                                "night1_snr_max",
                                "night2_snr_max",
                                "night1_sep_arcsec",
                                "night2_sep_arcsec",
                            ]
                        ],
                    )
            rows.extend(group)
    write_rows(OUT / "four-plates.csv", rows)
    jwrite(OUT / "registration-nights.json", summary)


if __name__ == "__main__":
    run()
