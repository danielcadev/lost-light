"""Merge the complete decision ledger. Diagnostic flags are not astrophysical classes."""

import csv

import numpy as np

from analyze import write_rows
from optics import ANNULI, BANDS
from science import OUT, SCANS

NUMBERS = [s.plate for s in SCANS]


def read(name):
    with (OUT / f"{name}.csv").open() as f:
        return list(csv.DictReader(f))


def index(rows):
    by_id = {row["id"]: row for row in rows}
    if len(by_id) != len(rows):
        raise ValueError("Nonunique object identifiers")
    return by_id


def wilson(hits, n):
    if not n:
        return np.nan, np.nan
    q = 1.95996398454
    p = hits / n
    half = q * np.sqrt(p * (1 - p) / n + q * q / (4 * n * n))
    return (p + q * q / (2 * n) - half) / (1 + q * q / n), (p + q * q / (2 * n) + half) / (
        1 + q * q / n
    )


def sector_test():
    # Fixed signs from the training stars. Resample intact sectors, keeping
    # different star counts. Intervals describe sensitivity to field position.
    rings = read("optical-rings")
    rng = np.random.default_rng(20261224)
    rows = []
    for n in NUMBERS:
        with np.load(OUT / f"optical-controls-{n}.npz") as m:
            keep = m["test"]
            pos = m["xy"][keep] - m["axis"]
            radius = np.linalg.norm(pos, axis=1) * m["scale"]
            ang = np.arctan2(pos[:, 1], pos[:, 0])
            sectors = np.floor((ang + np.pi) * 12 / (2 * np.pi)).astype(int) % 12
            measured = m["radial"][keep]
            width = m["fwhm"][keep]
        for lo, hi, zone in zip(ANNULI, ANNULI[1:], BANDS):
            ref = next(
                row
                for row in rings
                if row["plate"] == str(n)
                and row["zone"] == zone
                and float(row["shift_x"]) == float(row["shift_y"]) == 0
            )
            take = (radius >= lo) & (radius < hi)
            s = sectors[take]
            size = np.bincount(s, minlength=12)
            assert size.sum() == int(ref["n_test"])
            draws = rng.integers(12, size=(5000, 12))
            entry = dict(plate=n, zone=zone, n=int(size.sum()), fwhm_px=np.nanmedian(width[take]))
            for key, k in [("coma", 0), ("ell", 2)]:
                hit = measured[take, k] * float(ref[key + "_sign"]) > 0
                num = np.bincount(s, weights=hit, minlength=12)
                assert np.isclose(hit.mean(), float(ref[key + "_agree"]))
                boot = num[draws].sum(1) / size[draws].sum(1)
                a, b = np.percentile(boot, [2.5, 97.5])
                entry.update({f"{key}_lo": a, f"{key}_fraction": hit.mean(), f"{key}_hi": b})
            rows.append(entry)
    write_rows(OUT / "sector-bootstrap.csv", rows)


def joined():
    optics = index(read("optics"))
    all_scans = [r for n in NUMBERS for r in read(f"rescan-{n}")]
    rescan = {
        kind: index([r for r in all_scans if r["role"] == kind]) for kind in ("source", "companion")
    }
    rows = read("candidates")
    assert set(index(rows)) == set(optics) == set(rescan["source"]) == set(rescan["companion"])
    for r in rows:
        tag = r["id"]
        o = optics[tag]
        assert all(r[k] == o[k] for k in ("plate", "sep_index"))
        r.update(o)
        src = rescan["source"][tag]
        alt = rescan["companion"][tag]
        assert src["plate"] == r["plate"] and alt["plate"] == r["compare"]
        for prefix, d in [("rescan_", src), ("rescan_other_", alt)]:
            r.update({prefix + k: d[k] for k in d if k not in ("plate", "role", "id")})
        present = bool(int(src["recovered"]))
        r["repeat_state"] = (
            "reaparece"
            if present
            else (
                "sin_cobertura"
                if not int(src["usable"])
                else ("ausente" if int(src["absent"]) else "ambiguo")
            )
        )
        blank = bool(
            int(alt["usable"]) and float(alt["sep_arcsec"]) > 4 and float(alt["snr_max"]) < 3.5
        )
        r["repeat_other_state"] = (
            "sin_cobertura" if not int(alt["usable"]) else "sin_senal" if blank else "indicio"
        )
        r["no_catalog"] = int(int(r["screened"]) and int(r["no_modern_4"]))
        r["repeat_pair"] = int(present and blank)
        r["isolated_repeat"] = int(
            r["no_catalog"] and r["repeat_pair"] and int(r["four_plate_isolated"])
        )
        r["review_p50"] = int(int(r["priority"]) and r["repeat_pair"])
        r["joint_outlier"] = int(r["shape"] == "atipica")
        r["coma_outlier"] = int(float(r["p_coma"]) < 0.05)
        r["near_limit"] = int(float(r["closest_limit"]) < 100)
    return rows


def summarize(rows):
    groups = []
    for label in [
        "all",
        "psf99",
        "psf95",
        "psf90",
        "psf50",
        "screened",
        "no_catalog",
        "isolated_repeat",
        "priority",
        "review_p50",
    ]:
        for plate in [0] + NUMBERS:
            sub = [
                r
                for r in rows
                if (label == "all" or int(r[label])) and (not plate or int(r["plate"]) == plate)
            ]
            if not sub:
                continue
            d = dict(group=label, plate=plate or "all", n=len(sub))
            for key in [
                "psf95",
                "psf50",
                "suspect",
                "screened",
                "match_gaia",
                "match_ps1",
                "no_modern_4",
                "no_catalog",
                "four_plate_isolated",
                "repeat_pair",
                "isolated_repeat",
                "review_p50",
                "joint_outlier",
                "coma_outlier",
                "near_limit",
                "stable_shape",
                "stable_status",
                "radial_signal",
            ]:
                d[key] = sum(int(r[key]) for r in sub)
            for key, options in [
                ("status", ["concuerda", "discrepa", "sin_potencia", "insuficiente"]),
                ("repeat_state", ["reaparece", "ausente", "ambiguo", "sin_cobertura"]),
                ("repeat_other_state", ["sin_senal", "indicio", "sin_cobertura"]),
            ]:
                for case in options:
                    d[key + "_" + case] = sum(r[key] == case for r in sub)
            d["outer"] = sum(r["zone"] == "2.75+" for r in sub)
            d["outer_no_catalog"] = sum(r["zone"] == "2.75+" and r["no_catalog"] for r in sub)
            for key in (
                "n_fit",
                "n_test",
                "p_shape",
                "p_coma",
                "width_ratio",
                "closest_limit",
                "gaia_fit_radius",
                "axis_spread_coma",
                "delta_scanner_coma",
                "delta_scanner_e",
            ):
                a = np.array([float(r[key]) for r in sub])
                if key.startswith("delta_"):
                    a = abs(a)
                for q, val in zip([0, 10, 50, 90, 100], np.nanpercentile(a, [0, 10, 50, 90, 100])):
                    d[f"{key}_p{q}"] = val
            d["outlier_lo"], d["outlier_hi"] = wilson(d["joint_outlier"], len(sub))
            d["ratio_below_1"] = sum(float(r["width_ratio"]) < 1 for r in sub)
            groups.append(d)
    write_rows(OUT / "cohorts.csv", groups)
    return groups


def run():
    sector_test()
    rows = joined()
    write_rows(OUT / "audit.csv", rows)
    for name, key in [
        ("survivors", "no_catalog"),
        ("repeat-isolated", "isolated_repeat"),
        ("review", "psf50"),
    ]:
        selected = [r for r in rows if int(r[key])]
        if selected:
            write_rows(OUT / f"{name}.csv", selected)
        else:
            with (OUT / f"{name}.csv").open("w") as f:
                csv.writer(f).writerow(list(rows[0]))
    for d in summarize(rows):
        if d["plate"] == "all":
            print(
                *(
                    d[k]
                    for k in [
                        "group",
                        "n",
                        "no_catalog",
                        "repeat_state_reaparece",
                        "isolated_repeat",
                        "joint_outlier",
                        "coma_outlier",
                        "near_limit",
                        "status_sin_potencia",
                    ]
                )
            )


if __name__ == "__main__":
    run()
