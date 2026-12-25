"""Offline integrity and numerical audit for the frozen Lost Light run."""

import json
import re
from zipfile import ZipFile

import numpy as np
from astropy.io import fits
from PIL import Image
from scipy.spatial import cKDTree

from analyze import EDGE, sha256
from fetch import DATA, ROOT, SNAP, fits_path
from scan_inputs import secondary
from science import OUT, PAIRS, SCANS, jwrite, local, photometry, plates
from science_extract import TILE
from synthesis import NUMBERS, index, read


def load(path):
    return json.loads(path.read_text())


def chk(value, message):
    if not value:
        raise ValueError(message)


def frozen():
    with ZipFile(SNAP.with_suffix(".zip")) as z:
        chk(len(z.namelist()) == 8, "unexpected feasibility archive")
        for member in z.namelist():
            chk((SNAP / member).read_bytes() == z.read(member), "snapshot changed " + member)
    prior = load(ROOT / "results" / "input-sha256.json")
    for relative, digest in prior.items():
        # Allow relocation of the phase1 directory in the distribution.
        path = (
            ROOT / relative.split("/", 1)[1]
            if relative.startswith("phase1/")
            else ROOT.parent / relative
        )
        chk(sha256(path) == digest, "original input " + relative)
    fields = load(OUT / "references.json")
    stats = {}
    for name, d in fields.items():
        chk(len(d["sha256"]) == 128 and d["cones"] == 64, "cone count")
        for path, digest in d["sha256"].items():
            chk(sha256(DATA / "field" / path) == digest, "catalogue field " + path)
        chk(
            len(d["crosscheck"]) == 9
            and all(v["overlap"] == v["expected"] for v in d["crosscheck"].values()),
            "pilot field recovery",
        )
        stats[name] = dict(
            cones=d["cones"],
            unique=d["unique"],
            pilot=sum(v["overlap"] for v in d["crosscheck"].values()),
        )
    extra = {f.name: sha256(f) for f in sorted(DATA.glob("orthogonal-*"))}
    chk(len(extra) == 8, "secondary metadata")
    return dict(
        snapshot_members=8,
        snapshot_sha256=sha256(SNAP.with_suffix(".zip")),
        original_inputs=len(prior),
        references=stats,
        secondary_metadata=extra,
    )


def scans():
    table = load(ROOT / "results" / "verification.json")
    out = {}
    for s in [*SCANS, *secondary()]:
        info = (
            table[str(s.scan)]
            if s in SCANS
            else load(OUT / f"rescan-{s.plate}.json")["verification"]
        )
        path = fits_path(s)
        chk(
            info["file"] == path.name
            and path.stat().st_size == info["bytes"]
            and sha256(path) == info["sha256"],
            path.name,
        )
        with fits.open(path, do_not_scale_image_data=True, memmap=True) as hdus:
            z = hdus[0]
            chk(
                z.verify_checksum() == z.verify_datasum() == 1
                and info["native_wcs_max_separation_arcsec"] < 0.001,
                "FITS/WCS",
            )
            ny, nx = z.shape
        cached = ROOT / "results" / "science" / f"sep-{s.scan}.npz"
        with np.load(cached) as data:
            q = data["tile_qa"]
            cat = data["sources"]
            expect = [
                (x, y, min(x + TILE, nx - EDGE), min(y + TILE, ny - EDGE))
                for y in range(EDGE, ny - EDGE, TILE)
                for x in range(EDGE, nx - EDGE, TILE)
            ]
            chk(
                np.array_equal(q[:, :4], expect)
                and np.sum(q[:, 6]) == len(cat)
                and np.isfinite(cat).all(),
                "tiles",
            )
            area = np.sum((q[:, 2] - q[:, 0]) * (q[:, 3] - q[:, 1]))
            chk(area == (nx - 2 * EDGE) * (ny - 2 * EDGE), "coverage")
            count = 0
            for x0, y0, x1, y1, _, _, size, _ in q:
                x, y = cat[count : count + int(size), :2].T
                chk(np.all((x >= x0) & (y >= y0) & (x < x1) & (y < y1)), "tile assignment")
                count += int(size)
            out[str(s.scan)] = dict(
                plate=s.plate,
                primary=s in SCANS,
                filename=path.name,
                sha256=info["sha256"],
                tiles=len(q),
                sources=len(cat),
                invalid=int(q[:, 7].sum()),
                catalog_sha256=sha256(cached),
            )
        print(s.scan, len(q), len(cat), flush=True)
    return out


def numerical(rows):
    result = {}
    for pair in PAIRS:
        ab = "-".join(map(str, pair))
        reg = np.load(OUT / f"registration-{ab}.npz")
        train, hold = reg["train"], reg["hold"]
        chk(
            np.array_equal(np.sort(np.r_[train, hold]), np.arange(len(reg["ia"]))),
            "registration split",
        )
        xy = reg["xy"]
        shifts = reg["shift"]
        prediction, _ = local(cKDTree(xy[train]), shifts[train], xy[hold])
        np.testing.assert_allclose(shifts[hold] - prediction, reg["hold_after"], atol=1e-10)
        summary = load(OUT / f"pair-{ab}.json")
        regions = summary["astrometry"]["holdout_regions"]
        radius = np.max(abs(xy[hold]), axis=1) / 3600
        for area, condition in [
            ("all", radius >= 0),
            ("center", radius < 1),
            ("edge", radius > 2.35),
        ]:
            for step in ["before", "after"]:
                med, p95 = np.percentile(
                    np.linalg.norm(reg["hold_" + step][condition], axis=1), [50, 95]
                )
                record = regions[area][step]
                np.testing.assert_allclose([med, p95], [record["p50"], record["p95"]])
        with plates(pair) as scans:
            for a, b in [scans, scans[::-1]]:
                n, m = a.scan.plate, b.scan.plate
                direction = f"{n}-{m}"
                one = np.load(OUT / f"oneway-{direction}.npz")
                mask = one["accepted"]
                chk(np.array_equal(mask, np.all(one["cuts"], axis=0)), "gate logic " + direction)
                group = [r for r in rows if int(r["plate"]) == n]
                ids = np.array([int(r["sep_index"]) for r in group])
                chk(np.array_equal(ids, one["ids"][mask]), "target order")
                v = dict(zip(one["columns"], one["values"][mask].T))
                na, nb = [float(np.load(OUT / f"sky-{z}.npz")["scale"]) for z in (n, m)]
                pa = photometry(a, a.raw[ids], v["local_sigma_self"])
                pb = photometry(
                    b, np.c_[v["other_x"], v["other_y"]], v["local_sigma_other"], test_offsets=True
                )
                for col, expected in [
                    ("snr_detect", pa[:, 2] / na),
                    ("snr_other_max", pb[:, 3] / nb),
                    ("expected_snr_other_p10", pa[:, 0] * v["gain_p10"] / (pb[:, 1] * nb)),
                    ("flux_other", pb[:, 0]),
                    ("error_self", pa[:, 1] * na),
                    ("error_other", pb[:, 1] * nb),
                ]:
                    np.testing.assert_allclose(
                        expected, [float(r[col]) for r in group], rtol=1e-7, atol=1e-7
                    )
                chk(
                    np.all(
                        (pa[:, 2] / na >= 10)
                        & (pb[:, 3] / nb < 3.5)
                        & (v["expected_snr_other_p10"] >= 10)
                    ),
                    "photometric cuts",
                )
                modern = np.load(OUT / f"absolute-{n}.npz")
                for key in ["gaia_sep", "ps1_sep", "ps1_low_sep"]:
                    chk(
                        not np.intersect1d(modern["train_sep"], modern[key]).size,
                        "absolute holdout",
                    )
                optical = np.load(OUT / f"optical-controls-{n}.npz")
                chk(not np.any(optical["train"] & optical["test"]), "optical holdout")
                chk(np.array_equal(ids, optical["ids"][optical["targets"]]), "optical targets")
                pro = np.load(OUT / f"profile-controls-{n}.npz")
                chk(not np.any(pro["calibration"] & pro["test"]), "profile threshold split")
                chk(
                    not np.intersect1d(np.load(OUT / f"bank-{n}.npz")["ids"], pro["ids"]).size,
                    "PSF star split",
                )
                inject = np.load(OUT / f"injections-{n}.npz")["values"]
                rec = [q for q in read("recovery") if int(q["plate"]) == n]
                chk(len(inject) == sum(int(q["n"]) for q in rec), "injection denominator")
                flags = np.load(OUT / f"environment-{n}.npz")["injection_flags"]
                for q in rec:
                    take = inject[:, 2] == int(q["level"])
                    chk(
                        np.sum(take & ~flags & (inject[:, 8] > 0)) == int(q["screened"]), "recovery"
                    )
                counter = np.load(OUT / f"counter-test-{n}.npz")
                chk(
                    np.array_equal(counter["ids"], ids)
                    and counter["snr"].shape == (len(group), 12),
                    "injected counterparts",
                )
                chk(
                    np.array_equal(
                        np.sum(counter["snr"] >= 3.5, axis=1),
                        [int(r["same_flux_recoveries"]) for r in group],
                    ),
                    "counterpart recovery",
                )
                result[direction] = dict(
                    unmatched=len(mask),
                    recomputed=len(ids),
                    injections=len(inject),
                    counter_tests=int(counter["snr"].size),
                    counter_detected=int((counter["snr"] >= 3.5).sum()),
                )
    return result


def products(rows):
    by_id = index(rows)
    for name in ["optics", "followup", "candidates", "four-plates"]:
        chk(set(index(read(name))) == set(by_id), name)
    for label in ["source", "companion"]:
        rep = [r for n in NUMBERS for r in read(f"rescan-{n}") if r["role"] == label]
        chk(set(index(rep)) == set(by_id), "secondary scan links")
    for r in rows:
        clean = int(r["psf95"]) and not int(r["suspect"])
        blank = min(float(r["gaia_arcsec"]), float(r["ps1_arcsec"])) > 4
        repeat = (
            int(r["rescan_usable"])
            and float(r["rescan_sep_arcsec"]) <= 4
            and float(r["rescan_snr_max"]) >= 5
        )
        veto = (
            int(r["rescan_other_usable"])
            and float(r["rescan_other_sep_arcsec"]) > 4
            and float(r["rescan_other_snr_max"]) < 3.5
        )
        chk(int(r["no_catalog"]) == int(clean and blank), "catalogue logic")
        chk(
            int(r["isolated_repeat"])
            == int(clean and blank and repeat and veto and int(r["four_plate_isolated"])),
            "repeat logic",
        )
    subsets = {}
    for name, key in [
        ("survivors", "no_catalog"),
        ("decisions", "no_catalog"),
        ("review", "psf50"),
        ("repeat-isolated", "isolated_repeat"),
        ("focus", "review_p50"),
    ]:
        names = set(index(read(name)))
        chk(names == {r["id"] for r in rows if int(r[key])}, name)
        subsets[name] = len(names)
    for name in ["stamps", "rescan-stamps"]:
        with fits.open(OUT / f"{name}.fits", memmap=True) as hdus:
            chk(list(hdus["INDEX"].data["ID"]) == list(by_id), "stamp order")
            chk(
                all(hdu.verify_checksum() == hdu.verify_datasum() == 1 for hdu in hdus),
                "stamp checksum",
            )
            for z in hdus[1:-1]:
                chk(z.shape == (len(rows), 65, 65), "stamp dimensions")
    for name in [
        "registration",
        "sensitivity",
        "optics",
        "profiles",
        "four-plates",
        "rejected",
        "rescans",
    ]:
        with Image.open(OUT / "figures" / f"{name}.png") as img:
            chk(img.width > 1200 and img.height > 900, "figure size")
            img.verify()
    data = (OUT / "viewer.html").read_text().split('id="data">', 1)[1].split("</script>", 1)[0]
    chk([r["id"] for r in json.loads(data)] == list(by_id), "atlas data")
    return subsets


def documentation():
    for doc in ["README.md", "rnaas-submission/manuscript.md"]:
        content = (ROOT.parent / doc).read_text()
        for target in re.findall(r"\]\(([^)]+)\)", content):
            if not target.startswith(("https:", "http:", "#")):
                chk((ROOT.parent / doc).parent.joinpath(target).exists(), "missing link " + target)
        if doc != "README.md":
            for ref in ["2603.20407", "10.17876/plate/dr.4", "10.33232/001c.172381"]:
                chk(ref in content, doc + " missing " + ref)


def run():
    rows = read("audit")
    output = frozen()
    output["scans"] = scans()
    output["numerical"] = numerical(rows)
    output["products"] = products(rows)
    output["counts"] = dict(
        preliminary=len(rows),
        broad=sum(int(r["screened"]) for r in rows),
        atypical=sum(int(r["joint_outlier"]) for r in rows if int(r["no_catalog"])),
        coma_inconclusive=sum(r["status"] == "inconclusive" for r in rows if int(r["no_catalog"])),
    )
    chk(list(output["products"].values()) == [319, 319, 9, 140, 4], "frozen run outcome differed")
    # The reports link to the audit itself. Check links once its path exists.
    output["status"] = "pending_documentation"
    jwrite(OUT / "checks.json", output)
    documentation()
    output["status"] = "passed"
    jwrite(OUT / "checks.json", output)
    print(output["products"], output["counts"], output["status"])


if __name__ == "__main__":
    run()
