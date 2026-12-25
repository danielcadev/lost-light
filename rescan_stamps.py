"""Resample same-plate perpendicular scans only for visual inspection."""

import numpy as np
from astropy.io import fits
from astropy.table import Table

from analyze import read_rows
from cutouts import HALF, SCALE, sample
from fetch import DATA, fits_path
from scan_inputs import secondary
from science import OUT, Plate
from synthesis import read


def run():
    rows = read("four-plates")
    index = {r["id"]: i for i, r in enumerate(rows)}
    tab = Table()
    tab["ID"] = list(index)
    tab["INDEX"] = np.arange(len(rows))
    hdus = [fits.PrimaryHDU()]
    hdus[0].header["COMMENT"] = (
        "Perpendicular digitizations. Same exposure, same emulsion as first scan."
    )
    for key in ["source", "companion"]:
        cube = np.full((len(rows), 2 * HALF + 1, 2 * HALF + 1), np.nan, dtype="f4")
        fields = {
            k: np.zeros(len(rows), dtype=int)
            if k in ("SCAN", "VALID")
            else np.full(len(rows), np.nan)
            for k in ("X", "Y", "BG", "RMS", "SCAN", "VALID")
        }
        for s in secondary():

            def row(kind, column, value):
                return next(
                    t for t in read_rows(DATA / f"orthogonal-{kind}.xml") if int(t[column]) == value
                )

            sol = row("solutions", "solution_id", s.solution)
            archive = row("scans", "scan_id", s.scan)
            process = row("processes", "process_id", s.process)
            grid = read_rows(DATA / "orthogonal-pattern.xml")
            entries = [r for r in read(f"rescan-{s.plate}") if r["role"] == key]
            ids = np.array([index[r["id"]] for r in entries])
            coords = np.array([[float(r["x"]), float(r["y"])] for r in entries])
            with fits.open(fits_path(s), memmap=True, do_not_scale_image_data=True) as hdus2:
                p = Plate.read(s, hdus2, sol, archive, process, grid)
                val, bg, rms = sample(p, coords)
                cube[ids] = val
            for k, v in zip(
                fields, [*coords.T, bg, rms, s.scan, [int(r["usable"]) for r in entries]]
            ):
                fields[k][ids] = v
        assert np.all(fields["SCAN"] > 0)
        for field, arr in fields.items():
            tab[f"{field}_{key}".upper()] = arr
        ext = fits.ImageHDU(cube, name=key.upper())
        ext.header["BUNIT"] = "-scan counts"
        for i, axis in enumerate(("EAST", "NORTH"), 1):
            ext.header[f"CRPIX{i}"] = HALF + 1.0
            ext.header[f"CRVAL{i}"] = 0.0
            ext.header[f"CTYPE{i}"] = axis
            ext.header[f"CUNIT{i}"] = "arcsec"
            ext.header[f"CDELT{i}"] = -SCALE if i == 1 else SCALE
        ext.header["HISTORY"] = (
            "North up. Table INDEX identifies scan, candidate and zero-based pixel center."
        )
        ext.header["HISTORY"] = (
            "VALID = 1 for a usable measurement. Image data can exist outside the QA cut."
        )
        hdus.append(ext)
    hdus.append(fits.BinTableHDU(tab, name="INDEX"))
    fits.HDUList(hdus).writeto(OUT / "rescan-stamps.fits", overwrite=True, checksum=True)


def panels(r, first, repeat, idx):
    def normalized(f, name, tag):
        tab = f["INDEX"].data
        bg, scale = tab[f"BG_{tag}"][idx], tab[f"RMS_{tag}"][idx]
        return (f[name].data[idx] - bg) / scale if scale > 0 else np.full((65, 65), np.nan)

    def original(name):
        return normalized(first, "P" + r[name], r[name])

    return [
        original("plate"),
        normalized(repeat, "SOURCE", "SOURCE"),
        original("compare"),
        normalized(repeat, "COMPANION", "COMPANION"),
        original("night1_plate"),
        original("night2_plate"),
    ]


if __name__ == "__main__":
    run()
