"""Make co-centred, oriented FITS stamps from original pixels, and render review panels."""

import csv

import astropy.units as u
import matplotlib
import numpy as np
from astropy.io import fits
from astropy.table import Table
from scipy.ndimage import map_coordinates

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

from analyze import array_window
from science import OUT, SCANS, pixel_to_sky, plates

FIG = OUT / "figures"
HALF = 32
SCALE = 1.0
NUMBERS = [s.plate for s in SCANS]
CAPTIONS = ["31 oct · 18:43:54", "31 oct · 23:36:06", "9 nov · 18:37:55", "9 nov · 19:30:37"]
BACKGROUND = "#101d2c"
HILITE = "#ffcb73"
COOL = "#9ededa"
INK = "#17304a"


def center(row, number):
    for prefix, key in [
        ("", "plate"),
        ("other_", "compare"),
        ("night1_", "night1_plate"),
        ("night2_", "night2_plate"),
    ]:
        if int(row[key]) == number:
            return float(row[prefix + "x"]), float(row[prefix + "y"])
    raise ValueError("Plate missing from record")


def sample(p, coords):
    xi, yi = np.rint(np.nan_to_num(coords)).astype(int).T
    count = len(coords)
    size = 2 * HALF + 1
    out = np.full((count, size, size), np.nan, dtype=np.float32)
    med = np.full(count, np.nan)
    rms = np.full(count, np.nan)
    xx, yy = np.meshgrid(np.arange(-HALF, HALF + 1), np.arange(-HALF, HALF + 1))
    ann = (np.hypot(xx, yy) >= 14) & (np.hypot(xx, yy) <= 30)
    for start in range(0, count, 32):
        sl = slice(start, start + 32)
        x, y = coords[sl].T
        target = pixel_to_sky(p.wcs, *p.pattern.transform(x, y))
        grid = target[:, None, None].spherical_offsets_by(
            -xx * SCALE * u.arcsec, yy * SCALE * u.arcsec
        )
        ax, ay = p.pattern.transform(*p.wcs.world_to_pixel(grid), inverse=True)
        for j in range(len(target)):
            idx = start + j
            if not np.isfinite(coords[idx]).all():
                continue
            # Local window avoids a whole-scan allocation inside ndimage.
            x0, y0 = xi[idx] - 48, yi[idx] - 48
            val, bad = array_window(p.hdu, x0, y0, x0 + 97, y0 + 97)
            bad |= (val <= 0) | (val >= 65520)
            for a, b, c, d in p.fixed:
                gy, gx = np.ogrid[y0 : y0 + 97, x0 : x0 + 97]
                bad |= (gx >= a) & (gx < c) & (gy >= b) & (gy < d)
            val[bad] = np.nan
            output = map_coordinates(-val, [ay[j] - y0, ax[j] - x0], order=1, cval=np.nan)
            if np.isfinite(output[ann]).sum() < 100:
                continue
            med[idx] = np.nanmedian(output[ann])
            rms[idx] = 1.4826 * np.nanmedian(abs(output[ann] - med[idx]))
            out[idx] = output
    return out, med, rms


def make_stamps():
    with (OUT / "four-plates.csv").open() as f:
        rows = list(csv.DictReader(f))
    table = Table()
    table["ID"] = [r["id"] for r in rows]
    table["DETECT"] = [int(r["plate"]) for r in rows]
    table["ICRS_RA"] = [float(r["ra"]) for r in rows]
    table["ICRS_DEC"] = [float(r["dec"]) for r in rows]
    table["PSF50"] = [int(r["psf50"]) for r in rows]
    table["PSF95"] = [int(r["psf95"]) for r in rows]
    hdus = [fits.PrimaryHDU()]
    hdus[0].header["COMMENT"] = (
        "Cubes of inverted digitized counts. Index axis 3 with table INDEX, base zero."
    )
    table["INDEX"] = np.arange(len(rows))
    with plates(NUMBERS) as scans:
        for p in scans:
            n = p.scan.plate
            coords = np.array([center(r, n) for r in rows])
            values, bg, rms = sample(p, coords)
            for field, arr in zip(("X", "Y", "BG", "RMS"), (*coords.T, bg, rms)):
                table[f"{field}_{n}"] = arr
            ext = fits.ImageHDU(values, name=f"P{n}")
            ext.header["BUNIT"] = "-scan counts"
            ext.header["DATE-AVG"] = p.hdu.header["DATE-AVG"]
            ext.header["PLATEID"] = n
            ext.header["SCANID"] = p.scan.scan
            for i, axis in enumerate(("EAST", "NORTH"), 1):
                ext.header[f"CRPIX{i}"] = HALF + 1.0
                ext.header[f"CRVAL{i}"] = 0.0
                ext.header[f"CTYPE{i}"] = axis
                ext.header[f"CUNIT{i}"] = "arcsec"
                ext.header[f"CDELT{i}"] = -SCALE if i == 1 else SCALE
            ext.header["HISTORY"] = (
                "Bilinear display grid centered at the tabulated raw x,y for each plate."
            )
            ext.header["HISTORY"] = (
                "NaN marks excluded or outside scanner support. Centers are zero-based."
            )
            hdus.append(ext)
    hdus.append(fits.BinTableHDU(table, name="INDEX"))
    fits.HDUList(hdus).writeto(OUT / "stamps.fits", overwrite=True, checksum=True)


def draw_stamp(ax, img, detected, bar=False):
    v = np.arcsinh(img / 3)
    ax.imshow(
        v,
        origin="lower",
        cmap="gray",
        vmin=-0.95,
        vmax=3.05,
        interpolation="nearest",
        extent=(-32.5, 32.5, -32.5, 32.5),
    )
    ax.set_xticks([])
    ax.set_yticks([])
    for spine in ax.spines.values():
        spine.set_visible(False)
    tone = HILITE if detected else COOL
    for dx, dy in [(0, 1), (-1, 0)]:
        ax.plot([dx * 8, dx * 14], [dy * 8, dy * 14], lw=1.15, color=tone)
    if detected:
        ax.add_patch(Rectangle((-32, -32), 64, 64, ec=tone, fc="none", lw=2.2))
    if bar:
        ax.plot([17, 27], [-26, -26], lw=2, color="white")
        ax.text(22, -23, "10″", color="white", ha="center", va="bottom", fontsize=8)


def panel(rows, filename, subtitle):
    height = 1.83 * len(rows) + 1.91
    fig = plt.figure(figsize=(10.2, height), facecolor=BACKGROUND)
    fig.text(
        0.032,
        1 - 0.38 / height,
        "Lost Light   /   Cuatro exposiciones de 1956",
        color="white",
        fontsize=17.5,
        weight="bold",
    )
    fig.text(0.032, 1 - 0.69 / height, subtitle, color="#c4d3de", fontsize=10.5)
    for j, plate in enumerate(NUMBERS):
        xpos = (2.76 + 1.83 * (j + 0.5)) / 10.2
        fig.text(
            xpos,
            1 - 1.03 / height,
            str(plate),
            ha="center",
            color="white",
            fontsize=13,
            weight="bold",
        )
        fig.text(xpos, 1 - 1.23 / height, CAPTIONS[j], ha="center", color="#c4d3de", fontsize=9)
    with fits.open(OUT / "stamps.fits", memmap=True) as data:
        tab = data["INDEX"].data
        byid = {s: i for i, s in enumerate(tab["ID"])}
        for i, r in enumerate(rows):
            bottom = height - 1.36 - 1.83 * (i + 1)
            idx = byid[r["id"]]
            fig.text(
                0.032, (bottom + 1.34) / height, r["id"], fontsize=11.4, weight="bold", color=HILITE
            )
            for k, label in enumerate(
                [
                    f"AR {float(r['ra']):.5f}°",
                    f"Dec +{float(r['dec']):.5f}°",
                    f"S/R  {float(r['snr_detect']):.1f}   ·   {float(r['snr_other_max']):.1f}",
                    f"Perfil  {float(r['psf_score']):.2f}",
                ]
            ):
                fig.text(
                    0.032,
                    (bottom + 1.07 - 0.225 * k) / height,
                    label,
                    fontsize=9.5,
                    color="#d3dfeb" if k < 2 else COOL,
                )
            for j, plate in enumerate(NUMBERS):
                ax = fig.add_axes(
                    [
                        (2.76 + 1.83 * j) / 10.2,
                        (bottom + 0.04) / height,
                        1.775 / 10.2,
                        1.775 / height,
                    ]
                )
                img = (data[f"P{plate}"].data[idx] - tab[f"BG_{plate}"][idx]) / tab[f"RMS_{plate}"][
                    idx
                ]
                draw_stamp(ax, img, int(r["plate"]) == plate, i == 0 and j == 3)
    fig.text(
        0.032,
        0.225 / height,
        "Norte arriba · Este a la izquierda · 65″ por lado · Horas UT · S/R de detección y máximo en la compañera",
        color="#c4d3de",
        fontsize=9.4,
    )
    fig.savefig(filename, dpi=175, facecolor=BACKGROUND)
    plt.close(fig)


def run():
    FIG.mkdir(exist_ok=True)
    make_stamps()
    with (OUT / "four-plates.csv").open() as f:
        rows = list(csv.DictReader(f))
    typical = [r for r in rows if int(r["psf50"])]
    panel(
        typical,
        FIG / "cuatro-placas.png",
        "Perfiles en la mitad más típica del control estelar. El marco ámbar indica la detección.",
    )
    rejected = []
    for n in NUMBERS:
        sel = [r for r in rows if int(r["plate"]) == n and not int(r["psf95"])]
        rejected.append(max(sel, key=lambda r: float(r["snr_detect"])))
    panel(
        rejected,
        FIG / "descartes.png",
        "La detección de mayor S/R que falla el corte de perfil P95 en cada placa. Marco ámbar en el origen.",
    )


if __name__ == "__main__":
    run()
