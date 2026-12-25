"""Draw all diagnostic panels, including the perpendicular, same-glass check."""

import matplotlib
import numpy as np
from astropy.io import fits

matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import PercentFormatter

from cutouts import BACKGROUND, COOL, FIG, HILITE, INK, NUMBERS, draw_stamp
from science import OUT, PAIRS
from synthesis import read

TEAL = "#007979"
WARM = "#bc5025"
GRAY = "#68798b"
PALE = "#e0e8ed"
PURPLE = "#805e92"
COLORS = [INK, TEAL, WARM, PURPLE]
DISPLAY = ["0–1°", "1–2°", "2–2,75°", "≥2,75°"]


def style():
    plt.rcParams.update(
        {
            "text.color": INK,
            "axes.labelcolor": INK,
            "xtick.color": INK,
            "ytick.color": INK,
            "font.size": 10,
            "axes.edgecolor": PALE,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.titleweight": "bold",
            "axes.titlepad": 10,
            "axes.labelpad": 7,
            "ytick.major.size": 2,
            "xtick.major.size": 2,
            "grid.color": PALE,
            "grid.linewidth": 0.7,
            "axes.axisbelow": True,
        }
    )


def header(fig, title, sub):
    h = fig.get_figheight()
    fig.text(0.058, 1 - 0.41 / h, title, weight="bold", fontsize=18)
    fig.text(0.058, 1 - 0.71 / h, sub, fontsize=10, color=GRAY)


def finish(fig, file, text):
    fig.text(0.058, 0.23 / fig.get_figheight(), text, color=GRAY, fontsize=9.5)
    fig.savefig(FIG / f"{file}.png", dpi=180)
    plt.close(fig)


def registration():
    fig, axes = plt.subplots(2, 2, figsize=(11, 8), gridspec_kw={"width_ratios": [1.55, 1]})
    fig.subplots_adjust(left=0.097, bottom=0.125, right=0.89, top=0.822, wspace=0.32, hspace=0.49)
    header(
        fig,
        "Registro relativo de las placas",
        "Estrellas reservadas para validación  ·  Distribución acumulada y residuo P90 en celdas de 0,75°",
    )
    for i, (a, b) in enumerate(PAIRS):
        data = np.load(OUT / f"registration-{a}-{b}.npz")
        ax = axes[i, 0]
        for key, color, label in [
            ("hold_before", GRAY, "WCS y escáner"),
            ("hold_after", TEAL, "Ajuste local"),
        ]:
            d = np.sort(np.linalg.norm(data[key], axis=1))
            ax.plot(d, np.arange(1, len(d) + 1) / len(d), lw=2, color=color, label=label)
        ax.set(
            xlim=(0, 4),
            ylim=(0, 1.02),
            xlabel="Separación residual (″)",
            ylabel="Fracción acumulada",
        )
        ax.set_title(f"{a} / {b}     ·     {len(d):,} estrellas".replace(",", " "), loc="left")
        ax.grid()
        ax.yaxis.set_major_formatter(PercentFormatter(1, 0))
        ax.legend(frameon=False, loc="lower right", fontsize=9)
        ax = axes[i, 1]
        dist = np.linalg.norm(data["hold_after"], axis=1)
        cell = np.array([np.percentile(dist[data["cell"] == k], 90) for k in range(64)]).reshape(
            8, 8
        )
        im = ax.imshow(
            cell[:, ::-1],
            extent=(3, -3, -3, 3),
            cmap="viridis",
            origin="lower",
            vmin=0.7,
            vmax=1.85,
            interpolation="none",
        )
        ax.set(xlabel="Este (°)", ylabel="Norte (°)", xticks=[-3, 0, 3], yticks=[-3, 0, 3])
        ax.set_title("P90 tras el ajuste", loc="left")
        box = ax.get_position()
        cax = fig.add_axes([box.x1 + 0.025, box.y0, 0.012, box.height])
        fig.colorbar(im, cax=cax, label="Segundos de arco")
    finish(
        fig,
        "registro",
        "El emparejamiento inicial requiere menos de 4″. Los mapas muestran la variación espacial dentro de esa muestra.",
    )


def sensitivity():
    data = read("recovery")
    fig, axes = plt.subplots(2, 2, figsize=(11.6, 8), sharex=True, sharey=True)
    fig.subplots_adjust(left=0.096, right=0.961, top=0.79, bottom=0.144, hspace=0.30, wspace=0.16)
    header(
        fig,
        "Recuperación de fuentes inyectadas",
        "El flujo se expresa en unidades de la mediana del error fotométrico en cielo vacío de cada placa.",
    )
    for k, (n, ax) in enumerate(zip(NUMBERS, axes.flat)):
        sel = [r for r in data if int(r["plate"]) == n]

        def q(key):
            return np.array([float(r[key]) for r in sel])

        for field, color, label in [
            ("new", GRAY, "Nueva detección SEP"),
            ("initial", PURPLE, "Cortes iniciales"),
            ("screened", TEAL, "Perfil P95 y entorno"),
            ("typical", WARM, "Perfil P50 y entorno"),
        ]:
            x = q("level")
            ax.plot(
                x,
                q(field + "_fraction"),
                color=color,
                lw=1.8,
                marker="o",
                ms=4,
                label=label,
                ls="--" if field == "initial" else "-",
            )
            if field in ["screened", "typical"]:
                ax.fill_between(
                    x, q(field + "_lo"), q(field + "_hi"), alpha=0.17, color=color, lw=0
                )
        ax.set_title(f"Placa {n}", loc="left")
        ax.grid()
        ax.set(xlim=(-0.8, 46), ylim=(-0.02, 1.03), xticks=[0, 5, 10, 15, 20, 30, 45])
        if k >= 2:
            ax.set_xlabel("Flujo inyectado / error de referencia")
        if k % 2 == 0:
            ax.set_ylabel("Recuperación")
        ax.yaxis.set_major_formatter(PercentFormatter(1, 0))
    fig.legend(
        *axes.flat[0].get_legend_handles_labels(),
        loc="upper left",
        bbox_to_anchor=(0.05, 0.89),
        ncol=4,
        frameon=False,
        fontsize=9.5,
    )
    finish(
        fig,
        "sensibilidad",
        "Bandas del 95 % por remuestreo de teselas. La simulación termina antes del cruce moderno, la otra noche y la segunda lectura.",
    )


def optical():
    data = read("sector-bootstrap")
    candidates = read("survivors")
    scanner = read("scanner-coverage")
    fig, axes = plt.subplots(2, 2, figsize=(12.1, 8.75))
    fig.subplots_adjust(left=0.092, right=0.965, top=0.8, bottom=0.121, hspace=0.48, wspace=0.25)
    header(
        fig,
        "Qué distingue la óptica en estas placas",
        "Estrellas de validación en cuatro zonas radiales  ·  Intervalos del 95 % por remuestreo de 12 sectores de posición",
    )
    for i, n in enumerate(NUMBERS):
        color = COLORS[i]
        rows = [r for r in data if int(r["plate"]) == n]
        x = np.arange(4) + (i - 1.5) * 0.157
        for col, key in enumerate(["coma", "ell"]):
            ax = axes[0, col]
            vals = np.array(
                [[float(r[f"{key}_{j}"]) for j in ["lo", "fraction", "hi"]] for r in rows]
            )
            a, b, c = vals.T
            ax.errorbar(
                x,
                b,
                yerr=[b - a, c - b],
                fmt="o",
                ms=5,
                lw=1.1,
                capsize=2.5,
                color=color,
                label=str(n),
            )
        rows = [r for r in scanner if int(r["plate"]) == n]
        axes[1, 0].bar(x, [float(r["pair_loss"]) for r in rows], 0.149, color=color)
        rows = [r for r in candidates if int(r["plate"]) == n]
        for marker, flag in [("o", 0), ("*", 1)]:
            use = [r for r in rows if int(r["psf50"]) == flag]
            axes[1, 1].scatter(
                [float(r["radius_deg"]) for r in use],
                [float(r["p_shape"]) for r in use],
                s=18 if not flag else 135,
                marker=marker,
                c=color,
                ec="white" if flag else "none",
                lw=0.7,
                alpha=1 if flag else 0.65,
                zorder=2 + flag,
            )
    for ax, title in zip(axes[0], ["A    Asimetría radial", "B    Elongación radial"]):
        ax.axhline(0.5, color=GRAY, ls=":", lw=1)
        ax.axhline(0.6, color=INK, ls="--", lw=1)
        ax.set(ylim=(0.19, 0.81), ylabel="Coincidencia de signo")
        ax.set_title(title, loc="left")
    axes[1, 0].set_title("C    Área perdida por el límite del escáner", loc="left")
    axes[1, 0].set(ylim=(0, 0.14), ylabel="Fracción de la zona común")
    for ax in [*axes[0], axes[1, 0]]:
        ax.yaxis.set_major_formatter(PercentFormatter(1, 0))
        ax.set_xticks(range(4), DISPLAY)
        ax.grid(axis="y")
    axes[1, 1].set_title("D    Forma frente a las estrellas locales", loc="left")
    axes[1, 1].set(
        ylim=(-0.015, 1.04),
        xlim=(-0.05, 4.12),
        xlabel="Radio en la placa (°)",
        ylabel="Rango empírico de cola",
    )
    axes[1, 1].grid()
    axes[1, 1].axhspan(0, 0.05, color=WARM, alpha=0.13)
    axes[1, 1].axhline(0.05, color=WARM, lw=1, ls="--")
    handles, labels = axes[0, 0].get_legend_handles_labels()
    handles.extend(
        [
            Line2D([], [], ls="--", color=INK),
            Line2D([], [], ls="None", marker="*", color=INK, ms=12),
        ]
    )
    fig.legend(
        handles,
        labels + ["Criterio del 60 % (A, B)", "Perfil P50 (D)"],
        ncol=6,
        loc="upper left",
        bbox_to_anchor=(0.05, 0.895),
        frameon=False,
    )
    finish(
        fig,
        "optica",
        "D incluye la selección P95 sin asociación a 4″. La zona sombreada señala formas atípicas individuales, sin ajuste por comparaciones múltiples.",
    )


def repeats():
    from rescan_stamps import panels

    rows = read("review")
    h = 2.0 + 1.69 * len(rows)
    fig = plt.figure(figsize=(10.0, h), facecolor=BACKGROUND)
    fig.text(
        0.032,
        1 - 0.38 / h,
        "La misma emulsión bajo dos orientaciones",
        color="white",
        fontsize=17.5,
        weight="bold",
    )
    fig.text(
        0.032,
        1 - 0.7 / h,
        "Nueve perfiles P50. Cada par de columnas procede de un solo vidrio. La segunda lectura gira el escaneo.",
        color="#c4d3de",
        fontsize=10,
    )
    with fits.open(OUT / "stamps.fits") as first, fits.open(OUT / "rescan-stamps.fits") as alt:
        ids = {s: i for i, s in enumerate(first["INDEX"].data["ID"])}
        for j, label in enumerate(["Origen", "Origen girado", "Compañera", "Comp. girada"]):
            fig.text(
                (3.08 + 1.69 * (j + 0.5)) / 10,
                1 - 1.14 / h,
                label,
                color=HILITE if j < 2 else COOL,
                size=10.8,
                weight="bold",
                ha="center",
            )
        for i, row in enumerate(rows):
            top = h - 1.34 - 1.69 * i
            axes = panels(row, first, alt, ids[row["id"]])
            label = {
                "reaparece": "Reaparece",
                "ausente": "Ausencia con profundidad",
                "sin_cobertura": "Fuera de control de calidad",
                "ambiguo": "Ambigua",
            }[row["repeat_state"]]
            for k, line in enumerate(
                [
                    row["id"],
                    f"Placas {row['plate']} y {row['compare']}",
                    f"S/R   {float(row['snr_detect']):.1f}   ·   {float(row['rescan_snr_max']):.1f}",
                    f"FWHM relativa   {float(row['width_ratio']):.2f}",
                    label,
                ]
            ):
                fig.text(
                    0.032,
                    (top - 0.32 - 0.253 * k) / h,
                    line,
                    size=11.5 if not k else 9.3,
                    color=HILITE if not k else COOL if k == 4 else "#d3dfeb",
                    weight="bold" if not k else "normal",
                )
            for j, img in enumerate(axes[:4]):
                ax = fig.add_axes([(3.08 + 1.69 * j) / 10, (top - 1.63) / h, 0.162, 1.62 / h])
                draw_stamp(ax, img, j == 0, i == 0 and j == 3)
    fig.text(
        0.032,
        0.249 / h,
        "65″ por lado · Norte arriba · Este a la izquierda · S/R de origen y máximo en el segundo escaneo de esa placa",
        color="#c4d3de",
        fontsize=9.4,
    )
    fig.savefig(FIG / "relectura.png", dpi=170, facecolor=BACKGROUND)
    plt.close(fig)


if __name__ == "__main__":
    style()
    FIG.mkdir(exist_ok=True)
    registration()
    sensitivity()
    optical()
    repeats()
