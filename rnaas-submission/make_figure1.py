"""Rebuild Figure 1 from the read-only Phase 1 validation products."""

import argparse
import csv
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

HERE = Path(__file__).resolve().parent
PLATES = ("9307", "9311", "9285", "9286")
THRESHOLD = 60  # Exploratory criterion in phase1/optics.py (FIELD_MIN).
INK, GRAY, RULE = "#152839", "#455869", "#c8d3da"
BLUE, ORANGE = "#006CA5", "#BC4800"


def read_rows(directory, name):
    with (directory / name).open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def require(condition, description):
    if not condition:
        raise ValueError("Inconsistent validation data: " + description)


def measurements(directory):
    checks = json.loads((directory / "checks.json").read_text(encoding="utf-8"))
    require(checks["status"] == "passed", "audit status")
    primary = [s for s in checks["scans"].values() if s["primary"]]
    require({str(s["plate"]) for s in primary} == set(PLATES), "primary plates")
    total = sum(s["sources"] for s in primary)
    audit = read_rows(directory, "audit.csv")
    screened = [r for r in audit if int(r["screened"])]
    sample = {r["id"] for r in screened if float(r["modern_nearest"]) > 4}
    decisions = read_rows(directory, "decisions.csv")
    require(sample == {r["id"] for r in decisions} and len(sample) == len(decisions),
            "catalog selection")
    stages = (total, len(audit), len(screened), len(sample))
    require(stages == (879572, 935, 418, 319), "selection counts")

    # Reconstruct the four disjoint outcomes from the source scans alone.
    counts = [0] * 4
    seen = set()
    for plate in PLATES:
        for r in read_rows(directory, f"rescan-{plate}.csv"):
            if r["role"] != "source" or r["id"] not in sample:
                continue
            require(r["id"] not in seen, "duplicate source")
            seen.add(r["id"])
            valid = bool(int(r["usable"]))
            sep, peak, expected = map(float, (r["sep_arcsec"], r["snr_max"], r["expected"]))
            repeat = valid and sep <= 4 and peak >= 5
            absent = valid and sep > 4 and peak < 3.5 and expected >= 10
            require((repeat, absent) == (int(r["recovered"]), int(r["absent"])),
                    "rescan flags")
            outcome = 0 if repeat else 1 if absent else 2 if valid else 3
            counts[outcome] += 1
    require(seen == sample and counts == [155, 117, 23, 24], "rescan totals")

    def outer(name):
        return {r["plate"]: r for r in read_rows(directory, name) if r["zone"] == "2.75+"}

    stars = outer("sector-bootstrap.csv")
    area = outer("scanner-coverage.csv")
    rings = read_rows(directory, "optical-rings.csv")
    require(all(100 * float(r["coma_agree"]) < THRESHOLD for r in rings), "coma test")
    values = []
    for plate in PLATES:
        s, a = stars[plate], area[plate]
        ring, = [r for r in rings if r["plate"] == plate and r["zone"] == s["zone"]
                 and float(r["shift_x"]) == float(r["shift_y"]) == 0]
        lo, mid, hi = [100 * float(s[k]) for k in ("coma_lo", "coma_fraction", "coma_hi")]
        require(s["n"] == ring["n_test"] and abs(mid - 100 * float(ring["coma_agree"])) < 1e-8,
                "stellar controls")
        loss = 100 * float(a["pair_loss"])
        require(abs(loss - 100 * (1 - float(a["retained"]) / float(a["base_area"]))) < 1e-7,
                "paired area")
        values.append((lo, mid, hi, loss))
    return stages, counts, values


def draw(stages, counts, values, output):
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9,
                         "pdf.fonttype": 42, "text.color": INK, "xtick.color": GRAY})
    fig = plt.figure(figsize=(7.2, 3.2), facecolor="white")

    def label(x, y, text, size=9, weight="normal", color=INK, align="left"):
        fig.text(x, y, text, fontsize=size, weight=weight, color=color,
                 ha=align, va="center")

    def line(x1, y1, x2, y2):
        fig.add_artist(Line2D([x1, x2], [y1, y2], transform=fig.transFigure,
                              color=RULE, linewidth=0.8))

    label(.012, .945, "(a)  Selection and 90° rescan", 11, "bold")
    label(.497, .945, "(b)  Off-axis coma controls", 11, "bold")
    line(.473, .04, .473, .99)
    labels = ("Sources in primary scans", "Preliminary detections",
              "Profile and environment cuts", "Unmatched within 4″")
    for i, (title, n) in enumerate(zip(labels, stages)):
        y = .827 - i * .096
        if i < 3:
            line(.027, y - .014, .027, y - .082)
        fig.add_artist(Line2D([.027], [y], marker="o", markersize=4, color=BLUE,
                              transform=fig.transFigure))
        label(.048, y, title)
        label(.445, y, f"{n:,}", 9.5, "bold", align="right")
    line(.012, .482, .445, .482)
    label(.012, .42, "Rescan outcome", 8.5, "bold", GRAY)
    label(.445, .42, f"Share of {stages[-1]}", 8.5, "bold", GRAY, "right")
    for i, (name, n, c) in enumerate(zip(("Repeated", "Absent", "Ambiguous", "Unusable"),
                                       counts, (BLUE, ORANGE, "#607382", "#94A2AB"))):
        y = .333 - i * .094
        label(.012, y, name)
        fig.add_artist(plt.Rectangle((.142, y - .023), .28 * n / stages[-1], .046,
                                     transform=fig.transFigure, color=c, lw=0))
        label(.333, y, str(n), 9, "bold", align="right")
        label(.445, y, f"{n / stages[-1]:.1%}", align="right")

    label(.497, .833, "Detector radius ≥ 2.75°", 9, color=GRAY)
    label(.497, .715, "Plate", 8.5, "bold", GRAY)
    label(.724, .715, "60% exploratory threshold", 8.5, "bold", ORANGE, "center")
    label(.943, .746, "Scanner\narea loss", 8.5, "bold", GRAY, "center")
    ax = fig.add_axes([.568, .196, .319, .466])
    ax.set(xlim=(40, 61), ylim=(-.5, 3.5), yticks=[], xticks=[40, 45, 50, 55, 60])
    ax.tick_params(axis="x", length=0, pad=4, labelsize=8.5)
    for spine in ax.spines.values():
        spine.set_visible(False)
    ax.grid(axis="x", color=RULE, lw=.65)
    ax.axvline(THRESHOLD, color=ORANGE, lw=1.6, ls=(0, (3, 2)))
    for i, (plate, (lo, mid, hi, loss)) in enumerate(zip(PLATES, values)):
        y = 3 - i
        fy = .196 + (y + .5) * .466 / 4
        label(.497, fy, plate)
        ax.errorbar(mid, y - .16, xerr=[[mid - lo], [hi - mid]], fmt="o", color=BLUE,
                    capsize=3, capthick=1.2, linewidth=1.5, markersize=5)
        ax.text(mid, y + .19, f"{mid:.1f}%", ha="center", va="center", color=BLUE,
                size=8.5, weight="bold", bbox=dict(fc="white", ec="none", pad=.35))
        label(.943, fy, f"{loss:.1f}%", align="center")
    label(.727, .049, "Radial sign agreement (%)", 9, align="center")
    path = output / "figure1_rescan_and_coma"
    fig.savefig(path.with_suffix(".pdf"), metadata={"CreationDate": None, "ModDate": None,
                "Title": "Perpendicular rescan outcomes and off-axis coma controls"})
    fig.savefig(path.with_suffix(".png"), dpi=300)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=HERE.parent / "phase1/results/validation")
    parser.add_argument("--output", type=Path, default=HERE)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    draw(*measurements(args.data), args.output)
