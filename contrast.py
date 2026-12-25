"""Compact candidate diagnostics, sensitivity to cuts, and direct radial profiles."""

import numpy as np
from scipy.ndimage import map_coordinates
from scipy.spatial import cKDTree

from analyze import write_rows
from figures import GRAY, INK, TEAL, WARM, finish, header, plt, style
from optics import FLUX_LIMIT, RAD_LIMIT, SEP_LIMIT, radial
from science import GX, GY, OUT, jwrite, plates, raw_pixels
from synthesis import NUMBERS, index, read


def raw_test(rows):
    # Repeat the shape rank on uncorrected local pixel displacements. Keep the
    # origin, comparison set and angular basis fixed to isolate the scale effect.
    changed = []
    for n in NUMBERS:
        stars = np.load(OUT / f"optical-controls-{n}.npz")
        train, test = stars["train"], stars["test"]
        pos, f = stars["xy"], stars["flux"]
        uncorrected = radial(stars["raw_m"], pos - stars["axis"])
        radius = np.linalg.norm(pos - stars["axis"], axis=1)
        tree = cKDTree(pos)
        for i in stars["targets"]:
            name = f"LL{n}-{stars['ids'][i]:06d}"
            if name not in rows:
                continue
            r = rows[name]
            ix = np.array(tree.query_ball_point(pos[i], SEP_LIMIT))
            use = ix[
                (abs(radius[ix] - radius[i]) <= RAD_LIMIT)
                & (abs(np.log10(f[ix] / f[i])) <= FLUX_LIMIT)
            ]
            ctr = uncorrected[use[train[use]]]
            center = np.median(ctr, axis=0)
            mad = np.maximum(1e-5, 1.4826 * np.median(abs(ctr - center), axis=0))
            dist = np.linalg.norm((uncorrected[np.r_[i, use[test[use]]]] - center) / mad, axis=1)
            assert len(dist) == int(r["n_test"]) + 1 and len(ctr) == int(r["n_fit"])
            rank = (dist >= dist[0]).mean()
            r["raw_shape_rank"] = rank
            r["scanner_shape_change"] = int((rank < 0.05) != (r["shape"] == "atipica"))
            if r["scanner_shape_change"]:
                changed.append(name)
    return changed


def make_table():
    rows = read("audit")
    counts = []
    for psf in [50, 90, 95, 99]:
        use = [r for r in rows if int(r[f"psf{psf}"]) and not int(r["suspect"])]
        for radius in [2, 3, 4, 5, 6, 8]:
            nomatch = [r for r in use if float(r["modern_nearest"]) > radius]
            repeat = [r for r in nomatch if int(r["repeat_pair"]) and int(r["four_plate_isolated"])]
            counts.append(
                dict(
                    psf=psf,
                    radius=radius,
                    screened=len(use),
                    no_match=len(nomatch),
                    isolated_repeat=len(repeat),
                    profile_compatible=sum(r["shape"] == "compatible" for r in repeat),
                )
            )
    write_rows(OUT / "thresholds.csv", counts)
    rows = [r for r in rows if int(r["no_catalog"])]
    followup = index(read("followup"))
    fields = """id plate sep_index ra_local dec_local snr_detect snr_other_max expected_snr_other_p10 threshold_ratio
              gaia_arcsec ps1_arcsec psf50 psf_score four_plate_isolated repeat_state repeat_other_state
              rescan_snr_max rescan_sep_arcsec rescan_cal_radius isolated_repeat review_p50 radius_deg closest_limit 
              n_fit n_test coma_r local_coma_r coma_t local_coma_t e_r local_er e_t local_et pa_radial_deg
              p_coma status p_shape shape stable_shape raw_shape_rank scanner_shape_change width_ratio
              peak_controls peak_width_ratio response scan_controls response_p05 response_p95 response_tail""".split()
    changed = raw_test(index(rows))
    for r in rows:
        r.update(followup[r["id"]])
    compact = [{k: r[k] for k in fields} for r in rows]
    write_rows(OUT / "decisions.csv", compact)
    focus = [r for r in compact if int(r["review_p50"])]
    write_rows(OUT / "focus.csv", focus)
    audit = dict(scanner_shape_change=changed)
    for group, keep in [
        ("survivors", rows),
        ("isolated_repeat", [r for r in rows if int(r["isolated_repeat"])]),
        ("review_p50", focus),
    ]:
        vals = [r for r in keep if np.isfinite(float(r["peak_width_ratio"]))]
        good = [r for r in keep if np.isfinite(float(r["response_tail"]))]
        audit[group] = dict(
            n=len(keep),
            peak_available=len(vals),
            peak_narrower=sum(float(r["peak_width_ratio"]) < 1 for r in vals),
            peak_median=float(np.median([float(r["peak_width_ratio"]) for r in vals])),
            ratios=len(good),
            ratio_unusual=sum(float(r["response_tail"]) < 0.05 for r in good),
            typical_both=sum(
                float(r["response_tail"]) >= 0.05 and r["shape"] == "compatible" for r in good
            ),
            scanner_changes=sum(int(r["scanner_shape_change"]) for r in keep),
            stable_compatible=sum(
                r["shape"] == "compatible" and int(r["stable_shape"]) for r in keep
            ),
            min_p_shape=min(float(r["p_shape"]) for r in keep),
            min_p_coma=min(float(r["p_coma"]) for r in keep),
        )
    jwrite(OUT / "contrast.json", audit)
    return [r for r in rows if int(r["review_p50"])]


def curves(p, ids):
    pixels, bad, fraction = raw_pixels(p, p.raw[ids])
    r2 = (GX - fraction[:, 0, None, None]) ** 2 + (GY - fraction[:, 1, None, None]) ** 2
    sky = np.nanmedian(
        np.where((r2 >= 64) & (r2 <= 144) & ~bad, pixels, np.nan), axis=(1, 2), keepdims=True
    )
    amp = pixels - sky
    angles = np.arange(24) * np.pi / 12
    radii = np.arange(0, 8.01, 0.25)
    dx = radii[:, None] * np.cos(angles)
    dy = radii[:, None] * np.sin(angles)
    x = 13 + fraction[:, 0, None, None] + dx
    y = 13 + fraction[:, 1, None, None] + dy
    z = np.broadcast_to(np.arange(len(ids))[:, None, None], x.shape)
    intensity = map_coordinates(amp, [z, y, x], order=1).mean(2)
    return radii, intensity / intensity[:, :1]


def figure(rows):
    fig, axes = plt.subplots(2, 2, figsize=(11.5, 8), sharex=True, sharey=True)
    header(
        fig,
        "Perfil de luz de los cuatro casos P50 repetibles",
        "Estrellas recurrentes a menos de 6′ con una diferencia de pico ≤0,1 mag instrumental. Perfil normalizado en el centro.",
    )
    fig.subplots_adjust(left=0.093, right=0.96, top=0.793, bottom=0.15, wspace=0.13, hspace=0.39)
    lines = []
    for j, (r, ax) in enumerate(zip(rows, axes.flat, strict=True)):
        with plates([int(r["plate"])]) as (p,):
            ids = [int(r["sep_index"])] + list(map(int, r["peak_sep_ids"].split("|")))
            radii, profile = curves(p, np.array(ids))
        for k, i in enumerate(ids):
            lines.extend(
                [
                    dict(
                        id=r["id"],
                        sep_index=i,
                        kind="control" if k else "target",
                        radius_px=x,
                        intensity=y,
                    )
                    for x, y in zip(radii, profile[k])
                ]
            )
        low, med, high = np.percentile(profile[1:], [10, 50, 90], axis=0)
        ax.fill_between(
            radii, low, high, color=TEAL, alpha=0.16, label="P10–P90 de estrellas", lw=0
        )
        ax.plot(radii, med, color=TEAL, lw=2, label="Mediana de estrellas")
        ax.plot(radii, profile[0], color=WARM, lw=2, label="Señal de una placa")
        ax.axhline(0.5, color=GRAY, lw=1, ls=":")
        ax.set_title(
            r["id"] + "     ·     " + r["peak_controls"] + " estrellas", loc="left", size=11.5
        )
        ax.set(xlim=(0, 8), ylim=(-0.16, 1.17), xticks=range(9))
        ax.grid()
        if j % 2 == 0:
            ax.set_ylabel("Intensidad relativa")
        if j > 1:
            ax.set_xlabel("Radio (px)")
        note = f"FWHM relativa   {float(r['peak_width_ratio']):.3f}\nFlujo al girar     {float(r['response']):.3f}"
        ax.text(
            0.97, 0.92, note, ha="right", va="top", transform=ax.transAxes, fontsize=9.2, color=INK
        )
    fig.legend(
        *axes[0, 0].get_legend_handles_labels(),
        loc="upper left",
        bbox_to_anchor=(0.068, 0.891),
        ncol=3,
        frameon=False,
    )
    finish(
        fig,
        "perfiles",
        "Las bandas describen estrellas individuales. El flujo al girar es el cociente de las dos lecturas ajustado por la respuesta local.",
    )
    write_rows(OUT / "radial-profiles.csv", lines)


if __name__ == "__main__":
    style()
    figure(make_table())
