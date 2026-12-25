"""Signed spin-1 and spin-2 moments, matched stellar controls and scanner support."""

from concurrent.futures import ProcessPoolExecutor

import numpy as np
from scipy.ndimage import map_coordinates
from scipy.spatial import cKDTree
from shapely import contains_xy

from analyze import write_rows
from coverage import invert
from science import (
    EDGE,
    GX,
    GY,
    OUT,
    PAIRS,
    STAMP,
    local,
    photometry,
    plates,
    polygon,
    raw_pixels,
    support,
)

ANNULI = np.array([0.0, 1.0, 2.0, 2.75, 4.5])
BANDS = ["0-1", "1-2", "2-2.75", "2.75+"]
# Detector-plane radii in degrees at the plate scale. The nominal axis is a proxy.
OFFSETS = np.array([[0.0, 0.0], [500.0, 0.0], [-500.0, 0.0], [0.0, 500.0], [0.0, -500.0]])
SEP_LIMIT = 2500.0
RAD_LIMIT = 1000.0
FLUX_LIMIT = 0.15
MIN_STARS = 25
FIELD_MIN = 0.60


def project(p, positions):
    return np.column_stack(p.pattern.transform(*positions.T))


def margin(p, raw):
    if not p.pattern.axis:
        return np.full(len(raw), np.inf)
    coord = raw[:, p.pattern.axis - 1]
    return np.minimum(coord - p.pattern.raw[0], p.pattern.raw[-1] - coord)


def moments(values, x, y):
    # Calculate central moments in detector axes. Signed intensities preserve the
    # sky subtraction. A circular taper reduces neighbor contamination in the wings.
    r2 = x * x + y * y
    w = values * np.exp(-r2 / 32.0) * (r2 <= 81)
    norm = w.sum((1, 2))
    w = w / np.maximum(norm[:, None, None], 1.0)
    xc = (x * w).sum((1, 2))
    yc = (y * w).sum((1, 2))
    dx = x - xc[:, None, None]
    dy = y - yc[:, None, None]
    wr = w * (dx * dx + dy * dy)
    trace = wr.sum((1, 2))
    den = np.maximum(trace, 1e-8)
    cx = (dx * wr).sum((1, 2)) / den**1.5
    cy = (dy * wr).sum((1, 2)) / den**1.5
    e1 = (w * (dx * dx - dy * dy)).sum((1, 2)) / den
    e2 = (w * (2 * dx * dy)).sum((1, 2)) / den
    return np.c_[cx, cy, e1, e2], (norm > 0) & (trace > 0)


def radial(m, centered):
    phi = np.arctan2(centered[:, 1], centered[:, 0])
    c, s = np.cos(phi), np.sin(phi)
    c2, s2 = np.cos(2 * phi), np.sin(2 * phi)
    x, y, a, b = m.T
    return np.c_[x * c + y * s, y * c - x * s, a * c2 + b * s2, b * c2 - a * s2]


def width(values, frac):
    # Empirical diameter at half the central height of the azimuthal average.
    angle = np.arange(24) * (2 * np.pi / 24)
    radii = np.arange(0, 8.01, 0.25)[:, None]
    x = 13 + frac[:, 0, None, None] + radii * np.cos(angle)
    y = 13 + frac[:, 1, None, None] + radii * np.sin(angle)
    z = np.broadcast_to(np.arange(len(x))[:, None, None], x.shape)
    profile = map_coordinates(values, (z, y, x), order=1).mean(2)
    half = profile[:, 0] / 2
    i = np.arange(len(x))
    j = (profile < half[:, None]).argmax(1)
    d1 = profile[i, j - 1]
    d2 = profile[i, j]
    return np.where(
        (j > 0) & (half > 0), 0.5 * (j - 1 + (d1 - half) / np.maximum(d1 - d2, 1e-9)), np.nan
    )


def measure(p, coords):
    valid = margin(p, coords) > 13
    data = []
    for start in range(0, len(coords), 256):
        raw = coords[start : start + 256]
        v, bad, frac = raw_pixels(p, raw)
        x = GX - frac[:, 0, None, None]
        y = GY - frac[:, 1, None, None]
        r2 = x * x + y * y
        ann = (r2 >= 64) & (r2 <= 144)
        bg = np.nanmedian(np.where(ann & ~bad, v, np.nan), axis=(1, 2), keepdims=True)
        v = v - bg
        original, ok = moments(v, x, y)
        xx, yy = p.pattern.transform(
            np.rint(raw[:, 0, None, None]) + GX, np.rint(raw[:, 1, None, None]) + GY
        )
        corrected = project(p, raw)
        fixed, ok2 = moments(v, xx - corrected[:, 0, None, None], yy - corrected[:, 1, None, None])
        good = ok & ok2 & ~(bad & (r2 <= 100)).any((1, 2))
        data.append(np.c_[original, fixed, width(v, frac), good])
    arr = np.concatenate(data)
    return (
        arr[:, :4],
        arr[:, 4:8],
        arr[:, 8],
        valid & (arr[:, 9] == 1) & np.isfinite(arr[:, :8]).all(1),
    )


def basis(p):
    return p.wcs.wcs.crpix - 1.0, float(np.sqrt(abs(np.linalg.det(p.wcs.pixel_scale_matrix))))


def ring_info(p, xy, m, train, test, axis, scale):
    # Determine the radial sign on training stars. Check it on disjoint stars and
    # separately in each azimuth sector, so a single crowded sector cannot decide.
    pos = xy - axis
    r = np.linalg.norm(pos, axis=1) * scale
    sector = (
        np.floor((np.arctan2(pos[:, 1], pos[:, 0]) + np.pi) * 12 / (2 * np.pi)).astype(int) % 12
    )
    rotated = radial(m, pos)
    out = []
    for k, (lo, hi) in enumerate(zip(ANNULI[:-1], ANNULI[1:])):
        ring = (r >= lo) & (r < hi)
        fit = ring & train
        valid = ring & test
        row = dict(plate=p.scan.plate, zone=BANDS[k], n_fit=int(fit.sum()), n_test=int(valid.sum()))
        for col, name in ((0, "coma"), (2, "ell")):
            u = rotated[:, col]
            sign = 1 if np.median(u[fit]) > 0 else -1
            agrees = u[valid] * sign > 0
            blocks = [
                np.median(u[valid & (sector == s)])
                for s in range(12)
                if np.sum(valid & (sector == s)) >= 10
            ]
            proportion = np.mean(np.array(blocks) * sign > 0)
            f = np.mean(agrees)
            ok = f >= FIELD_MIN and len(blocks) >= 8 and proportion >= 0.75
            row.update(
                {
                    name + "_sign": sign,
                    name + "_train": np.median(u[fit]),
                    name + "_radial": np.median(u[valid]),
                    name + "_tangent": np.median(rotated[valid, col + 1]),
                    name + "_mad": 1.4826 * np.median(abs(u[valid] - np.median(u[valid]))),
                    name + "_agree": f,
                    name + "_sectors": len(blocks),
                    name + "_coherent": proportion,
                    name + "_usable": int(ok),
                }
            )
        out.append(row)
    return out


def matched_controls(p, pos, flux, train, test, targets, axis, scale, m, raw_m, fwhm, rings):
    raw = radial(raw_m, pos - axis)
    transformed = radial(m, pos - axis)
    r = np.linalg.norm(pos - axis, axis=1)
    tree = cKDTree(pos[train | test])
    available = np.flatnonzero(train | test)
    rows = []
    for i in targets:
        k = int(np.searchsorted(ANNULI[1:], r[i] * scale))
        ring = rings[k]
        near = available[tree.query_ball_point(pos[i], SEP_LIMIT)]
        dr = abs(r[near] - r[i])
        brightness = abs(np.log10(flux[near] / flux[i]))
        sel = (dr <= RAD_LIMIT) & (brightness <= FLUX_LIMIT)
        nearby = near[sel]
        fit = nearby[train[nearby]]
        val = nearby[test[nearby]]
        ct, st, et, bt = transformed[i]
        row = dict(
            zone=BANDS[k],
            radius_deg=r[i] * scale,
            axis_angle_deg=np.rad2deg(np.arctan2(*(pos[i] - axis)[::-1])),
            coma_r=ct,
            coma_t=st,
            coma_angle_deg=np.rad2deg(np.arctan2(st, ct)),
            e_r=et,
            e_t=bt,
            pa_radial_deg=0.5 * np.rad2deg(np.arctan2(bt, et)),
            delta_scanner_coma=ct - raw[i, 0],
            delta_scanner_e=et - raw[i, 2],
            fwhm_px=fwhm[i],
            n_fit=len(fit),
            n_test=len(val),
            radial_signal=ring["coma_usable"],
            expected_sign=ring["coma_sign"],
        )
        out = {
            "fwhm_local": np.nan,
            "width_ratio": np.nan,
            "local_coma_r": np.nan,
            "local_coma_t": np.nan,
            "local_er": np.nan,
            "local_et": np.nan,
            "agree_local": np.nan,
            "distance_score": np.nan,
            "p_shape": np.nan,
            "p_coma": np.nan,
            "status": "insuficiente",
            "shape": "sin_control",
        }
        if min(len(fit), len(val)) >= MIN_STARS and np.isfinite(transformed[i]).all():
            center = np.median(transformed[fit], axis=0)
            scatter = np.maximum(
                1e-5, 1.4826 * np.median(np.abs(transformed[fit] - center), axis=0)
            )
            # The test set ranks distances empirically, including the covariance and tails.
            z = (transformed[np.r_[i, val]] - center) / scatter
            coma = np.linalg.norm(z[:, :2], axis=1)
            dist = np.linalg.norm(z, axis=1)
            p_shape = (1 + np.sum(dist[1:] >= dist[0])) / len(dist)
            p_coma = (1 + np.sum(coma[1:] >= coma[0])) / len(coma)
            sign = ring["coma_sign"]
            agree = np.mean(sign * transformed[val, 0] > 0)
            usable = (
                ring["coma_usable"]
                and agree >= FIELD_MIN
                and sign * center[0] > 0
                and r[i] * scale >= 1.0
            )
            local_width = np.nanmedian(fwhm[nearby])
            shape = "atipica" if p_shape < 0.05 else "compatible"
            status = "sin_potencia"
            if usable:
                status = "concuerda" if sign * ct > 0 and p_coma >= 0.05 else "discrepa"
            out = dict(
                fwhm_local=local_width,
                width_ratio=fwhm[i] / local_width,
                local_coma_r=center[0],
                local_coma_t=center[1],
                local_er=center[2],
                local_et=center[3],
                agree_local=agree,
                distance_score=dist[0],
                p_shape=p_shape,
                p_coma=p_coma,
                status=status,
                shape=shape,
            )
        row.update(out)
        rows.append(row)
    return rows


def scanner_support(p, q, axis, scale):
    def limit(scan):
        edge = EDGE + STAMP + 6
        ny, nx = scan.hdu.shape
        region = polygon(scan.wcs, (edge, edge, nx - edge, ny - edge), 2049)
        for x0, y0, x1, y1 in scan.fixed:
            d = STAMP + 6
            region = region.difference(polygon(scan.wcs, (x0 - d, y0 - d, x1 + d, y1 + d)))
        return region

    baseline = limit(p).intersection(limit(q))
    primary = support(p)
    common = primary.intersection(support(q))
    side = 768
    axis_deg = (np.arange(side) + 0.5) * 6 / side - 3
    x, y = np.meshgrid(axis_deg, axis_deg)
    use = contains_xy(baseline, x, y)
    x, y = x[use], y[use]
    own = contains_xy(primary, x, y)
    pair = contains_xy(common, x, y)
    points = invert(x, y)
    from science import from_spatial

    raw = np.column_stack(p.wcs.world_to_pixel(from_spatial(points)))
    r = np.linalg.norm(raw - axis, axis=1) * scale
    table = []
    for k, (lo, hi) in enumerate(zip(ANNULI[:-1], ANNULI[1:])):
        w = (r >= lo) & (r < hi)
        table.append(
            dict(
                plate=p.scan.plate,
                zone=BANDS[k],
                base_area=w.sum() * 36 / side**2,
                own_loss=1 - np.mean(own[w]),
                pair_loss=1 - np.mean(pair[w]),
                retained=(pair & w).sum() * 36 / side**2,
                nominal_total=baseline.area,
                supported_total=common.area,
            )
        )
    return table


def process(pair):
    reg = np.load(OUT / f"registration-{pair[0]}-{pair[1]}.npz")
    out = []
    summaries = []
    coverage = []
    with plates(pair) as scans:
        for p, q, key in ((scans[0], scans[1], "ia"), (scans[1], scans[0], "ib")):
            n = p.scan.plate
            axis, scale = basis(p)
            qa = np.load(OUT / f"oneway-{n}-{q.scan.plate}.npz")
            mask = qa["accepted"]
            candidates = qa["ids"][mask]
            values = dict(zip(qa["columns"], qa["values"][mask].T))
            ids = reg[key]
            train_ids = ids[reg["train"]]
            stars = ids[cKDTree(p.raw).query(p.raw[ids], k=2, workers=2)[0][:, 1] > 14]
            widths = np.sqrt(p.catalog["a"] * p.catalog["b"])
            sigma = local(cKDTree(p.xy[train_ids]), widths[train_ids], p.xy[stars], k=60)[0]
            fa = photometry(p, p.raw[stars], sigma)
            noise = float(np.load(OUT / f"sky-{n}.npz")["scale"])
            valid = (fa[:, 2] / noise >= 7) & (fa[:, 6] == 1) & (margin(p, p.raw[stars]) > 13)
            star_ids = stars[valid]
            ix = np.r_[star_ids, candidates]
            target = np.arange(len(star_ids), len(ix))
            raw = p.raw[ix]
            pos = project(p, raw)
            flux = np.r_[fa[valid, 0], values["flux_self"]]
            raw_m, m, fwhm, good = measure(p, raw)
            train = np.isin(ix, train_ids) & good
            test = np.isin(ix, ids[reg["hold"]]) & good
            train[target] = False
            test[target] = False
            if not np.all(good[target]):
                raise ValueError("Incomplete optical stamps")
            mraw = margin(p, p.raw[candidates])
            companion = margin(q, np.c_[values["other_x"], values["other_y"]])
            results = []
            for dx, dy in OFFSETS:
                anchor = axis + np.array([dx, dy])
                rings = ring_info(p, pos, m, train, test, anchor, scale)
                for entry in rings:
                    entry.update(shift_x=dx, shift_y=dy)
                summaries.extend(rings)
                records = matched_controls(
                    p, pos, flux, train, test, target, anchor, scale, m, raw_m, fwhm, rings
                )
                results.append(records)
            coverage.extend(scanner_support(p, q, axis, scale))
            controls = radial(m, pos - axis)
            np.savez_compressed(
                OUT / f"optical-controls-{n}.npz",
                ids=ix,
                xy=pos,
                flux=flux,
                train=train,
                test=test,
                targets=target,
                axis=axis,
                scale=scale,
                raw_m=raw_m,
                m=m,
                radial=controls,
                fwhm=fwhm,
                margin=margin(p, raw),
            )
            for k, i in enumerate(candidates):
                fid = f"LL{n}-{i:06d}"
                row = dict(
                    id=fid,
                    plate=n,
                    sep_index=int(i),
                    nominal_x=axis[0],
                    nominal_y=axis[1],
                    scan_margin=mraw[k],
                    companion_margin=companion[k],
                    closest_limit=min(mraw[k], companion[k]),
                )
                row.update(results[0][k])
                row["stable_status"] = int(
                    all(data[k]["status"] == row["status"] for data in results)
                )
                row["stable_shape"] = int(all(data[k]["shape"] == row["shape"] for data in results))
                row["axis_spread_coma"] = np.ptp([data[k]["coma_r"] for data in results])
                row["axis_variants"] = "|".join(data[k]["status"] for data in results)
                out.append(row)
            print(
                n,
                len(star_ids),
                int(train.sum()),
                int(test.sum()),
                [
                    (r["zone"], round(r["coma_agree"], 3), round(r["ell_agree"], 3))
                    for r in summaries
                    if r["plate"] == n and r["shift_x"] == r["shift_y"] == 0
                ],
                flush=True,
            )
    return out, summaries, coverage


if __name__ == "__main__":
    with ProcessPoolExecutor(max_workers=2) as pool:
        groups = list(pool.map(process, PAIRS))
    for name, tables in zip(["optics", "optical-rings", "scanner-coverage"], zip(*groups)):
        write_rows(OUT / f"{name}.csv", sum(tables, []))
