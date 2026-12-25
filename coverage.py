"""Area accounting on an equal-area sky grid, and spatial resampling uncertainty."""

import json
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from scipy.spatial import cKDTree
from shapely import contains_xy
from shapely.ops import unary_union

from analyze import write_rows
from science import (
    GX,
    GY,
    OUT,
    PAIRS,
    bins,
    jwrite,
    local,
    plates,
    raw_pixels,
    support,
)


def invert(x, y):
    x, y = np.deg2rad(x), np.deg2rad(y)
    r2 = x * x + y * y
    factor = np.sqrt(1 - r2 / 4)
    return np.rad2deg(np.c_[np.arctan2(x * factor, 1 - r2 / 2), np.arcsin(y * factor)]) * 3600


def clean_pixels(p, raw):
    answer = []
    for start in range(0, len(raw), 2048):
        v, bad, _ = raw_pixels(p, raw[start : start + 2048])
        answer.append(~bad[:, GX**2 + GY**2 <= 10**2].any(1))
    return np.concatenate(answer)


def measure(a, b, ia, ib, train, qa, area, side):
    x = np.arange(side) * 6 / side + 3 / side - 3
    xx, yy = np.meshgrid(x, x)
    keep = contains_xy(area, xx, yy)
    xy = invert(xx[keep], yy[keep])
    unit = 36 / side**2
    idx = ia[train]
    offsets, radius = local(cKDTree(a.xy[idx]), b.xy[ib[train]] - a.xy[idx], xy)
    raw = a.back(xy)
    comp = b.back(xy + offsets)
    finite = a.usable(raw) & b.usable(comp)
    tr = np.load(OUT / f"transfer-{a.scan.plate}-{b.scan.plate}.npz")
    rphot = cKDTree(a.xy[ia[tr["idx"]]]).query(xy, k=[120], workers=2)[0][:, 0]
    cells = np.array([v["p95"] for v in qa["cells"]])
    reg = finite & (radius < 500) & (cells[bins(xy)] < 3)
    geo = reg & (rphot < 900)
    usable = np.zeros(len(geo), bool)
    usable[geo] = clean_pixels(a, raw[geo]) & clean_pixels(b, comp[geo])
    if side == 512:
        m = np.full(keep.shape, -1, "i1")
        m[keep] = reg.astype(int) + geo.astype(int) + usable.astype(int)
        np.savez_compressed(OUT / f"area-{a.scan.plate}.npz", classes=m, axis=x)
    return dict(
        plate=a.scan.plate,
        grid=side,
        geometry=unit * len(xy),
        projectable=unit * finite.sum(),
        registration=unit * reg.sum(),
        calibration=unit * geo.sum(),
        apertures=unit * usable.sum(),
    )


def bootstrap(plate):
    # Retain correlated observations by resampling native test tiles as clusters.
    rng = np.random.default_rng(20261224 + plate)
    with np.load(OUT / f"injections-{plate}.npz") as record:
        a = record["values"]
        scale = float(record["scale"])
    bad = np.load(OUT / f"environment-{plate}.npz")["injection_flags"]
    accepted = (a[:, 8] > 0) & ~bad
    typical = (a[:, 9] > 0) & ~bad
    tile = a[:, 3].astype(int)
    sample = rng.integers(0, 128, (2000, 128))
    rows = []
    for level in np.unique(a[:, 2]):
        use = a[:, 2] == level
        counts = np.bincount(tile[use], minlength=128)
        trials = counts[sample].sum(1)
        row = dict(plate=plate, level=int(level), flux=scale * level, n=int(use.sum()))
        for key, valid in [
            ("sep", a[:, 4] > 0),
            ("new", a[:, 5] > 0),
            ("initial", a[:, 7] > 0),
            ("screened", accepted),
            ("typical", typical),
        ]:
            found = use & valid
            tally = np.bincount(tile[found], minlength=128)
            low, high = np.percentile(tally[sample].sum(1) / trials, [2.5, 97.5])
            row[key] = int(found.sum())
            row[key + "_fraction"] = float(found.sum() / use.sum())
            row[key + "_lo"] = low
            row[key + "_hi"] = high
        rows.append(row)
    return rows


def one_pair(pair):
    key = "-".join(map(str, pair))
    stats = json.loads((OUT / f"pair-{key}.json").read_text())["astrometry"]
    reg = np.load(OUT / f"registration-{key}.npz")
    ia, ib, train = reg["ia"], reg["ib"], reg["train"]
    areas = []
    sensitivity = []
    with plates(pair) as (a, b):
        area = support(a).intersection(support(b))
        for p, q, i, j in ((a, b, ia, ib), (b, a, ib, ia)):
            for side in (256, 512):
                row = measure(p, q, i, j, train, stats, area, side)
                areas.append(row)
                print(row, flush=True)
            sensitivity.extend(bootstrap(p.scan.plate))
        return area, areas, sensitivity


if __name__ == "__main__":
    with ProcessPoolExecutor(max_workers=2) as pool:
        products = list(pool.map(one_pair, PAIRS))
    polygons, areas, trials = zip(*products)
    write_rows(OUT / "areas.csv", sum(areas, []))
    write_rows(OUT / "recovery.csv", sum(trials, []))
    jwrite(
        OUT / "footprint.json",
        dict(
            union=unary_union(polygons).area,
            intersection=polygons[0].intersection(polygons[1]).area,
            sum_pairs=sum(r.area for r in polygons),
        ),
    )
