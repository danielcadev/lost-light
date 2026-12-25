"""Full-field differential plate search with holdout registration and pixel controls."""

import json
from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from contextlib import ExitStack, contextmanager
from dataclasses import dataclass

import astropy.units as u
import numpy as np
from astropy.io import fits
from scipy.spatial import cKDTree

from analyze import (
    EDGE,
    get_solutions,
    overlap,
    pixel_to_sky,
    polygon,
    read_rows,
    scan_geometry,
    scanner_pattern,
)
from fetch import CENTER, DATA, PAIRS, SCANS, fits_path
from science_extract import CONFIG
from science_extract import OUT as CATALOGS

OUT = CATALOGS.parent / "validation"

STAMP = 13
AXIS = np.arange(-STAMP, STAMP + 1)
GY, GX = np.meshgrid(AXIS, AXIS, indexing="ij")
GRID = 8
POS_SNR = 10
EXPECTED_SNR = 10
ABSENCE_SNR = 3.5


def spatial(sky):
    east, north = CENTER.spherical_offsets_to(sky)
    return np.column_stack((east.arcsec, north.arcsec))


def from_spatial(xy):
    return CENTER.spherical_offsets_by(xy[:, 0] * u.arcsec, xy[:, 1] * u.arcsec)


def pct(x, q):
    x = np.asarray(x)
    return float(np.percentile(x[np.isfinite(x)], q)) if np.isfinite(x).any() else None


def crop_stats(x):
    return [pct(x, q) for q in (10, 50, 90)]


def jwrite(path, obj):
    path.write_text(json.dumps(obj, indent=2, allow_nan=False) + "\n")


@dataclass
class Plate:
    scan: object
    wcs: object
    full: object
    trimmed: object
    pattern: object
    hdu: object
    rows: np.ndarray
    catalog: dict
    raw: np.ndarray
    xy: np.ndarray
    segment: np.ndarray
    fixed: list

    @classmethod
    def read(cls, s, hdus, sol, archived, process, pattern_rows):
        wcs, full, trim, fixed, _ = scan_geometry(s, sol, archived)
        pattern = scanner_pattern(s, sol, process, pattern_rows)
        with np.load(CATALOGS / f"sep-{s.scan}.npz") as data:
            if json.loads(str(data["config"])) != dict(CONFIG, fixed_rectangles=fixed):
                raise ValueError(f"Stale extraction for {s.scan}")
            rows = data["sources"]
            catalog = dict(zip(data["fields"], rows.T, strict=True))
            segment = data["tile_qa"]
        raw = rows[:, :2]
        xc, yc = pattern.transform(*raw.T)
        sky = spatial(pixel_to_sky(wcs, xc, yc))
        return cls(s, wcs, full, trim, pattern, hdus[0], rows, catalog, raw, sky, segment, fixed)

    def back(self, xy):
        return np.column_stack(
            self.pattern.transform(*self.wcs.world_to_pixel(from_spatial(xy)), inverse=True)
        )

    def usable(self, raw):
        x, y = raw.T
        nx, ny = self.hdu.header["NAXIS1"], self.hdu.header["NAXIS2"]
        pad = STAMP + 6
        good = (x >= EDGE + pad) & (x < nx - EDGE - pad) & (y >= EDGE + pad) & (y < ny - EDGE - pad)
        for x0, y0, x1, y1 in self.fixed:
            good &= ~((x >= x0 - pad) & (x < x1 + pad) & (y >= y0 - pad) & (y < y1 + pad))
        return good

    def quality(self):
        p = self.catalog
        return (
            np.isfinite(self.xy).all(1)
            & self.usable(self.raw)
            & (p["flag"] == 0)
            & (p["a"] > 0)
            & (p["b"] >= 0.60)
            & (p["a"] < 10)
            & (p["a"] < 2.3 * p["b"])
            & (p["npix"] >= 7)
            & (p["flux"] > 0)
            & (p["peak"] > 6 * p["rms"])
        )


def clean_pairs(a, b):
    ia = np.flatnonzero(a.quality())
    ib = np.flatnonzero(b.quality())
    ta = cKDTree(a.xy[ia])
    tb = cKDTree(b.xy[ib])
    dd, j = tb.query(a.xy[ia], k=2, workers=2)
    back, rev = ta.query(b.xy[ib], k=2, workers=2)
    k = np.arange(len(ia))
    use = (rev[j[:, 0], 0] == k) & (dd[:, 0] < 4) & (dd[:, 1] > 6) & (back[j[:, 0], 1] > 6)
    return ia[use], ib[j[use, 0]]


def train_split(xy):
    # Fixed seeded split used exclusively for registration and photometric calibration.
    ids = np.random.default_rng(56309).permutation(len(xy))
    return ids[: len(ids) // 2], ids[len(ids) // 2 :]


def local(tree, values, xy, k=40):
    distances, idx = tree.query(xy, k=k, workers=2)
    return np.median(values[idx], axis=1), distances[:, -1]


def bins(xy):
    # 8 x 8 sky grid with approximately 0.75 degrees per cell.
    coord = np.clip(np.floor((xy / 3600 + 3) / 0.75).astype(int), 0, 7)
    return coord[:, 1] * GRID + coord[:, 0]


def raw_pixels(plate, raw):
    """Extract integer-grid patches and usable pixels around predicted coordinates."""
    positions = raw
    xi = np.rint(positions[:, 0]).astype(int)
    yi = np.rint(positions[:, 1]).astype(int)
    arr = plate.hdu.data[yi[:, None, None] + GY, xi[:, None, None] + GX]
    value = arr.astype(np.float32) * plate.hdu.header.get("BSCALE", 1) + plate.hdu.header.get(
        "BZERO", 0
    )
    bad = ~np.isfinite(value) | (value <= 0) | (value >= 65520)
    if "BLANK" in plate.hdu.header:
        bad |= arr == plate.hdu.header["BLANK"]
    for a, b, c, d in plate.fixed:
        px = xi[:, None, None] + GX
        py = yi[:, None, None] + GY
        bad |= (px >= a) & (px < c) & (py >= b) & (py < d)
    return -value, bad, positions - np.stack((xi, yi), axis=1)


def photometry(plate, raw, width, *, test_offsets=False, patches=None):
    result = np.full((len(raw), 7), np.nan)
    valid = np.flatnonzero(plate.usable(raw) & np.isfinite(width) & (width > 0.55) & (width < 12))
    offsets = [(0, 0)]
    if test_offsets:
        offsets += [(x, y) for y in (-2, 0, 2) for x in (-2, 0, 2) if (x, y) != (0, 0)]
    for start in range(0, len(valid), 384):
        ids = valid[start : start + 384]
        if patches is None:
            v, bad, frac = raw_pixels(plate, raw[ids])
        else:
            v, bad, frac = (part[ids] for part in patches)
        sig = width[ids, None, None]
        dx = GX - frac[:, 0, None, None]
        dy = GY - frac[:, 1, None, None]
        rr = dx * dx + dy * dy
        annulus = (rr >= 8**2) & (rr <= 12**2)
        sample = np.where(annulus & ~bad, v, np.nan)
        # A fully masked annulus is skipped before the robust background measurement.
        good = np.sum(np.isfinite(sample), axis=(1, 2)) > 100
        if not np.any(good):
            continue
        ids = ids[good]
        sample = sample[good]
        v = v[good]
        bad = bad[good]
        dx = dx[good]
        dy = dy[good]
        rr = rr[good]
        sig = sig[good]
        bg = np.nanmedian(sample, axis=(1, 2), keepdims=True)
        rms = 1.4826 * np.nanmedian(np.abs(sample - bg), axis=(1, 2))
        aperture = rr <= 6**2
        clean = np.sum(bad & (rr <= 9**2), axis=(1, 2)) == 0
        rms = np.where(rms > 0, rms, np.nan)
        resid = np.where(bad, 0.0, v - bg)
        snr = []
        f0 = e0 = chi = aperture_flux = None
        for ox, oy in offsets:
            r2 = (dx - ox) ** 2 + (dy - oy) ** 2
            k = np.exp(-r2 / (2 * sig**2))
            k /= k.sum(axis=(1, 2), keepdims=True)
            use = (r2 <= 6**2) & ~bad
            den = np.sum(k * k * use, axis=(1, 2))
            flux = np.sum(resid * k * use, axis=(1, 2)) / np.where(den > 0, den, np.nan)
            error = rms / np.sqrt(den)
            snr.append(flux / error)
            if ox == 0 and oy == 0:
                f0, e0 = flux, error
                inner = r2 <= 5**2
                diff = resid - flux[:, None, None] * k
                model = np.maximum(np.abs(flux[:, None, None] * k), 0)
                chi = np.sqrt(
                    np.sum(
                        inner * (diff**2) / (rms[:, None, None] ** 2 + (0.15 * model) ** 2),
                        axis=(1, 2),
                    )
                    / np.sum(inner, axis=(1, 2))
                )
                aperture_flux = np.sum(resid * aperture, axis=(1, 2))
        result[ids] = np.column_stack(
            (f0, e0, snr[0], np.max(snr, axis=0), chi, aperture_flux, clean.astype(float))
        )
    return result


def distribution(d, dx):
    return dict(
        n=len(d),
        p50=pct(d, 50),
        p90=pct(d, 90),
        p95=pct(d, 95),
        median_east=pct(dx[:, 0], 50),
        median_north=pct(dx[:, 1], 50),
    )


def fit_pair(a, b):
    ia, ib = clean_pairs(a, b)
    dxy = b.xy[ib] - a.xy[ia]
    train, hold = train_split(a.xy[ia])
    anchor = cKDTree(a.xy[ia][train])
    prediction, radius = local(anchor, dxy[train], a.xy[ia][hold])
    rawdelta = dxy[hold]
    delta = rawdelta - prediction
    cell = bins(a.xy[ia][hold])
    center = np.max(np.abs(a.xy[ia][hold]), axis=1) < 3600
    edge = np.max(np.abs(a.xy[ia][hold]), axis=1) > 2.35 * 3600
    distance = np.linalg.norm(delta, axis=1)
    training_width = []
    for p, i in ((a, ia), (b, ib)):
        width = np.sqrt(p.catalog["a"][i] * p.catalog["b"][i])
        training_width.append(width)
    qa = {
        "train": len(train),
        "holdout": len(hold),
        "radius_arcsec": crop_stats(radius),
        "geometric_full": overlap(a.full, b.full),
        "geometric_trimmed": overlap(a.trimmed, b.trimmed),
        "boundary_shared_deg2": {
            str(n): a.full.intersection(b.full).area
            if n == 513
            else polygon(
                a.wcs, (-0.5, -0.5, a.hdu.header["NAXIS1"] - 0.5, a.hdu.header["NAXIS2"] - 0.5), n
            )
            .intersection(
                polygon(
                    b.wcs,
                    (-0.5, -0.5, b.hdu.header["NAXIS1"] - 0.5, b.hdu.header["NAXIS2"] - 0.5),
                    n,
                )
            )
            .area
            for n in (129, 513, 2049)
        },
        "holdout_regions": {},
        "cells": [],
    }
    for name, mask in (
        ("all", np.ones(len(hold), bool)),
        ("center", center),
        ("edge", edge),
        ("intermediate", ~center & ~edge),
    ):
        qa["holdout_regions"][name] = {
            "before": distribution(np.linalg.norm(rawdelta[mask], axis=1), rawdelta[mask]),
            "after": distribution(distance[mask], delta[mask]),
        }
    for c in range(64):
        iscell = cell == c
        qa["cells"].append(dict(cell=c, **distribution(distance[iscell], delta[iscell])))
    qa["supported"] = overlap(support(a), support(b))
    qa["scanner_limits_px"] = {
        str(p.scan.plate): p.pattern.raw[[0, -1]].tolist() if p.pattern.axis else None
        for p in (a, b)
    }
    np.savez_compressed(
        OUT / f"registration-{a.scan.plate}-{b.scan.plate}.npz",
        ia=ia,
        ib=ib,
        train=train,
        hold=hold,
        xy=a.xy[ia],
        shift=dxy,
        hold_before=rawdelta,
        hold_after=delta,
        cell=cell,
        anchor_radius=radius,
    )
    return ia, ib, dxy, train, hold, training_width, qa


def support(p):
    """Continuous support of usable() in corrected WCS coordinates."""
    pad = STAMP + 6
    nx, ny = p.hdu.header["NAXIS1"], p.hdu.header["NAXIS2"]
    margin = EDGE + pad
    lo = np.array([margin, margin], float)
    hi = np.array([nx - margin, ny - margin], float)
    if p.pattern.axis:
        i = p.pattern.axis - 1
        lo[i] = max(lo[i], p.pattern.raw[0])
        hi[i] = min(hi[i], p.pattern.raw[-1])

    def footprint(lower, upper):
        return polygon(p.wcs, (*p.pattern.transform(*lower), *p.pattern.transform(*upper)), 2049)

    region = footprint(lo, hi)
    for a, b, c, d in p.fixed:
        lower = np.maximum(lo, [a - pad, b - pad])
        upper = np.minimum(hi, [c + pad, d + pad])
        if np.all(upper > lower):
            region = region.difference(footprint(lower, upper))
    return region


@contextmanager
def plates(numbers):
    solutions = get_solutions()
    archive = {int(r["scan_id"]): r for r in read_rows(DATA / "scans.xml")}
    processes = {int(r["process_id"]): r for r in read_rows(DATA / "processes.xml")}
    rows = read_rows(DATA / "scanner-pattern.xml")
    lookup = {s.plate: s for s in SCANS}
    with ExitStack() as stack:
        selected = []
        for n in numbers:
            s = lookup[n]
            hdus = stack.enter_context(
                fits.open(fits_path(s), memmap=True, do_not_scale_image_data=True)
            )
            selected.append(
                Plate.read(
                    s, hdus, solutions[s.solution], archive[s.scan], processes[s.process], rows
                )
            )
        yield selected


def noise_controls(p, ctl, widths, *, destination=None):
    """Measure correlated noise at fixed blank positions with the local stellar width."""
    rng = np.random.default_rng(2273 + p.scan.scan)
    positions = rng.uniform(
        [275, 275], [p.hdu.header["NAXIS1"] - 275, p.hdu.header["NAXIS2"] - 275], (12500, 2)
    )
    selected = p.usable(positions) & (cKDTree(p.raw).query(positions)[0] > 9)
    xy = spatial(pixel_to_sky(p.wcs, *p.pattern.transform(*positions[selected].T)))
    valid = np.isfinite(xy).all(1)
    positions = positions[selected][valid]
    sigma, _ = local(cKDTree(p.xy[ctl]), widths, xy[valid], k=60)
    blank = photometry(p, positions, sigma, test_offsets=True)
    good = (blank[:, 6] == 1) & np.isfinite(blank[:, 3])
    blank, positions, sigma = blank[good], positions[good], sigma[good]
    # Split noise estimation and false-veto measurement to avoid fitting and testing on the same stamps.
    base = blank[::2, 2]
    noise = 1.4826 * float(np.median(abs(base - np.median(base))))
    if len(base) < 1000 or not 1 < noise < 12:
        raise ValueError(f"Invalid blank sample for {p.scan.plate}")
    test = blank[1::2]
    np.savez_compressed(
        destination or OUT / f"sky-{p.scan.plate}.npz",
        raw=positions,
        sigma=sigma,
        phot=blank,
        scale=noise,
    )
    return dict(
        noise=noise,
        n_cal=len(base),
        n_test=len(test),
        blank_snr=crop_stats(test[:, 2] / noise),
        max_p90=pct(test[:, 3] / noise, 90),
        false_veto=int((test[:, 3] / noise >= ABSENCE_SNR).sum()),
        empirical_error=crop_stats(test[:, 1] * noise),
    )


def transfer(a, b, ia, ib, train, widths):
    rng = np.random.default_rng(4761 + a.scan.scan)
    idx = rng.choice(train, min(len(train), 24000), replace=False)
    xy = a.xy[ia[idx]]
    # The same fixed local kernels for calibration and the search, including faint detections.
    neighbors = cKDTree(xy).query(xy, k=61, workers=2)[1][:, 1:]
    sa, sb = [np.median(w[idx][neighbors], axis=1) for w in widths]
    fa = photometry(a, a.raw[ia[idx]], sa)
    fb = photometry(b, b.raw[ib[idx]], sb)
    ratio = fb[:, 0] / fa[:, 0]
    good = (
        (fa[:, 2] > 14)
        & (fb[:, 2] > 10)
        & (fa[:, 6] == 1)
        & (fb[:, 6] == 1)
        & (ratio > 0.05)
        & (ratio < 20)
    )
    if good.sum() < 1000:
        raise ValueError("Insufficient plate transfer sample")
    return idx[good], fa[good, 0], ratio[good]


def calibration_at(tree, widths, centers, control_flux, ratio, detected_flux):
    """Use 120 neighbors for local widths, 40 of similar brightness for transfer."""
    distances, idx = tree.query(centers, k=120, workers=2)
    sa, sb = [np.median(w[idx[:, :60]], axis=1) for w in widths]
    if callable(detected_flux):
        measured = detected_flux(sa)
        flux = measured[:, 0]
    else:
        flux = detected_flux
        measured = None
    diff = np.abs(np.log(np.maximum(flux[:, None], 1.0) / control_flux[idx]))
    close = np.argpartition(diff, 39, axis=1)[:, :40]
    used = np.take_along_axis(idx, close, axis=1)
    r10, r50, r90 = np.percentile(ratio[used], [10, 50, 90], axis=1)
    return sa, sb, r10, r50, r90, distances[:, -1], idx[:, :60], measured


def morphology(p, ids, training, neighbors, near, reference=None):
    cat = p.catalog
    w = np.sqrt(cat["a"] * cat["b"])
    elongation = cat["a"] / np.maximum(cat["b"], 0.001)
    ref = cat if reference is None else reference.catalog
    aa, bb = ref["a"][training], ref["b"][training]
    shape_hi = np.percentile((aa / bb)[neighbors], 95, axis=1)
    width_lo, width_hi = np.percentile(np.sqrt(aa * bb)[neighbors], [3, 97], axis=1)
    return (
        p.quality()[ids]
        & (elongation[ids] <= np.minimum(1.65, shape_hi + 0.15))
        & (w[ids] >= np.maximum(0.70, 0.80 * width_lo))
        & (w[ids] <= 1.18 * width_hi)
        & (near > 8)
    )


def bright_distance(plate, raw, exclude=None):
    # Include objects flagged by SEP, e.g. saturated structures. Never veto a source with itself.
    bright = np.flatnonzero(plate.catalog["flux"] >= np.percentile(plate.catalog["flux"], 99))
    d, j = cKDTree(plate.raw[bright]).query(raw, k=2)
    return d[:, 0] if exclude is None else np.where(bright[j[:, 0]] == exclude, d[:, 1], d[:, 0])


def process_dir(a, b, pair_data, reverse, noise_a, noise_b):
    ia, ib, dxy, train, hold, widths, qa = pair_data
    if reverse:
        ia, ib, dxy, widths = ib, ia, -dxy, widths[::-1]
    label = f"{a.scan.plate}-{b.scan.plate}"
    train_tree = cKDTree(a.xy[ia[train]])
    source_ids = np.flatnonzero(np.isfinite(a.xy).all(1) & a.usable(a.raw))
    other_ids = np.flatnonzero(np.isfinite(b.xy).all(1))
    tree = cKDTree(b.xy[other_ids])
    offset, radius = local(train_tree, dxy[train], a.xy[source_ids])
    predicted = a.xy[source_ids] + offset
    other_raw = b.back(predicted)
    dcat = tree.query(predicted, workers=2)[0]
    common = b.usable(other_raw)
    unmatched = common & (dcat > 4)
    obs = source_ids[unmatched]
    opos = other_raw[unmatched]
    cel = bins(a.xy[obs])
    phot_idx, calflux, ratio = transfer(a, b, ia, ib, train, widths)
    phot_tree = cKDTree(a.xy[ia[phot_idx]])
    cal_widths = [w[phot_idx] for w in widths]

    def calibrate(idx):
        return calibration_at(
            phot_tree, cal_widths, a.xy[idx], calflux, ratio, lambda w: photometry(a, a.raw[idx], w)
        )

    sigma1, sigma2, ratio10, ratio50, ratio90, cal_radius, ij, phot1 = calibrate(obs)
    phot2 = photometry(b, opos, sigma2, test_offsets=True)
    p = a.catalog
    w = np.sqrt(p["a"][obs] * p["b"][obs])
    elongation = p["a"][obs] / np.maximum(p["b"][obs], 0.001)
    image_tree = cKDTree(a.xy[np.isfinite(a.xy).all(1)])
    own_dist = image_tree.query(a.xy[obs], k=2, workers=2)[0][:, 1]
    shape = morphology(a, obs, ia[phot_idx], ij, own_dist)
    goodpixels = (phot1[:, 6] == 1) & (phot2[:, 6] == 1)
    snr1 = phot1[:, 2] / noise_a
    snr2 = phot2[:, 3] / noise_b
    conservative = phot1[:, 0] * ratio10 / phot2[:, 1] / noise_b
    limits = ABSENCE_SNR * phot2[:, 1] * noise_b / np.maximum(phot1[:, 0] * ratio50, 1.0)
    pos = (snr1 >= POS_SNR) & (phot1[:, 4] < 2.8)
    depth = (conservative >= EXPECTED_SNR) & (cal_radius < 900)
    blank2 = snr2 < ABSENCE_SNR
    fit_radius = radius[unmatched]
    alignment = (np.array([qa["cells"][int(c)]["p95"] or 99 for c in cel]) < 3) & (fit_radius < 500)
    clump = cKDTree(a.raw[obs]).query_ball_point(a.raw[obs], 25.0, return_length=True, workers=2)
    bright_d = np.minimum(bright_distance(a, a.raw[obs], obs), bright_distance(b, opos))
    surroundings = (clump <= 3) & (bright_d > 22)
    names = (
        "morphology",
        "pixels",
        "positive",
        "depth",
        "forced_blank",
        "registration",
        "surroundings",
    )
    cuts = np.array([shape, goodpixels, pos, depth, blank2, alignment, surroundings])
    cumul = np.logical_and.accumulate(cuts, axis=0)
    accepted = cumul[-1]
    rng = np.random.default_rng(1284 + a.scan.scan)
    hidx = rng.choice(hold, min(len(hold), 8000), replace=False)
    hp, _ = local(train_tree, dxy[train], a.xy[ia[hidx]])
    ref_at = b.back(a.xy[ia[hidx]] + hp)
    _, sb, r10, r50, r90, cd, _, ap = calibrate(ia[hidx])
    recurrent = photometry(b, ref_at, sb, test_offsets=True)
    usable = (ap[:, 6] == 1) & (recurrent[:, 6] == 1) & (cd < 900) & (ap[:, 2] / noise_a >= POS_SNR)
    actual = recurrent[:, 0] / ap[:, 0]
    deep = usable & (ap[:, 0] * r10 >= EXPECTED_SNR * recurrent[:, 1] * noise_b)
    control = dict(
        n_cal=len(ratio),
        gain=crop_stats(ratio),
        recurrent_n=int(usable.sum()),
        recurrence_ratio=crop_stats((actual / r50)[usable]),
        below_p10=float(np.mean(actual[usable] < r10[usable])),
        recurrent_deep=int(deep.sum()),
        false_absence=int(np.sum(deep & (recurrent[:, 3] / noise_b < ABSENCE_SNR))),
    )
    np.savez_compressed(
        OUT / f"transfer-{label}.npz",
        idx=phot_idx,
        flux=calflux,
        ratio=ratio,
        test=hidx,
        phot_a=ap,
        phot_b=recurrent,
        ratios=np.c_[r10, r50, r90],
        usable=usable,
        deep=deep,
    )
    ledger = {
        "direction": label,
        "all_sep": len(a.rows),
        "source_supported": len(source_ids),
        "usable_common": int(common.sum()),
        "comparison_detected_within_4arcsec": int(np.sum(common & (dcat <= 4))),
        "unmatched": len(obs),
        "control": control,
        "after_cuts": dict(zip(names, map(int, np.sum(cumul, axis=1)))),
        "cut_fail_independent": dict(zip(names, map(int, np.sum(~cuts, axis=1)))),
    }
    sky = from_spatial(a.xy[obs])
    np.savez_compressed(
        OUT / f"oneway-{label}.npz",
        ids=obs,
        columns=np.array(
            (
                "ra",
                "dec",
                "x",
                "y",
                "other_x",
                "other_y",
                "snr_detect",
                "snr_other_max",
                "expected_snr_other_p10",
                "threshold_ratio",
                "width",
                "elongation",
                "chi",
                "catalog_other_distance",
                "clump",
                "bright_distance",
                "gain_median",
                "fit_radius",
                "local_sigma_self",
                "local_sigma_other",
                "error_self",
                "error_other",
                "gain_p10",
                "gain_p90",
                "cal_radius",
                "nearest_self",
                "snr_other",
                "flux_self",
                "flux_other",
            )
        ),
        values=np.column_stack(
            (
                sky.ra.deg,
                sky.dec.deg,
                *a.raw[obs].T,
                *opos.T,
                snr1,
                snr2,
                conservative,
                limits,
                w,
                elongation,
                phot1[:, 4],
                dcat[unmatched],
                clump,
                bright_d,
                ratio50,
                fit_radius,
                sigma1,
                sigma2,
                phot1[:, 1] * noise_a,
                phot2[:, 1] * noise_b,
                ratio10,
                ratio90,
                cal_radius,
                own_dist,
                phot2[:, 2] / noise_b,
                phot1[:, 0],
                phot2[:, 0],
            )
        ),
        mask_names=np.array(names),
        cuts=cuts,
        accepted=accepted,
        cell=cel,
        phot_detect=phot1,
        phot_other=phot2,
    )
    return ledger


def run_pair(pair):
    with plates(pair) as (a, b):
        data = fit_pair(a, b)
        ia, ib, _, train, _, widths, qa = data
        print(pair, "registered", qa["holdout"], flush=True)
        sky = [
            noise_controls(p, ids[train], w[train]) for p, ids, w in zip((a, b), (ia, ib), widths)
        ]
        na, nb = [s["noise"] for s in sky]
        directions = [process_dir(a, b, data, False, na, nb), process_dir(b, a, data, True, nb, na)]
        result = dict(
            plates=list(pair),
            astrometry=qa,
            sky=dict(zip(map(str, pair), sky)),
            directions=directions,
        )
        jwrite(OUT / f"pair-{pair[0]}-{pair[1]}.json", result)
        print(pair, [x["after_cuts"] for x in directions], flush=True)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=2)
    args = parser.parse_args()
    OUT.mkdir(exist_ok=True, parents=True)
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        list(pool.map(run_pair, PAIRS))
