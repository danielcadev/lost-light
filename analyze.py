"""Measure WCS overlap and compare image and catalogue positions in nine sky fields."""
import argparse
import csv
from dataclasses import dataclass
import hashlib
import json

from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.time import Time
import astropy.units as u
from astropy.wcs import WCS
import numpy as np
from PIL import Image, ImageDraw
from scipy.ndimage import map_coordinates
import sep
from shapely.geometry import Polygon
from shapely.ops import unary_union

from fetch import DATA, PAIRS, ROOT, SCANS, SNAP, CENTER, csv_rows, fits_path, tiles, votable

OUT = ROOT / "results"
HALF = 512
EDGE = 256
MATCH_ARCSEC = 3
EMPTY = SkyCoord([], [], unit="deg")


@dataclass
class Field:
    sky: SkyCoord
    ids: list
    x: np.ndarray
    y: np.ndarray


def read_rows(path):
    return votable(path.read_bytes())


def numeric(rows, key):
    return np.array([float(r[key]) if r[key] else np.nan for r in rows])


def sky_rows(rows, ra, dec):
    return SkyCoord(numeric(rows, ra), numeric(rows, dec), unit="deg")


def pixel_to_sky(wcs, x, y):
    return wcs.pixel_to_world(x, y).icrs


def sha256(path):
    with path.open("rb") as file:
        return hashlib.file_digest(file, "sha256").hexdigest()


def polygon(wcs, bounds, samples=513):
    x0, y0, x1, y1 = bounds
    x = np.linspace(x0, x1, samples)
    y = np.linspace(y0, y1, samples)
    sky = pixel_to_sky(wcs, np.r_[x, x1+0*y, x[::-1], x0+0*y],
                       np.r_[y0+0*x, y, y1+0*x, y[::-1]])
    # Lambert azimuthal equal-area projection centered near the four plates.
    east, north = CENTER.spherical_offsets_to(sky)
    lon, lat = east.rad, north.rad
    factor = np.sqrt(2 / (1 + np.cos(lat)*np.cos(lon)))
    result = Polygon(np.rad2deg(np.c_[factor*np.cos(lat)*np.sin(lon), factor*np.sin(lat)]))
    if not result.is_valid or result.is_empty:
        raise ValueError("Invalid WCS boundary polygon")
    return result


def overlap(first, second):
    shared = first.intersection(second).area
    return {"first_deg2": first.area, "second_deg2": second.area, "shared_deg2": shared,
            "first_fraction": shared/first.area, "second_fraction": shared/second.area,
            "jaccard": shared/first.union(second).area}


def mask_config():
    path = ROOT/"masks.json"
    return json.loads(path.read_text()) if path.exists() else {}


def rectangles(scan, nx, ny):
    result = mask_config().get(str(scan.scan), [])
    for rect in result:
        x0, y0, x1, y1 = rect
        if not all(isinstance(x, int) for x in rect) or not (
            0 <= x0 < x1 <= nx and 0 <= y0 < y1 <= ny
        ):
            raise ValueError(f"Mask outside scan {scan.scan}: {rect}")
    return result


def get_solutions():
    return {int(row["solution_id"]): row for row in read_rows(DATA/"solutions.xml")}


def scan_geometry(scan, solution, archive_scan):
    if (int(solution["plate_id"]), int(solution["scan_id"]), int(solution["process_id"])) != (
        scan.plate, scan.scan, scan.process
    ):
        raise ValueError(f"Inconsistent solution tuple {scan}")
    header = fits.Header.fromstring(solution["header_wcs"].replace(r"\n", "\n"), sep="\n")
    wcs = WCS(header).celestial
    nx, ny = [int(archive_scan[k]) for k in ("naxis1", "naxis2")]
    if (header["NAXIS1"], header["NAXIS2"]) != (nx, ny):
        raise ValueError(f"Invalid WCS image dimensions for {scan.scan}")
    full = polygon(wcs, (-.5, -.5, nx-.5, ny-.5))
    interior = polygon(wcs, (EDGE-.5, EDGE-.5, nx-EDGE-.5, ny-EDGE-.5))
    masks = rectangles(scan, nx, ny)
    masked = interior.difference(unary_union([
        polygon(wcs, (x0-.5, y0-.5, x1-.5, y1-.5)) for x0, y0, x1, y1 in masks
    ]))
    sample = np.linspace(EDGE, min(nx, ny)-EDGE-1, 9)
    xx, yy = np.meshgrid(sample, sample)
    x, y = wcs.world_to_pixel(pixel_to_sky(wcs, xx, yy))
    roundtrip = np.max(np.hypot(x-xx, y-yy))
    if not np.isfinite(roundtrip) or roundtrip > .01:
        raise ValueError(f"Unstable WCS round trip for {scan.scan}: {roundtrip}")
    return wcs, full, masked, masks, float(roundtrip)


@dataclass
class ScannerPattern:
    axis: int | None
    ratio: float
    raw: np.ndarray
    corrected: np.ndarray

    def transform(self, x, y, *, inverse=False):
        if self.axis is None:
            return x, y
        src, dst = (self.corrected, self.raw) if inverse else (self.raw, self.corrected)
        coordinate = x if self.axis == 1 else y
        data = np.interp(coordinate, src, dst, left=np.nan, right=np.nan)
        return (data, y) if self.axis == 1 else (x, data)


def scanner_pattern(scan, solution, process, rows):
    if (int(process["scan_id"]), int(process["plate_id"])) != (scan.scan, scan.plate):
        raise ValueError(f"Inconsistent scanner process for {scan.scan}")
    ratio = float(process["pattern_ratio"])
    axis = 2 if ratio > 1.5 else 1 if ratio < 2/3 else None
    if axis is None:
        return ScannerPattern(None, ratio, np.array([]), np.array([]))
    keep = [r for r in rows if int(r["process_id"]) == scan.process and int(r["axis"]) == axis
            and int(r["solutionset_id"]) == int(solution["solutionset_id"])
            and not int(r["extrapolated"])]
    if len(keep) < 2 or any((int(r["scan_id"]), int(r["plate_id"])) != (scan.scan, scan.plate)
                            for r in keep):
        raise ValueError(f"Invalid scanner pattern for {scan.scan}")
    keep.sort(key=lambda r: float(r["coord"]))
    coordinate = numeric(keep, "coord")
    shift = numeric(keep, "shift")
    raw = coordinate-1  # APPLAUSE grids sample SExtractor's one-based axis.
    corrected = raw-shift
    if not np.all(np.diff(raw) > 0) or not np.all(np.diff(corrected) > 0):
        raise ValueError(f"Non-invertible scanner pattern for {scan.scan}")
    return ScannerPattern(axis, ratio, raw, corrected)


def image_check(scan, hdu, archive_scan, official):
    path = fits_path(scan)
    hdr = hdu.header
    if path.stat().st_size != int(archive_scan["file_size"]):
        raise ValueError(f"Bad byte count for {path}")
    dims = (hdr["NAXIS1"], hdr["NAXIS2"])
    if dims != (int(archive_scan["naxis1"]), int(archive_scan["naxis2"])):
        raise ValueError(f"Bad image dimensions for {path}")
    if any(str(hdr[key]).strip() != archive_scan[ref].strip()
           for key, ref in (("CHECKSUM", "fits_checksum"), ("DATASUM", "fits_datasum"))):
        raise ValueError(f"Header checksums differ from APPLAUSE for {path}")
    if hdu.verify_checksum() != 1 or hdu.verify_datasum() != 1:
        raise ValueError(f"Invalid FITS checksum for {path}")
    native = WCS(hdr)
    separation = None
    if native.has_celestial:
        xs, ys = np.meshgrid(np.linspace(0, dims[0]-1, 5), np.linspace(0, dims[1]-1, 5))
        separation = float(pixel_to_sky(native.celestial, xs, ys).separation(
            pixel_to_sky(official, xs, ys)).arcsec.max())
    return {"file": path.name, "bytes": path.stat().st_size, "sha256": sha256(path),
            "checksum": hdr["CHECKSUM"], "datasum": str(hdr["DATASUM"]).strip(),
            "native_wcs_max_separation_arcsec": separation, "dimensions_xy": dims,
            "fits_mid_jd": hdr.get("JD-AVG"), "fits_date_avg": hdr.get("DATE-AVG")}


def array_window(hdu, x0, y0, x1, y1):
    raw = hdu.data[y0:y1, x0:x1]
    values = raw.astype(np.float32)
    values *= hdu.header.get("BSCALE", 1)
    values += hdu.header.get("BZERO", 0)
    invalid = ~np.isfinite(values)
    if "BLANK" in hdu.header:
        invalid |= raw == hdu.header["BLANK"]
    return values, invalid


def crop(scan, hdu, wcs, center, user_masks):
    cx, cy = (int(round(float(v))) for v in wcs.world_to_pixel(center))
    x0, y0 = cx-HALF, cy-HALF
    nx, ny = hdu.header["NAXIS1"], hdu.header["NAXIS2"]
    if x0 < 0 or y0 < 0 or x0+2*HALF > nx or y0+2*HALF > ny:
        raise ValueError(f"Crop outside scan {scan.scan} at {center}")
    values, invalid = array_window(hdu, x0, y0, x0+2*HALF, y0+2*HALF)
    yy, xx = np.ogrid[y0:y0+2*HALF, x0:x0+2*HALF]
    masked = invalid | (values <= 0) | (values >= 65520)
    masked |= (xx < EDGE) | (xx >= nx-EDGE) | (yy < EDGE) | (yy >= ny-EDGE)
    for a, b, c, d in user_masks:
        masked |= (xx >= a) & (xx < c) & (yy >= b) & (yy < d)
    return values, masked, x0, y0


def detect(values, mask, x0, y0, wcs, polarity):
    data = polarity*values
    data[mask] = np.median(data[~mask])
    background = sep.Background(data, mask=mask, bw=64, bh=64)
    objects = sep.extract(data-background.back(), 5.0, err=background.rms(), mask=mask,
                          minarea=5)
    x, y = objects["x"], objects["y"]
    clean = (objects["flag"] == 0) & (objects["b"] > .55) & (objects["a"] < 12)
    clean &= objects["a"] < 2.5*objects["b"]
    clean &= (x >= 16) & (y >= 16) & (x < values.shape[1]-16) & (y < values.shape[0]-16)
    x, y = x[clean]+x0, y[clean]+y0
    return Field(pixel_to_sky(wcs, x, y), [str(i) for i in range(len(x))], x, y), len(objects)


def inside(x, y, mask, x0, y0):
    valid = np.isfinite(x) & np.isfinite(y)
    safe_x = np.where(valid, x-x0, -1)
    safe_y = np.where(valid, y-y0, -1)
    valid &= (safe_x >= 16) & (safe_x < mask.shape[1]-16)
    valid &= (safe_y >= 16) & (safe_y < mask.shape[0]-16)
    idx = np.flatnonzero(valid)
    valid[idx] &= ~mask[np.rint(safe_y[idx]).astype(int), np.rint(safe_x[idx]).astype(int)]
    return valid


def cross(a, b, radius=MATCH_ARCSEC):
    if not len(a) or not len(b):
        return np.array([], dtype=int), np.array([], dtype=int)
    ab, distance, _ = a.match_to_catalog_sky(b)
    ba, _, _ = b.match_to_catalog_sky(a)
    left = np.arange(len(a))
    good = (ba[ab] == left) & (distance.arcsec <= radius)
    if len(b) > 1:
        _, second, _ = a.match_to_catalog_sky(b, nthneighbor=2)
        good &= second.arcsec > radius
    if len(a) > 1:
        _, second, _ = b.match_to_catalog_sky(a, nthneighbor=2)
        good &= second.arcsec[ab] > radius
    return left[good], ab[good]


def gaia_reference(rows, epoch):
    original = sky_rows(rows, "ra", "dec")
    ra, dec = numeric(rows, "pmra"), numeric(rows, "pmdec")
    dt = epoch-numeric(rows, "ref_epoch")
    sky = original.spherical_offsets_by(dt*ra*u.mas, dt*dec*u.mas)
    quality = (numeric(rows, "ruwe") < 1.4) & (np.hypot(
        numeric(rows, "pmra_error"), numeric(rows, "pmdec_error")) < 3)
    return original, sky, quality


def reference_fields(gaia, ps, epoch):
    original, gaia_sky, quality = gaia_reference(gaia, epoch)
    gaia_ids = np.array([r["source_id"] for r in gaia])
    ps = [r for r in ps if all(r[k] for k in ("raMean", "decMean", "epochMean", "rMeanPSFMag"))
          and 9 < float(r["rMeanPSFMag"]) < 20 and 54000 < float(r["epochMean"]) < 59000]
    ps_sky = sky_rows(ps, "raMean", "decMean") if ps else EMPTY
    pi, gi = cross(ps_sky, original, radius=2.0)
    ra, dec = numeric(gaia, "pmra")[gi], numeric(gaia, "pmdec")[gi]
    ps_year = Time(numeric(ps, "epochMean")[pi], format="mjd", scale="utc").jyear
    predicted = original[gi].spherical_offsets_by(
        (ps_year-numeric(gaia, "ref_epoch")[gi])*ra*u.mas,
        (ps_year-numeric(gaia, "ref_epoch")[gi])*dec*u.mas)
    good = (quality[gi] & (np.hypot(ra, dec) <= 100) &
            (predicted.separation(ps_sky[pi]).arcsec <= .6))
    pi, gi, ps_year = pi[good], gi[good], ps_year[good]
    ps1956 = ps_sky[pi].spherical_offsets_by(
        (epoch-ps_year)*numeric(gaia, "pmra")[gi]*u.mas,
        (epoch-ps_year)*numeric(gaia, "pmdec")[gi]*u.mas)
    ps_ids = np.array([r["objID"] for r in ps], dtype=str)[pi]
    low = np.hypot(numeric(gaia, "pmra")[gi], numeric(gaia, "pmdec")[gi]) < 5
    return {"gaia_dr3": (gaia_sky[quality], gaia_ids[quality]),
            "gaia_j2016_control": (original[quality], gaia_ids[quality]),
            "ps1_motion_corrected": (ps1956, ps_ids),
            "ps1_low_motion_raw": (ps_sky[pi][low], ps_ids[low])}


def catalog_fields(rows, wcs, mask, x0, y0, pattern):
    x, y = numeric(rows, "x_source")-1, numeric(rows, "y_source")-1
    use = inside(*pattern.transform(x, y, inverse=True), mask, x0, y0)
    use &= (numeric(rows, "flag_clean") == 1) & (numeric(rows, "sextractor_flags") == 0)
    use &= numeric(rows, "elongation") < 2.5
    selected = [r for r, good in zip(rows, use, strict=True) if good]
    ids = [r["source_id"] for r in selected]
    x, y = x[use], y[use]
    return {"applause_calib": Field(sky_rows(selected, "ra_icrs", "dec_icrs"), ids, x, y),
            "applause_pixels_wcs": Field(pixel_to_sky(wcs, x, y), ids, x, y)}


def summary(east, north):
    east, north = np.asarray(east), np.asarray(north)
    radial = np.hypot(east, north)
    if not len(radial):
        return {"n": 0}
    return {"n": len(radial), "east_median": float(np.median(east)),
            "north_median": float(np.median(north)),
            "east_nmad": float(1.4826*np.median(np.abs(east-np.median(east)))),
            "north_nmad": float(1.4826*np.median(np.abs(north-np.median(north)))),
            "radial_p50": float(np.median(radial)), "radial_p90": float(np.percentile(radial, 90)),
            "n_le_1p5": int(np.count_nonzero(radial <= 1.5))}


def residual_rows(observed, ref_sky, ref_ids, i, j, **fields):
    east, north = ref_sky[j].spherical_offsets_to(observed.sky[i])
    return [dict(fields, observed_id=observed.ids[k], reference_id=str(ref_ids[m]),
                 x=float(observed.x[k]), y=float(observed.y[k]),
                 east_arcsec=float(e), north_arcsec=float(n), separation_arcsec=float(np.hypot(e,n)))
            for k, m, e, n in zip(i, j, east.arcsec, north.arcsec, strict=True)]


def write_rows(path, rows):
    if not rows:
        return
    with path.open("w", newline="") as file:
        writer = csv.DictWriter(file, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def write_cutout(scan, tile, values, mask, wcs, x0, y0):
    header = wcs.to_header(relax=True)
    header["CRPIX1"] -= x0
    header["CRPIX2"] -= y0
    header["XSTART"] = (x0, "0-based x offset in full scan")
    header["YSTART"] = (y0, "0-based y offset in full scan")
    header["SCANID"] = scan.scan
    header.add_history("Nominal TPV; consult scanner-pattern.xml for raw pixel corrections.")
    fits.HDUList([fits.PrimaryHDU(values, header),
                  fits.ImageHDU(mask.astype(np.uint8), name="MASK")]).writeto(
        OUT/"cutouts"/f"{scan.scan}-{tile}.fits", overwrite=True, checksum=True)


def preview(values, mask, wcs, x0, y0, center, polarity, pattern):
    y, x = np.mgrid[-112:112, -112:112]
    sky = center.spherical_offsets_by(-x*3.7*u.arcsec, -y*3.7*u.arcsec)
    xx, yy = pattern.transform(*wcs.world_to_pixel(sky), inverse=True)
    coords = [yy-y0, xx-x0]
    sampled = map_coordinates(polarity*values, coords, order=1, cval=np.nan)
    masked = map_coordinates(mask.astype(np.uint8), coords, order=0, cval=1) > 0
    valid = ~masked & np.isfinite(sampled)
    low, high = np.percentile(sampled[valid], [5, 99.5])
    scaled = np.zeros(sampled.shape, dtype=np.uint8)
    scaled[valid] = (255*np.clip((sampled[valid]-low)/max(high-low, 1e-6), 0, 1)**.55
                     ).astype(np.uint8)
    image = Image.fromarray(scaled).convert("RGB")
    image.paste((120, 20, 30), mask=Image.fromarray(~valid))
    return image


def analyze_scan(scan, solution, archive_scan, exp, geometry, refs, pattern):
    wcs, _, _, masks, roundtrip = geometry
    path = fits_path(scan)
    nominal_jd = float(exp["jd_start"])+float(exp["exptime"])/172800
    sources = read_rows(DATA/f"applause-{scan.scan}.xml")
    if not sources or any(int(row["scan_id"]) != scan.scan or int(row["plate_id"]) != scan.plate
                          or int(row["process_id"]) != scan.process
                          or row["solution_num"] != solution["solution_num"] for row in sources):
        raise ValueError(f"Invalid catalog provenance for {scan.scan}")
    rows, fields, previews, diagnostics = [], {}, {}, {}
    with fits.open(path, memmap=True, do_not_scale_image_data=True) as hdus:
        hdu = hdus[0]
        result = image_check(scan, hdu, archive_scan, wcs)
        epoch = Time(hdu.header["DATE-AVG"], format="isot", scale="utc")
        if abs(epoch.jd-hdu.header["JD-AVG"])*86400 > 1.5:
            raise ValueError(f"Inconsistent DATE-AVG and JD-AVG in {scan.scan}")
        polarity = None
        for tile, center in sorted(tiles().items(), key=lambda item: item[0] != "r2c2"):
            values, mask, x0, y0 = crop(scan, hdu, wcs, center, masks)
            references = reference_fields(*refs[tile], epoch.jyear)
            app = catalog_fields(sources, wcs, mask, x0, y0, pattern)
            if polarity is None:
                trials = {}
                for sign in (1, -1):
                    candidate, _ = detect(values, mask, x0, y0, wcs, sign)
                    corrected = pixel_to_sky(wcs, *pattern.transform(candidate.x, candidate.y))
                    trials[sign] = len(cross(corrected, app["applause_calib"].sky, 2)[0])
                if max(trials.values()) < 10 or trials[1] == trials[-1]:
                    raise ValueError(f"Inconclusive image polarity for {scan.scan}: {trials}")
                polarity = max(trials, key=trials.get)
                result["polarity_check_applause_matches"] = trials
            f, total = detect(values, mask, x0, y0, wcs, polarity)
            xc, yc = pattern.transform(f.x, f.y)
            if not np.all(np.isfinite(xc) & np.isfinite(yc)):
                raise ValueError(f"Scanner correction would extrapolate in {scan.scan}/{tile}")
            corrected = Field(pixel_to_sky(wcs, xc, yc), f.ids, f.x, f.y)
            fields[tile] = {"image_sep": f, "image_sep_scanner_corrected": corrected}
            write_cutout(scan, tile, values, mask, wcs, x0, y0)
            previews[tile] = preview(values, mask, wcs, x0, y0, center, polarity, pattern)
            tile_diag = {"origin_xy0": [x0, y0], "mask_fraction": float(mask.mean()),
                         "sep_raw": total, "sep_selected": len(f.sky), "references": {}}
            ap_file = app["applause_calib"]
            ap_wcs = app["applause_pixels_wcs"]
            ai = np.arange(len(ap_wcs.sky))
            rows.extend(residual_rows(ap_wcs, ap_file.sky, ap_file.ids, ai, ai, scan=scan.scan,
                                      tile=tile, method="applause_pixels_wcs",
                                      reference="applause_same_id"))
            same_id = {sid: k for k, sid in enumerate(references["gaia_j2016_control"][1])}
            for name, (sky, ids) in references.items():
                x, y = pattern.transform(*wcs.world_to_pixel(sky), inverse=True)
                valid = inside(x, y, mask, x0, y0)
                tile_diag["references"][name] = int(valid.sum())
                for kind, obs in {**fields[tile], **app}.items():
                    i, j = cross(obs.sky, sky[valid])
                    rows.extend(residual_rows(obs, sky[valid], ids[valid], i, j,
                                scan=scan.scan, tile=tile, method=kind, reference=name))
                    if name == "gaia_dr3" and kind in fields[tile]:
                        static_sky, static_ids = references["gaia_j2016_control"]
                        static_j = [same_id[sid] for sid in ids[valid][j]]
                        rows.extend(residual_rows(obs, static_sky, static_ids, i, static_j,
                                    scan=scan.scan, tile=tile, method=kind,
                                    reference="gaia_j2016_same_ids"))
            ref = app["applause_calib"]
            for kind, obs in fields[tile].items():
                i, j = cross(obs.sky, ref.sky)
                rows.extend(residual_rows(obs, ref.sky, ref.ids, i, j, scan=scan.scan, tile=tile,
                                          method=kind, reference="applause_calib"))
            diagnostics[tile] = tile_diag
    result.update(plate=scan.plate, solution=scan.solution, process=scan.process,
                  jd_mid_utc=epoch.jd, mid_utc=epoch.isot, jyear_utc=epoch.jyear,
                  midpoint_minus_nominal_seconds=(epoch.jd-nominal_jd)*86400,
                  applause_rows=len(sources), wcs_roundtrip_max_px=roundtrip,
                  polarity=polarity, scanner_pattern_ratio=pattern.ratio,
                  scanner_pattern_axis=pattern.axis, tiles=diagnostics)
    return result, fields, previews, rows


def grouped(rows, columns):
    groups = {}
    for row in rows:
        key = tuple(row[k] for k in columns)
        part = groups.setdefault(key, ([], []))
        part[0].append(row["east_arcsec"])
        part[1].append(row["north_arcsec"])
    return [dict(zip(columns, key), **summary(*values)) for key, values in sorted(groups.items())]


def pair_preview(a, b, previews):
    sheet = Image.new("RGB", (3*448, 3*248), "#191c23")
    draw = ImageDraw.Draw(sheet)
    for i, tile in enumerate(tiles()):
        x, y = (i%3)*448, (i//3)*248
        for dx, plate in ((0, a), (224, b)):
            sheet.paste(previews[plate][tile], (x+dx, y+24))
            draw.text((x+dx+5, y+5), f"{plate} / {tile}", fill="white")
    sheet.save(OUT/f"{a}-{b}-recortes.jpg", quality=92)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--geometry-only", action="store_true")
    args = parser.parse_args()
    OUT.mkdir(exist_ok=True)
    solutions = get_solutions()
    archived = {int(r["scan_id"]): r for r in read_rows(DATA/"scans.xml")}
    geometries = {s.plate: scan_geometry(s, solutions[s.solution], archived[s.scan]) for s in SCANS}
    overlaps = {}
    for a, b in PAIRS:
        first, second = geometries[a], geometries[b]
        overlaps[f"{a}-{b}"] = {
            "full_wcs": overlap(first[1], second[1]),
            "edge_trim_and_fixed_masks": overlap(first[2], second[2]),
            "roundtrip_max_pixels": [first[4], second[4]],
        }
    (OUT/"overlap.json").write_text(json.dumps(overlaps, indent=2)+"\n")
    if args.geometry_only:
        return
    (OUT/"cutouts").mkdir(exist_ok=True)
    exposures = {int(r["plate_id"]): r for r in read_rows(SNAP/"exposures.xml")}
    refs = {tile: (read_rows(DATA/f"gaia-{tile}.xml"), csv_rows(
              (DATA/f"ps1-{tile}.csv").read_bytes(), ("objID", "raMean", "decMean"), 50000))
            for tile in tiles()}
    for tile, (gaia, ps) in refs.items():
        if not gaia or not ps:
            raise ValueError(f"Empty reference catalog in {tile}")
    processes = {int(row["process_id"]): row for row in read_rows(DATA/"processes.xml")}
    patterns = read_rows(DATA/"scanner-pattern.xml")
    report, fields, previews, rows = {}, {}, {}, []
    for scan in SCANS:
        print(f"Analyzing scan {scan.scan}", flush=True)
        diag, fields[scan.plate], previews[scan.plate], matches = analyze_scan(
            scan, solutions[scan.solution], archived[scan.scan], exposures[scan.plate],
            geometries[scan.plate], refs, scanner_pattern(
                scan, solutions[scan.solution], processes[scan.process], patterns))
        report[scan.scan] = diag
        rows.extend(matches)
    paired = []
    sampled_geometry = {}
    for a, b in PAIRS:
        left, right = (next(s for s in SCANS if s.plate == plate) for plate in (a, b))
        shared = {}
        for tile in tiles():
            tile_polygons = []
            for scan in (left, right):
                x0, y0 = report[scan.scan]["tiles"][tile]["origin_xy0"]
                wcs, _, usable_shape, _, _ = geometries[scan.plate]
                tile_edge = polygon(wcs, (x0-.5, y0-.5,
                                         x0+2*HALF-.5, y0+2*HALF-.5), samples=65)
                tile_polygons.append(tile_edge.intersection(usable_shape))
            shared[tile] = tile_polygons[0].intersection(tile_polygons[1]).area
        sampled_geometry[f"{a}-{b}"] = {"per_tile_deg2": shared, "total_deg2": sum(shared.values())}
        pair_preview(a, b, previews)
        for tile in tiles():
            for method, first in fields[a][tile].items():
                second = fields[b][tile][method]
                i, j = cross(first.sky, second.sky)
                paired.extend(residual_rows(first, second.sky, second.ids, i, j,
                                            pair=f"{a}-{b}", tile=tile, method=method))
    write_rows(OUT/"matches.csv", rows)
    write_rows(OUT/"match-summary.csv", grouped(rows, ("scan", "method", "reference")))
    write_rows(OUT/"tile-summary.csv", grouped(rows, ("scan", "tile", "method", "reference")))
    write_rows(OUT/"pair-matches.csv", paired)
    write_rows(OUT/"pair-summary.csv", grouped(paired, ("pair", "method")))
    write_rows(OUT/"pair-tile-summary.csv", grouped(paired, ("pair", "tile", "method")))
    (OUT/"verification.json").write_text(json.dumps(report, indent=2)+"\n")
    (OUT/"sampled-area.json").write_text(json.dumps(sampled_geometry, indent=2)+"\n")
    files = [DATA/name for name in ("solutions.xml", "scans.xml", "processes.xml", "scanner-pattern.xml")]
    files.extend(DATA/f"applause-{s.scan}.xml" for s in SCANS)
    for tile in tiles():
        files.extend((DATA/f"gaia-{tile}.xml", DATA/f"ps1-{tile}.csv"))
    files.extend(sorted(SNAP.glob("*.xml")))
    if (ROOT/"masks.json").exists():
        files.append(ROOT/"masks.json")
    manifest = {str(p.relative_to(ROOT.parent)): sha256(p) for p in files}
    (OUT/"input-sha256.json").write_text(json.dumps(manifest, indent=2)+"\n")


if __name__ == "__main__":
    main()
