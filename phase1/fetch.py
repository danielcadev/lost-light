"""Download the inputs for the four fixed Lost Light exposures."""
import argparse
import csv
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
import io
import json
from pathlib import Path
import subprocess
import time
import xml.etree.ElementTree as ET

import astropy.units as u
from astropy.coordinates import SkyCoord
from astropy.table import Table
import numpy as np
import requests

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data"
SNAP = ROOT.parent / "applause-dr4-feasibility"
ARCHIVE = "https://www.plate-archive.org"
AP_TAP = ARCHIVE + "/tap/sync"
GAIA_TAP = "https://gea.esac.esa.int/tap-server/tap/sync"
PS_API = "https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/mean.csv"
CENTER = SkyCoord(7.78, 62.41, unit="deg")
RADIUS = 0.26
PAIRS = ((9307, 9311), (9285, 9286))


@dataclass(frozen=True)
class Scan:
    plate: int
    scan: int
    solution: int
    process: int


SCANS = (Scan(9307, 12163, 40301, 34892), Scan(9311, 12169, 40305, 34898),
         Scan(9285, 12176, 40311, 34905), Scan(9286, 12178, 40321, 34907))


def tiles():
    return {f"r{j}c{i}": CENTER.spherical_offsets_by(x*u.deg, y*u.deg)
            for j, y in enumerate((-1.8, 0, 1.8), 1)
            for i, x in enumerate((-1.8, 0, 1.8), 1)}


def votable(payload):
    root = ET.fromstring(payload)
    status = [x for x in root.findall(".//{*}INFO") if x.get("name") == "QUERY_STATUS"]
    if not status or any(x.get("value") != "OK" for x in status):
        raise ValueError(" | ".join(f"{x.get('value')} {x.text}" for x in status)
                         or "QUERY_STATUS missing")
    table = root.find(".//{*}TABLE")
    if table is None:
        raise ValueError("TAP response has no result table")
    if table.find(".//{*}TABLEDATA") is None:
        decoded = Table.read(io.BytesIO(payload), format="votable")
        return [{key.lower(): "" if np.ma.is_masked(row[key]) else str(row[key])
                 for key in decoded.colnames} for row in decoded]
    names = [x.get("name").lower() for x in table.findall("{*}FIELD")]
    return [dict(zip(names, (cell.text or "" for cell in row), strict=True))
            for row in table.findall(".//{*}TR")]


def scan_snapshot(scan):
    return next(row for row in votable((SNAP/"scan-metadata.xml").read_bytes())
                if int(row["scan_id"]) == scan.scan and int(row["plate_id"]) == scan.plate)


def fits_path(scan):
    return DATA / Path(scan_snapshot(scan)["filename_scan"]).name


def atomic(path, payload):
    temp = path.with_suffix(path.suffix + ".tmp")
    temp.write_bytes(payload)
    temp.replace(path)


def fetch(path, url, params, parse):
    if path.exists():
        parse(path.read_bytes())
        return
    for attempt in range(4):
        try:
            with requests.get(url, params=params, timeout=(20, 150)) as result:
                result.raise_for_status()
                payload = result.content
            parse(payload)
            atomic(path.with_suffix(path.suffix + ".request.json"),
                   json.dumps({"endpoint": url, "params": params}, indent=2).encode())
            atomic(path, payload)
            print(path.name, len(payload), flush=True)
            return
        except (requests.RequestException, ValueError, ET.ParseError) as exc:
            print(path.name, f"attempt {attempt+1}: {exc}", flush=True)
            if attempt == 3:
                raise
            time.sleep(2 * (attempt + 1))


def tap(path, query, url=AP_TAP):
    fetch(path, url, dict(REQUEST="doQuery", LANG="ADQL", FORMAT="votable",
                          MAXREC=100000, QUERY=" ".join(query.split())), votable)


def csv_rows(payload, names, limit):
    reader = csv.DictReader(io.StringIO(payload.decode("utf-8-sig")))
    if not set(names).issubset(reader.fieldnames or []):
        raise ValueError("Unexpected CSV columns")
    rows = list(reader)
    if len(rows) >= limit:
        raise ValueError(f"CSV reached its row limit: {limit}")
    return rows


def cone(center, radius):
    return f"CIRCLE('ICRS',{center.ra.deg:.8f},{center.dec.deg:.8f},{radius})"


def metadata():
    ids = ",".join(str(s.scan) for s in SCANS)
    tap(DATA/"solutions.xml", f"SELECT * FROM applause_dr4.solution WHERE scan_id IN ({ids})")
    tap(DATA/"scans.xml", f"SELECT scan_id,plate_id,filename_scan,naxis1,naxis2,file_size,"
        f"fits_checksum,fits_datasum FROM applause_dr4.scan WHERE scan_id IN ({ids})")
    processes = ",".join(str(s.process) for s in SCANS)
    tap(DATA/"scanner-pattern.xml", "SELECT solutionset_id,process_id,scan_id,plate_id,"
        f"axis,coord,shift,extrapolated FROM applause_dr4.scanner_pattern "
        f"WHERE process_id IN ({processes})")
    tap(DATA/"processes.xml", "SELECT process_id,scan_id,plate_id,pattern_ratio "
        f"FROM applause_dr4.process WHERE process_id IN ({processes})")


def sources(scan):
    ra_dec = "POINT('ICRS',c.ra_icrs,c.dec_icrs)"
    regions = " OR ".join(f"1=CONTAINS({ra_dec},{cone(center, RADIUS)})"
                          for center in tiles().values())
    tap(DATA/f"applause-{scan.scan}.xml", f"""
        SELECT c.source_id,c.scan_id,c.plate_id,c.process_id,c.solution_num,
               c.ra_icrs,c.dec_icrs,c.natmag,c.gaiaedr3_id,c.gaiaedr3_dist,
               s.x_source,s.y_source,s.flag_clean,s.sextractor_flags,s.elongation,
               s.flux_auto,s.fluxerr_auto,s.model_prediction
        FROM applause_dr4.source_calib c JOIN applause_dr4.source s ON c.source_id=s.source_id
        WHERE c.scan_id={scan.scan} AND c.process_id={scan.process} AND c.solution_num=1
        AND ({regions})""")


def references(tile):
    name, center = tile
    # Margin for proper motion relative to the image cutout, including high-PM diagnostics.
    tap(DATA/f"gaia-{name}.xml", f"""
        SELECT source_id,ra,dec,ref_epoch,pmra,pmdec,pmra_error,pmdec_error,ruwe,
               parallax,phot_g_mean_mag
        FROM gaiadr3.gaia_source WHERE phot_g_mean_mag BETWEEN 9 AND 20
        AND pmra IS NOT NULL AND pmdec IS NOT NULL
        AND 1=CONTAINS(POINT('ICRS',ra,dec),{cone(center, 0.30)})""", GAIA_TAP)
    names = ("objID", "raMean", "decMean", "epochMean", "nDetections",
             "rMeanPSFMag", "iMeanPSFMag")
    fetch(DATA/f"ps1-{name}.csv", PS_API,
          {"ra": center.ra.deg, "dec": center.dec.deg, "radius": RADIUS,
           "pagesize": 50000, "nDetections.gte": 3, "columns": "["+",".join(names)+"]"},
          lambda data: csv_rows(data, names, 50000))


def image(scan):
    row = scan_snapshot(scan)
    path = fits_path(scan)
    size = int(row["file_size"])
    if path.exists():
        if path.stat().st_size != size:
            raise ValueError(f"Existing {path} does not have the published byte length")
        return
    url = ARCHIVE + "/files/" + row["filename_scan"]
    partial = path.with_suffix(".fits.part")
    if not partial.exists() or partial.stat().st_size < size:
        subprocess.run(["curl", "--fail", "--location", "--retry", "3", "--silent",
                        "--show-error", "--connect-timeout", "25", "--max-time", "1800",
                        "--continue-at", "-", "--dump-header", str(path.with_suffix(".http")),
                        "--output", str(partial), url], check=True)
    if partial.stat().st_size != size:
        raise ValueError(f"Incomplete FITS {partial}: {partial.stat().st_size}/{size}")
    partial.replace(path)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=("metadata", "images", "applause", "references"))
    stage = parser.parse_args().stage
    DATA.mkdir(exist_ok=True)
    if stage == "metadata":
        metadata()
    elif stage == "applause":
        for scan in SCANS:
            sources(scan)
    else:
        func, items = (image, SCANS) if stage == "images" else (references, tiles().items())
        with ThreadPoolExecutor(max_workers=2) as pool:
            list(pool.map(func, items))


if __name__ == "__main__":
    main()
