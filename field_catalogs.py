"""Download a fixed survey grid (no candidate uploads) with truncation checks."""

import argparse
import gzip
import io
import json
import time
import xml.etree.ElementTree as ET
from concurrent.futures import ThreadPoolExecutor

import astropy.units as u
import numpy as np
import requests
from astropy.table import Table

from fetch import CENTER, DATA, GAIA_TAP, PS_API, atomic, cone

FIELD = DATA / "field"
GKEYS = "source_id ra dec ref_epoch pmra pmdec pmra_error pmdec_error ruwe phot_g_mean_mag".split()
PKEYS = "objID raMean decMean epochMean nDetections rMeanPSFMag iMeanPSFMag".split()
LIMIT = 100000


def grid(survey):
    for j in range(8):
        for i in range(8):
            yield (survey, f"{survey}-{j}{i}", (i - 3.5) * 0.76, (j - 3.5) * 0.76, 0.76)


def params(task):
    survey, name, x, y, step = task
    c = CENTER.spherical_offsets_by(x * u.deg, y * u.deg)
    radius = round(0.72 * step, 6)
    if survey == "gaia":
        q = (
            f"SELECT {','.join(GKEYS)} FROM gaiadr3.gaia_source "
            "WHERE phot_g_mean_mag <= 20.5 AND "
            f"1=CONTAINS(POINT('ICRS',ra,dec),{cone(c, radius)})"
        )
        return GAIA_TAP, dict(
            REQUEST="doQuery", LANG="ADQL", FORMAT="votable", MAXREC=LIMIT, QUERY=q
        )
    return PS_API, dict(
        ra=round(float(c.ra.deg), 8),
        dec=round(float(c.dec.deg), 8),
        radius=radius,
        pagesize=LIMIT,
        columns="[" + ",".join(PKEYS) + "]",
        **{"nDetections.gte": 3, "rMeanPSFMag.gt": 0, "rMeanPSFMag.lte": 20.5},
    )


class Overflow(Exception):
    pass


def parse(survey, raw):
    if survey == "gaia":
        tree = ET.fromstring(raw)
        status = [i for i in tree.findall(".//{*}INFO") if i.get("name") == "QUERY_STATUS"]
        if any(i.get("value") == "OVERFLOW" for i in status):
            raise Overflow
        if not status or any(i.get("value") != "OK" for i in status):
            raise ValueError("bad TAP status: " + str([i.text for i in status])[:400])
        table = Table.read(io.BytesIO(raw), format="votable")
        for k in list(table.colnames):
            if k.lower() != k:
                table.rename_column(k, k.lower())
        data = {
            k: np.asarray(
                table[k]
                .astype("i8" if k == "source_id" else "f8")
                .filled(-1 if k == "source_id" else np.nan)
            )
            for k in GKEYS
        }
    else:
        hdr = raw.splitlines()[0].decode("utf-8-sig").strip().split(",")
        if set(hdr) != set(PKEYS) or not raw.endswith(b"\n"):
            raise ValueError("bad PS1: " + str(raw[:160]))
        table = Table.read(io.BytesIO(raw), format="ascii.fast_csv")
        data = {k: np.asarray(table[k], dtype="i8" if k == "objID" else "f8") for k in PKEYS}
        if not (
            (data["rMeanPSFMag"] > 0) & (data["rMeanPSFMag"] <= 20.5) & (data["nDetections"] >= 3)
        ).all():
            raise ValueError("PS1 constraints")
    n = len(next(iter(data.values())))
    if n >= LIMIT or (survey == "ps1" and n in (10000, 25000, 50000)):
        raise Overflow
    if n < 1 or len(np.unique(next(iter(data.values())))) != n:
        raise ValueError("no rows or duplicate IDs within cone")
    return data


def children(task):
    survey, name, x, y, s = task
    if s < 0.15:
        raise ValueError("unexpected overflow " + name)
    for k, (dx, dy) in enumerate([(-1, -1), (1, -1), (-1, 1), (1, 1)]):
        yield (survey, name + "-" + str(k), x + dx * s / 4, y + dy * s / 4, s / 2)


def files(task, download=False):
    survey, name, *_ = task
    url, qs = params(task)
    obj = dict(url=url, params=qs)
    desc = FIELD / (name + ".json")
    response = FIELD / (name + ".gz")
    if desc.exists():
        cached = json.loads(desc.read_text())
        if any(cached[k] != v for k, v in obj.items()):
            raise ValueError("stale request " + name)
        if cached.get("split"):
            return [p for sub in children(task) for p in files(sub, download)]
        if response.exists():
            return [response]
    if not download:
        raise FileNotFoundError(name)
    for attempt in range(5):
        try:
            r = requests.get(url, params=qs, timeout=(15, 120))
            r.raise_for_status()
            raw = r.content
            data = parse(survey, raw)
            n = len(next(iter(data.values())))
            obj["rows"] = n
            atomic(response, gzip.compress(raw, compresslevel=2, mtime=0))
            atomic(desc, json.dumps(obj, indent=2).encode())
            print(name, n, flush=True)
            return [response]
        except Overflow:
            obj["split"] = True
            atomic(desc, json.dumps(obj, indent=2).encode())
            return [p for sub in children(task) for p in files(sub, True)]
        except Exception as exc:
            print(name, type(exc).__name__, str(exc)[:300], flush=True)
            if attempt == 4:
                raise
            time.sleep(3 * 2**attempt)


def get(survey, limit):
    failed = []
    for t in list(grid(survey))[:limit]:
        try:
            files(t, True)
        except Exception:
            failed.append(t[1])
            if len(failed) > 3:
                break
    if failed:
        raise RuntimeError(failed)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--limit", type=int, default=64)
    parser.add_argument("--survey", choices=["gaia", "ps1", "both"], default="both")
    args = parser.parse_args()
    FIELD.mkdir(exist_ok=True, parents=True)
    with ThreadPoolExecutor(max_workers=2) as pool:
        futures = [
            pool.submit(get, survey, args.limit)
            for survey in (["gaia", "ps1"] if args.survey == "both" else [args.survey])
        ]
        for f in futures:
            f.result()
