"""Extract a full-plate SEP catalogue using disjoint tile cores with padded boundaries."""
from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
import json
import os

from astropy.io import fits
import numpy as np
from scipy.ndimage import maximum_filter
import sep

from analyze import EDGE, array_window, rectangles
from fetch import ROOT, SCANS, fits_path

OUT = ROOT/"results"/"science"
TILE = 1536
PAD = 48
FIELDS = ["x", "y", "a", "b", "theta", "flux", "peak", "npix", "flag"]
CONFIG = dict(tile=TILE, pad=PAD, edge=EDGE, threshold_sigma=4.5, minarea=5)


def make_mask(values, invalid, x0, y0, nx, ny, fixed):
    y, x = np.ogrid[y0:y0+values.shape[0], x0:x0+values.shape[1]]
    bad = invalid | (values <= 0) | (values >= 65520)
    bad |= (x < EDGE) | (x >= nx-EDGE) | (y < EDGE) | (y >= ny-EDGE)
    for a,b,c,d in fixed:
        bad |= (x >= a) & (x < c) & (y >= b) & (y < d)
    return maximum_filter(bad, size=5)


def extract(scan):
    catalog = OUT/f"sep-{scan.scan}.npz"
    fixed = rectangles(scan, 22816, 22817)
    config = dict(CONFIG, fixed_rectangles=fixed)
    if catalog.exists():
        with np.load(catalog) as cache:
            if json.loads(str(cache["config"])) == config:
                return scan.scan, len(cache["sources"]), "cached"
    rows, qa = [], []
    with fits.open(fits_path(scan), memmap=True, do_not_scale_image_data=True) as hdus:
        hdu = hdus[0]
        nx, ny = hdu.header["NAXIS1"], hdu.header["NAXIS2"]
        for y in range(EDGE, ny-EDGE, TILE):
            for x in range(EDGE, nx-EDGE, TILE):
                xr, yr = min(nx-EDGE, x+TILE), min(ny-EDGE, y+TILE)
                x0,y0 = x-PAD,y-PAD
                v, bad = array_window(hdu, x0,y0,xr+PAD,yr+PAD)
                mask = make_mask(v,bad,x0,y0,nx,ny,fixed)
                if np.all(mask):
                    qa.append((x,y,xr,yr,1,np.nan,0,0))
                    continue
                v *= -1  # confirmed on all four historical scans
                v[mask] = np.median(v[~mask])
                bkg = sep.Background(v, mask=mask, bw=64, bh=64)
                resid = v-bkg.back()
                rms = bkg.rms()
                objects = sep.extract(resid, CONFIG["threshold_sigma"], err=rms, mask=mask,
                                      minarea=CONFIG["minarea"], deblend_nthresh=32,
                                      deblend_cont=.005)
                objects["x"] += x0
                objects["y"] += y0
                objects = objects[(objects["x"] >= x) & (objects["x"] < xr)
                                  & (objects["y"] >= y) & (objects["y"] < yr)]
                iy = np.clip(np.rint(objects["y"]-y0).astype(int),0,v.shape[0]-1)
                ix = np.clip(np.rint(objects["x"]-x0).astype(int),0,v.shape[1]-1)
                numeric = np.column_stack([objects[k] for k in FIELDS]+[rms[iy,ix]])
                finite = np.all(np.isfinite(numeric), axis=1) & (numeric[:,-1]>0)
                rows.append(numeric[finite])
                core = mask[y-y0:yr-y0,x-x0:xr-x0]
                qa.append((x,y,xr,yr,float(core.mean()),float(bkg.globalrms),int(finite.sum()),int((~finite).sum())))
    sources = np.concatenate(rows)
    if not len(sources) or not np.all(np.isfinite(sources)):
        raise ValueError(f"Invalid source extraction: {scan.scan}")
    temp = catalog.with_suffix(".tmp")
    with temp.open("wb") as f:
        np.savez_compressed(f,sources=sources,fields=FIELDS+["rms"],
                            tile_qa=qa,config=json.dumps(config))
    os.replace(temp,catalog)
    print(scan.scan,len(sources),flush=True)
    return scan.scan,len(sources),"computed"


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--workers",type=int,default=4)
    args = parser.parse_args()
    OUT.mkdir(parents=True,exist_ok=True)
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        for item in pool.map(extract, SCANS):
            print(item,flush=True)
