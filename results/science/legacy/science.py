"""Full-field differential plate search with holdout registration and pixel controls."""
from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass
from pathlib import Path

import astropy.units as u
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.time import Time
import numpy as np
import json
from scipy.spatial import cKDTree
from scipy.interpolate import interp1d
from scipy.ndimage import map_coordinates

from analyze import (EDGE, get_solutions, read_rows, rectangles, scan_geometry, scanner_pattern,
                     pixel_to_sky, polygon, overlap)
from fetch import DATA, CENTER, SCANS, PAIRS, fits_path
from science_extract import OUT

STAMP = 13
AXIS = np.arange(-STAMP, STAMP+1)
GY, GX = np.meshgrid(AXIS, AXIS, indexing="ij")
GRID = 8
POS_SNR = 10
EXPECTED_SNR = 10
ABSENCE_SNR = 3.5


def spatial(sky):
    east,north = CENTER.spherical_offsets_to(sky)
    return np.column_stack((east.arcsec,north.arcsec))


def from_spatial(xy):
    return CENTER.spherical_offsets_by(xy[:,0]*u.arcsec,xy[:,1]*u.arcsec)


def pct(x, q):
    x = np.asarray(x)
    return float(np.percentile(x[np.isfinite(x)],q)) if np.isfinite(x).any() else None


def crop_stats(x):
    return [pct(x,q) for q in (10,50,90)]


def jwrite(path,obj):
    path.write_text(json.dumps(obj,indent=2,allow_nan=False)+"\n")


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
    def read(cls,s,hdus,sol,archived,process,pattern_rows):
        wcs,full,trim,fixed,_ = scan_geometry(s,sol,archived)
        pattern = scanner_pattern(s,sol,process,pattern_rows)
        with np.load(OUT/f"sep-{s.scan}.npz") as data:
            rows=data["sources"]
            catalog=dict(zip(data["fields"],rows.T,strict=True))
            segment=data["tile_qa"]
        raw=rows[:,:2]
        xc,yc=pattern.transform(*raw.T)
        sky=spatial(pixel_to_sky(wcs,xc,yc))
        return cls(s,wcs,full,trim,pattern,hdus[0],rows,catalog,raw,sky,segment,fixed)

    def back(self,xy):
        return np.column_stack(self.pattern.transform(*self.wcs.world_to_pixel(
            from_spatial(xy)),inverse=True))

    def usable(self,raw):
        x,y=raw.T
        nx,ny=self.hdu.header["NAXIS1"],self.hdu.header["NAXIS2"]
        pad=STAMP+6
        good=(x>=EDGE+pad)&(x<nx-EDGE-pad)&(y>=EDGE+pad)&(y<ny-EDGE-pad)
        for x0,y0,x1,y1 in self.fixed:
            good &= ~((x>=x0-pad)&(x<x1+pad)&(y>=y0-pad)&(y<y1+pad))
        return good

    def quality(self):
        p=self.catalog
        return (np.isfinite(self.xy).all(1)&self.usable(self.raw)&(p["flag"]==0)&
                (p["a"]>0)&(p["b"]>=.60)&(p["a"]<10)&(p["a"]<2.3*p["b"])&(
                p["npix"]>=7)&(p["flux"]>0)&(p["peak"]>6*p["rms"]))


def clean_pairs(a,b):
    ia=np.flatnonzero(a.quality())
    ib=np.flatnonzero(b.quality())
    ta=cKDTree(a.xy[ia]);tb=cKDTree(b.xy[ib])
    dd,j=tb.query(a.xy[ia],k=2,workers=2)
    back,rev=ta.query(b.xy[ib],k=2,workers=2)
    k=np.arange(len(ia))
    use=(rev[j[:,0],0]==k)&(dd[:,0]<4)&(dd[:,1]>6)&(back[j[:,0],1]>6)
    return ia[use],ib[j[use,0]]


def train_split(xy):
    # Fixed seeded split used exclusively for registration and photometric calibration.
    ids=np.random.default_rng(56309).permutation(len(xy))
    return ids[:len(ids)//2],ids[len(ids)//2:]


def local(tree, values, xy, k=40):
    distances,idx=tree.query(xy,k=k,workers=2)
    return np.median(values[idx],axis=1), distances[:,-1]


def bins(xy):
    # 8 x 8 sky grid with approximately 0.75 degrees per cell.
    coord=np.clip(np.floor((xy/3600+3)/.75).astype(int),0,7)
    return coord[:,1]*GRID+coord[:,0]


def raw_pixels(plate,raw,*,offset=None):
    """Extract integer-grid patches and usable pixels around predicted coordinates."""
    positions = raw if offset is None else raw+offset
    xi=np.rint(positions[:,0]).astype(int); yi=np.rint(positions[:,1]).astype(int)
    arr=plate.hdu.data[yi[:,None,None]+GY,xi[:,None,None]+GX]
    value=arr.astype(np.float32)*plate.hdu.header.get("BSCALE",1)+plate.hdu.header.get("BZERO",0)
    bad=~np.isfinite(value)|(value<=0)|(value>=65520)
    if "BLANK" in plate.hdu.header:
        bad |= arr==plate.hdu.header["BLANK"]
    for a,b,c,d in plate.fixed:
        px=xi[:,None,None]+GX; py=yi[:,None,None]+GY
        bad |= (px>=a)&(px<c)&(py>=b)&(py<d)
    return -value,bad,positions-np.stack((xi,yi),axis=1)


def photometry(plate,raw,width, *, test_offsets=False, inject=None):
    result=np.full((len(raw),7),np.nan)
    valid=np.flatnonzero(plate.usable(raw)&np.isfinite(width)&(width>.55)&(width<12))
    offsets=[(0,0)]
    if test_offsets:
        offsets += [(x,y) for y in (-2,0,2) for x in (-2,0,2) if (x,y)!=(0,0)]
    for start in range(0,len(valid),384):
        ids=valid[start:start+384]
        v,bad,frac=raw_pixels(plate,raw[ids])
        sig=width[ids,None,None]
        dx=GX-frac[:,0,None,None]; dy=GY-frac[:,1,None,None]
        rr=dx*dx+dy*dy
        annulus=(rr>=8**2)&(rr<=12**2)
        sample=np.where(annulus&~bad,v,np.nan)
        # A fully masked annulus is skipped before the robust background measurement.
        good=np.sum(np.isfinite(sample),axis=(1,2))>100
        if not np.any(good):
            continue
        ids=ids[good]; sample=sample[good]; v=v[good];bad=bad[good]
        dx=dx[good];dy=dy[good];rr=rr[good];sig=sig[good]
        bg=np.nanmedian(sample,axis=(1,2),keepdims=True)
        rms=1.4826*np.nanmedian(np.abs(sample-bg),axis=(1,2))
        aperture=(rr<=6**2)
        clean=np.sum(bad & (rr<=7**2),axis=(1,2))==0
        rms=np.where(rms>0,rms,np.nan)
        resid=v-bg
        center_kernel=np.exp(-rr/(2*sig**2))
        center_kernel/=center_kernel.sum(axis=(1,2),keepdims=True)
        if inject is not None:
            # Inject analytically in the native stamp at known matched-filter S/N.
            error=rms/np.sqrt(np.sum(center_kernel**2*aperture,axis=(1,2)))
            resid += (inject*error[:,None,None])*center_kernel
        snr=[]; f0=e0=chi=aperture_flux=None
        for ox,oy in offsets:
            r2=(dx-ox)**2+(dy-oy)**2
            k=np.exp(-r2/(2*sig**2))
            k/=k.sum(axis=(1,2),keepdims=True)
            use=(r2<=6**2)&~bad
            den=np.sum(k*k*use,axis=(1,2))
            flux=np.sum(resid*k*use,axis=(1,2))/np.where(den>0,den,np.nan)
            error=rms/np.sqrt(den)
            snr.append(flux/error)
            if ox==0 and oy==0:
                f0,e0=flux,error
                inner=(r2<=5**2)
                diff=resid-flux[:,None,None]*k
                model=np.maximum(np.abs(flux[:,None,None]*k),0)
                chi=np.sqrt(np.sum(inner*(diff**2)/(rms[:,None,None]**2+(0.15*model)**2),
                                axis=(1,2))/np.sum(inner,axis=(1,2)))
                aperture_flux=np.sum(resid*aperture,axis=(1,2))
        result[ids]=np.column_stack((f0,e0,snr[0],np.max(snr,axis=0),chi,
                                     aperture_flux,clean.astype(float)))
    return result


def distribution(d, dx):
    return dict(n=len(d),p50=pct(d,50),p90=pct(d,90),p95=pct(d,95),
                median_east=pct(dx[:,0],50),median_north=pct(dx[:,1],50))


def fit_pair(a,b):
    ia,ib=clean_pairs(a,b)
    dxy=b.xy[ib]-a.xy[ia]
    train,hold=train_split(a.xy[ia])
    anchor=cKDTree(a.xy[ia][train])
    prediction, radius=local(anchor,dxy[train],a.xy[ia][hold])
    rawdelta=dxy[hold]
    delta=rawdelta-prediction
    cell=bins(a.xy[ia][hold])
    center=np.max(np.abs(a.xy[ia][hold]),axis=1)<3600
    edge=np.max(np.abs(a.xy[ia][hold]),axis=1)>2.35*3600
    distance=np.linalg.norm(delta,axis=1)
    training_width=[]
    for p,i in ((a,ia),(b,ib)):
        width=np.sqrt(p.catalog["a"][i]*p.catalog["b"][i])
        training_width.append(width)
    qa={"train":len(train),"holdout":len(hold),"radius_arcsec":crop_stats(radius),
        "geometric_full":overlap(a.full,b.full),"geometric_trimmed":overlap(a.trimmed,b.trimmed),
        "boundary_shared_deg2":{str(n): a.full.intersection(b.full).area if n==513 else
            polygon(a.wcs,(-.5,-.5,a.hdu.header["NAXIS1"]-.5,a.hdu.header["NAXIS2"]-.5),n)
            .intersection(polygon(b.wcs,(-.5,-.5,b.hdu.header["NAXIS1"]-.5,
                                         b.hdu.header["NAXIS2"]-.5),n)).area
            for n in (129,513,2049)},"holdout_regions":{},
        "cells":[]}
    for name,mask in (("all",np.ones(len(hold),bool)),("center",center),("edge",edge),
                      ("intermediate",~center&~edge)):
        qa["holdout_regions"][name]={"before":distribution(np.linalg.norm(rawdelta[mask],axis=1),
                                                             rawdelta[mask]),
                                     "after":distribution(distance[mask],delta[mask])}
    for c in range(64):
        iscell=cell==c
        qa["cells"].append(dict(cell=c,**distribution(distance[iscell],delta[iscell])))
    return ia,ib,dxy,train,hold,cell,distance,training_width,qa


def process_dir(a,b,pair_data,reverse):
    ia,ib,dxy,train,hold,cell,distance,widths,qa=pair_data
    if reverse:
        ia,ib,dxy,widths=ib,ia,-dxy,widths[::-1]
    center=a.xy[ia][train]
    train_tree=cKDTree(center)
    source_ids=np.flatnonzero(np.isfinite(a.xy).all(1)&a.usable(a.raw))
    other_ids=np.flatnonzero(np.isfinite(b.xy).all(1))
    tree=cKDTree(b.xy[other_ids])
    offset,radius=local(train_tree,dxy[train],a.xy[source_ids])
    predicted=a.xy[source_ids]+offset
    other_raw=b.back(predicted)
    dcat,near=tree.query(predicted,workers=2)
    # A 4 arcsec matching veto is larger than the local held-out residual for most of the field.
    common=b.usable(other_raw)
    unmatched=common&(dcat>4)
    obs=source_ids[unmatched]
    opos=other_raw[unmatched]
    pred=predicted[unmatched]
    cel=bins(a.xy[obs])
    valid_train=a.quality()[ia]&b.quality()[ib]
    rng=np.random.default_rng(4761+int(a.scan.scan))
    anchors=train[valid_train[train]]
    # Bounded, reproducible random subset across the entire field for plate transfer.
    anchors=rng.choice(anchors,size=min(18000,len(anchors)),replace=False)
    w0,w1=widths
    ap=photometry(a,a.raw[ia[anchors]],w0[anchors])
    bp=photometry(b,b.raw[ib[anchors]],w1[anchors])
    ratio=(bp[:,0]/ap[:,0])
    keep=(ap[:,2]>14)&(bp[:,2]>10)&(ap[:,6]==1)&(bp[:,6]==1)&np.isfinite(ratio)&(
          ratio>.05)&(ratio<20)
    phot_idx=anchors[keep]
    phot_tree=cKDTree(a.xy[ia[phot_idx]])
    ratio=ratio[keep]
    n_cal=len(phot_idx)
    if n_cal<300:
        raise ValueError(f"Insufficient photometric controls: {n_cal}")
    md,ij=phot_tree.query(a.xy[obs],k=60,workers=2)
    ratio10=np.percentile(ratio[ij],10,axis=1)
    ratio50=np.median(ratio[ij],axis=1)
    sigma1=np.median(w0[phot_idx][ij],axis=1)
    sigma2=np.median(w1[phot_idx][ij],axis=1)
    # Robust local width/elongation intervals of recurrent stars.
    cal_shape=a.catalog["a"][ia[phot_idx]]/a.catalog["b"][ia[phot_idx]]
    shape_hi=np.percentile(cal_shape[ij],95,axis=1)
    width_lo,width_hi=np.percentile(w0[phot_idx][ij],[3,97],axis=1)
    p=a.catalog
    w=np.sqrt(p["a"][obs]*p["b"][obs])
    elongation=p["a"][obs]/np.maximum(p["b"][obs],.001)
    image_tree=cKDTree(a.xy[np.isfinite(a.xy).all(1)])
    own_dist=image_tree.query(a.xy[obs],k=2,workers=2)[0][:,1]
    morphology=(a.quality()[obs]&(elongation<=np.minimum(1.65,shape_hi+.15))&
                (w>=np.maximum(.70,.80*width_lo))&(w<=1.18*width_hi)&(own_dist>8))
    phot1=photometry(a,a.raw[obs],sigma1)
    phot2=photometry(b,opos,sigma2,test_offsets=True)
    # Empirical sky noise measured at blank offset positions using the same PSF bank.
    blank_choice=hold[rng.choice(len(hold),size=min(len(hold),5000),replace=False)]
    blank_raw=b.raw[ib[blank_choice]]+np.stack((rng.uniform(22,39,len(blank_choice)),
                   rng.choice([-1,1],len(blank_choice))*rng.uniform(22,39,len(blank_choice))),axis=1)
    bok=b.usable(blank_raw)
    blank_raw=blank_raw[bok]; blank_choice=blank_choice[bok]
    bdet=cKDTree(b.raw)
    bok=bdet.query(blank_raw,workers=2)[0]>9
    blank_raw=blank_raw[bok]; blank_choice=blank_choice[bok]
    blank=photometry(b,blank_raw,w1[blank_choice],test_offsets=True)
    blankclean=(blank[:,6]==1)&np.isfinite(blank[:,2])
    noise=max(1.,1.4826*float(np.nanmedian(np.abs(blank[blankclean,2]-
                                                 np.nanmedian(blank[blankclean,2])))))
    goodpixels=(phot1[:,6]==1)&(phot2[:,6]==1)
    snr1=phot1[:,2]/noise;snr2=phot2[:,3]/noise
    conservative=phot1[:,0]*ratio10/phot2[:,1]/noise
    limits=(ABSENCE_SNR*phot2[:,1]*noise)/np.maximum(phot1[:,0]*ratio50,np.finfo(float).eps)
    pos=(snr1>=POS_SNR)&(phot1[:,4]<2.8)
    depth=(conservative>=EXPECTED_SNR)&(md[:,-1]<900)
    blank2=snr2<ABSENCE_SNR
    alignment=np.array([qa["cells"][int(c)]["p95"] or 99 for c in cel])<3
    fit_radius=radius[unmatched]
    alignment &= fit_radius<500
    # Reject crowded neighborhoods of one-off detections, a common signature of chains and smears.
    candidate_tree=cKDTree(a.raw[obs])
    clump=candidate_tree.query_ball_point(a.raw[obs],25.,return_length=True,workers=2)
    bright=np.flatnonzero(a.quality()&(p["peak"]>70*p["rms"]))
    bright_tree=cKDTree(a.raw[bright])
    bright_d=bright_tree.query(a.raw[obs],workers=2)[0]
    surroundings=(clump<=3)&(bright_d>22)
    cuts=[morphology,goodpixels,pos,depth,blank2,alignment,surroundings]
    cumul=np.logical_and.accumulate(np.array(cuts),axis=0)
    accepted=cumul[-1]
    # Held-out known stars, forced at positions predicted by the opposite plate.
    hidx=hold[rng.choice(len(hold),size=min(len(hold),3000),replace=False)]
    hp,_=local(train_tree,dxy[train],a.xy[ia[hidx]])
    ref_at=b.back(a.xy[ia[hidx]]+hp)
    recurrent=photometry(b,ref_at,w1[hidx],test_offsets=True)
    control_width=w1[blank_choice]
    injections={}
    for s in (5,8,10,15):
        dst=photometry(b,blank_raw,control_width,test_offsets=True,inject=s*noise)
        okay=blankclean&(dst[:,6]==1)&np.isfinite(dst[:,3])
        injections[str(s)]={"n":int(okay.sum()),"detected_at_3p5":int(np.sum(okay&(dst[:,3]/noise>=3.5))),
                            "detected_at_5":int(np.sum(okay&(dst[:,3]/noise>=5)))}
    control={"n_phot_calibrators":n_cal,"gain_p10_p50_p90":crop_stats(ratio),
             "noise_inflation":noise,"blank_n":int(blankclean.sum()),
             "blank_fraction_max_above_3p5":float(np.mean(blank[blankclean,3]/noise>=3.5)),
             "blank_max_p90":pct(blank[blankclean,3]/noise,90),"injections":injections,
             "recurrent_n":int(np.sum(recurrent[:,6]==1)),
             "recurrent_snr_max_p10_p50_p90":crop_stats(recurrent[recurrent[:,6]==1,3]/noise)}
    ledger={"direction":f"{a.scan.plate}-{b.scan.plate}","all_sep":len(a.rows),
            "usable_common":int(common.sum()),"comparison_detected_within_4arcsec":int(
                np.sum(common&(dcat<=4))),"unmatched":len(obs),"control":control,
            "after_cuts":dict(zip(("morphology","pixels","positive","depth","forced_blank",
                                  "registration","surroundings"),map(int,np.sum(cumul,axis=1)))),
            "cut_fail_independent":dict(zip(("morphology","pixels","positive","depth","forced_blank",
                                             "registration","surroundings"),map(int,np.sum(~np.array(cuts),axis=1))))}
    sky=from_spatial(a.xy[obs])
    np.savez_compressed(OUT/f"oneway-{a.scan.plate}-{b.scan.plate}.npz",ids=obs,
        columns=np.array(("ra","dec","x","y","other_x","other_y","snr_detect","snr_other_max",
                          "expected_snr_other_p10","flux_upper_ratio","width","elongation","chi",
                          "catalog_other_distance","clump","bright_distance","gain_median","fit_radius",
                          "local_sigma_self","local_sigma_other","source_bg_sigma","other_bg_sigma")),
        values=np.column_stack((sky.ra.deg,sky.dec.deg,*a.raw[obs].T,*opos.T,snr1,snr2,conservative,
          limits,w,elongation,phot1[:,4],dcat[unmatched],clump,bright_d,ratio50,fit_radius,sigma1,
          sigma2,phot1[:,1],phot2[:,1])),
        mask_names=np.array(tuple(ledger["after_cuts"])),cuts=cuts,accepted=accepted,
        cell=cel,phot_detect=phot1,phot_other=phot2)
    return ledger


def run_pair(pair):
    lookup={s.plate:s for s in SCANS}
    first,second=(lookup[i] for i in pair)
    solutions=get_solutions()
    archive={int(r["scan_id"]):r for r in read_rows(DATA/"scans.xml")}
    processes={int(r["process_id"]):r for r in read_rows(DATA/"processes.xml")}
    rows=read_rows(DATA/"scanner-pattern.xml")
    with fits.open(fits_path(first),memmap=True,do_not_scale_image_data=True) as fa, fits.open(
            fits_path(second),memmap=True,do_not_scale_image_data=True) as fb:
        a,b=[Plate.read(s,h,solutions[s.solution],archive[s.scan],processes[s.process],rows)
             for s,h in ((first,fa),(second,fb))]
        data=fit_pair(a,b)
        print(pair,"registered",data[-1]["holdout"],flush=True)
        directions=[process_dir(a,b,data,False),process_dir(b,a,data,True)]
        result=dict(plates=list(pair),astrometry=data[-1],directions=directions)
        jwrite(OUT/f"pair-{pair[0]}-{pair[1]}.json",result)
        print(pair,[x["after_cuts"] for x in directions],flush=True)


if __name__=="__main__":
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("--workers",type=int,default=2)
    args=parser.parse_args()
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        list(pool.map(run_pair,PAIRS))
