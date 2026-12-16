#!/usr/bin/env python3
"""Empirical non-catalogue doublet-window scan for false-candidate calibration."""
from __future__ import annotations
import csv, json, math, urllib.request
from pathlib import Path

import numpy as np
from astropy.io import fits
from scipy.integrate import trapezoid

ROOT = Path.cwd()
DATA = ROOT / "null_scan_data"
OUT = ROOT / "null_scan_results"
DATA.mkdir(exist_ok=True)
OUT.mkdir(exist_ok=True)

C = 299792.458
HALF_WINDOW_KMS = 150.0
GRID_SPACING_KMS = 750.0
CATALOGUE_EXCLUSION_KMS = 1000.0

# DLA systems and quasar redshifts from the SQUAD DR1 catalogue (Murphy et al. 2019, Table 3).
SAMPLES = [
    {"target":"J000149-015939","dp_id":"ADP.2019-03-12T05:26:43.817","zem":2.815,"dla_z":[2.095,2.154]},
    {"target":"J000815-095854","dp_id":"ADP.2019-03-12T05:26:43.832","zem":1.955,"dla_z":[1.768]},
    {"target":"J001602-001225","dp_id":"ADP.2019-03-12T05:26:43.850","zem":2.085,"dla_z":[1.973]},
    {"target":"J003023-181956","dp_id":"ADP.2019-03-12T05:26:43.868","zem":2.550,"dla_z":[2.402]},
    {"target":"J004131-493611","dp_id":"ADP.2019-03-12T05:26:43.874","zem":3.240,"dla_z":[2.248]},
    {"target":"J010516-184642","dp_id":"ADP.2019-03-12T05:26:43.955","zem":3.025,"dla_z":[2.370]},
]
IONS = {
    "CIV": {"rest":[1548.1949,1550.7700]},
    "MgII":{"rest":[2796.3552,2803.5325]},
}

def download_product(dp_id, target):
    path=DATA/(target+".fits")
    if path.exists() and path.stat().st_size>100_000:
        return path
    url=f"https://dataportal.eso.org/dataPortal/file/{dp_id}"
    req=urllib.request.Request(url,headers={"User-Agent":"SQUAD-empirical-null-scan/1.0"})
    with urllib.request.urlopen(req,timeout=120) as response, path.open("wb") as out:
        while True:
            block=response.read(1024*1024)
            if not block: break
            out.write(block)
    if path.stat().st_size<100_000:
        raise RuntimeError(f"ESO download failed or truncated for {target}")
    return path

def read_product(path):
    with fits.open(path,memmap=True) as hdus:
        hdu=next(h for h in hdus if getattr(getattr(h,"data",None),"names",None)
                 and {"WAVE","FLUX","ERR"}.issubset(set(h.data.names)))
        names=list(hdu.data.names)
        row=hdu.data[0]
        wave=np.asarray(row["WAVE"]).squeeze().astype(float)
        flux=np.asarray(row["FLUX"]).squeeze().astype(float)
        err=np.asarray(row["ERR"]).squeeze().astype(float)
        status=np.asarray(row["STATUS"]).squeeze() if "STATUS" in names else np.ones(wave.size)
        npa=np.asarray(row["NPACLIP"]).squeeze() if "NPACLIP" in names else np.ones(wave.size)
        R=float(hdus[0].header.get("SPEC_RES",np.nan))
    n=min(map(len,(wave,flux,err,status,npa)))
    wave,flux,err,status,npa=[x[:n] for x in (wave,flux,err,status,npa)]
    valid=(np.isfinite(wave)&np.isfinite(flux)&np.isfinite(err)&(err>0)&
           (status==1)&(npa>0))
    order=np.argsort(wave)
    return wave[order],flux[order],err[order],valid[order],R

def z_grid(wave,zem,rest,ion):
    zmin=max(0.0,float(wave.min()/min(rest)-1.0))
    zmax=min(float(wave.max()/max(rest)-1.0),zem-0.12)
    if ion=="CIV":
        # Avoid the quasar's Ly-alpha forest in this background scan.
        zmin=max(zmin,(1215.67*(1+zem)+200.0)/min(rest)-1.0)
    if zmax<=zmin:
        return []
    dlog=GRID_SPACING_KMS/C
    n=int(math.floor(math.log((1+zmax)/(1+zmin))/dlog))
    return [(1+zmin)*math.exp(i*dlog)-1 for i in range(n+1)]

def trapezoid_weights(x):
    dx=np.diff(x)
    w=np.zeros(x.size)
    if x.size<2: return w
    w[0]=dx[0]/2
    w[-1]=dx[-1]/2
    if x.size>2: w[1:-1]=(dx[:-1]+dx[1:])/2
    return w

def line_measurement(wave,flux,err,valid,centre):
    half=centre*HALF_WINDOW_KMS/C
    lo,hi=centre-half,centre+half
    m=valid&(wave>=lo)&(wave<=hi)
    if m.sum()<20: return None
    x=wave[m]; f=flux[m]; e=err[m]
    if x.size<2: return None
    w=trapezoid_weights(x)
    ew=float(trapezoid(1-f,x))
    sigma=float(np.sqrt(np.sum((w*e)**2)))
    if sigma<=0 or not np.isfinite(sigma): return None
    return {
        "pixels":int(x.size),
        "EW_rest_A":ew, # Convert by (1+z) outside
        "EW_observed_A":ew,
        "sigma_observed_A":sigma,
        "SNR":ew/sigma,
        "median_flux":float(np.median(f)),
    }

def main():
    all_windows=[]
    spectrum_summaries=[]
    for sample in SAMPLES:
        target=sample["target"]
        print("SCANNING",target,flush=True)
        path=download_product(sample["dp_id"],target)
        wave,flux,err,valid,R=read_product(path)
        if not (0.75<float(np.median(flux[valid]))<1.25):
            raise RuntimeError(f"Unexpected non-normalized flux for {target}")
        for ion,spec in IONS.items():
            candidates=z_grid(wave,sample["zem"],spec["rest"],ion)
            used=0; skipped=0
            for z in candidates:
                if any(abs(C*math.log((1+z)/(1+zd)))<CATALOGUE_EXCLUSION_KMS
                       for zd in sample["dla_z"]):
                    skipped+=1
                    continue
                centres=[r*(1+z) for r in spec["rest"]]
                lines=[line_measurement(wave,flux,err,valid,c) for c in centres]
                if any(x is None for x in lines):
                    skipped+=1
                    continue
                ew1=lines[0]["EW_observed_A"]/(1+z)
                ew2=lines[1]["EW_observed_A"]/(1+z)
                sig1=lines[0]["sigma_observed_A"]/(1+z)
                sig2=lines[1]["sigma_observed_A"]/(1+z)
                s1=ew1/sig1; s2=ew2/sig2
                p1=max(0.0,s1); p2=max(0.0,s2)
                combined=math.sqrt(p1*p1+p2*p2)
                ratio=ew1/ew2 if ew2>0 else None
                coherent=(s1>0 and s2>0 and ratio is not None and 0.5<=ratio<=2.5)
                all_windows.append({
                    "target":target,"ion":ion,"product_id":sample["dp_id"],
                    "z_window":z,"n_pixels_line1":lines[0]["pixels"],
                    "n_pixels_line2":lines[1]["pixels"],
                    "EW1_rest_A":ew1,"EW2_rest_A":ew2,
                    "sigma1_diagonal_A":sig1,"sigma2_diagonal_A":sig2,
                    "SNR1":s1,"SNR2":s2,"combined_positive_SNR":combined,
                    "doublet_ratio_1_over_2":ratio,
                    "coherent_absorption_ratio_0p5_to_2p5":coherent,
                    "catalogue_DLA_exclusion_kms":CATALOGUE_EXCLUSION_KMS,
                    "half_window_kms":HALF_WINDOW_KMS,
                })
                used+=1
            subset=[x for x in all_windows if x["target"]==target and x["ion"]==ion]
            ss=[x["combined_positive_SNR"] for x in subset]
            cs=[x for x in subset if x["coherent_absorption_ratio_0p5_to_2p5"]]
            summary={
                "target":target,"ion":ion,"candidate_redshifts":len(candidates),
                "catalogue_or_invalid_windows_skipped":skipped,"tested_windows":used,
                "combined_SNR_quantiles": {
                    str(q):float(np.quantile(ss,q)) for q in (0.50,0.90,0.95,0.99)
                } if ss else {},
                "all_windows_count_combined_SNR_ge_3":int(sum(x>=3 for x in ss)),
                "all_windows_count_combined_SNR_ge_4":int(sum(x>=4 for x in ss)),
                "all_windows_count_combined_SNR_ge_5":int(sum(x>=5 for x in ss)),
                "coherent_windows_count_combined_SNR_ge_3":int(sum(x["combined_positive_SNR"]>=3 for x in cs)),
                "coherent_windows_count_combined_SNR_ge_4":int(sum(x["combined_positive_SNR"]>=4 for x in cs)),
                "coherent_windows_count_combined_SNR_ge_5":int(sum(x["combined_positive_SNR"]>=5 for x in cs)),
                "coherent_windows_count":len(cs),
                "formal_note":"Empirical non-catalogue background, not a pure line-free noise sample; unknown absorbers, blends and telluric contamination can remain. Diagonal pixel errors only; overlapping/redshift-adjacent statistics are not independent."
            }
            spectrum_summaries.append(summary)
    # Overall counts should be derived from the flat full table; they are descriptive
    # and must not be interpreted as independent Bernoulli trials.
    overall={}
    for ion in IONS:
        subset=[x for x in all_windows if x["ion"]==ion]
        coh=[x for x in subset if x["coherent_absorption_ratio_0p5_to_2p5"]]
        overall[ion]={
            "tested_windows":len(subset),
            "combined_SNR_quantiles":{str(q):float(np.quantile([x["combined_positive_SNR"] for x in subset],q))
                                      for q in (0.5,0.9,0.95,0.99)} if subset else {},
            "coherent_windows":len(coh),
            "coherent_count_ge3":sum(x["combined_positive_SNR"]>=3 for x in coh),
            "coherent_count_ge4":sum(x["combined_positive_SNR"]>=4 for x in coh),
            "coherent_count_ge5":sum(x["combined_positive_SNR"]>=5 for x in coh),
        }
    summary={
        "title":"ESO SQUAD empirical non-catalogue doublet-window scan",
        "scope":"Six SQUAD UVES DR1 sightlines; C IV and Mg II; redshift grid step ~750 km/s; ±150 km/s component windows.",
        "exclusion":"Known Table-3 DLA redshifts masked by ±1000 km/s in each sightline.",
        "overall":overall,
        "per_sightline_ion":spectrum_summaries,
        "caveats":[
            "This is an empirical non-catalogue-window background, not a certified line-free null set: unlisted absorbers, blends, telluric and sky residuals may remain.",
            "Flux uses continuum-normalized SQUAD Phase-3 FLUX without a new continuum fit.",
            "Equivalent-width errors use diagonal Phase-3 ERR only; adjacent-pixel covariance is not propagated.",
            "The grid spacing and adjacent redshift windows are not independent trials; counts are descriptive, not a binomial false-positive probability.",
            "The EW statistic is a quick candidate-ranking diagnostic, not the full Voigt profile pipeline.",
            "C IV windows are restricted redward of the quasar Ly-alpha region; Mg II scans use spectral coverage and z_em constraints.",
        ],
    }
    (OUT/"empirical_null_scan_summary.json").write_text(json.dumps(summary,indent=2,allow_nan=False))
    with (OUT/"empirical_null_scan_summary.csv").open("w",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=list(spectrum_summaries[0].keys()))
        writer.writeheader(); writer.writerows(spectrum_summaries)
    with (OUT/"empirical_null_windows.csv").open("w",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=list(all_windows[0].keys()))
        writer.writeheader(); writer.writerows(all_windows)
    print("EMPIRICAL_NULL_SUMMARY="+json.dumps(summary,indent=2,allow_nan=False),flush=True)
    print("EMPIRICAL_NULL_SCAN_DONE windows=",len(all_windows),flush=True)

if __name__=="__main__":
    main()
