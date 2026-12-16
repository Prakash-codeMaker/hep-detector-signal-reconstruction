#!/usr/bin/env python3
"""Estimate banded continuum-residual covariance and propagate it into EW errors."""
from __future__ import annotations
import csv, json, math, urllib.request
from pathlib import Path

import numpy as np
from astropy.io import fits
from scipy.integrate import trapezoid

ROOT=Path.cwd()
DATA=ROOT/"covariance_data"
OUT=ROOT/"covariance_results"
DATA.mkdir(exist_ok=True); OUT.mkdir(exist_ok=True)

C=299792.458
BLOCK=800
MAX_LAG=8
SAMPLES=[
 {"target":"J000149-015939","dp_id":"ADP.2019-03-12T05:26:43.817","zem":2.815,"systems":[2.095,2.154]},
 {"target":"J000815-095854","dp_id":"ADP.2019-03-12T05:26:43.832","zem":1.955,"systems":[1.768]},
 {"target":"J001602-001225","dp_id":"ADP.2019-03-12T05:26:43.850","zem":2.085,"systems":[1.973]},
 {"target":"J003023-181956","dp_id":"ADP.2019-03-12T05:26:43.868","zem":2.550,"systems":[2.402]},
 {"target":"J004131-493611","dp_id":"ADP.2019-03-12T05:26:43.874","zem":3.240,"systems":[2.248]},
 {"target":"J010516-184642","dp_id":"ADP.2019-03-12T05:26:43.955","zem":3.025,"systems":[2.370]},
]
IONS={"CIV":[1548.1949,1550.7700],"MgII":[2796.3552,2803.5325]}

def get_spectrum(sample):
 path=DATA/(sample["target"]+".fits")
 if not path.exists() or path.stat().st_size<100_000:
  req=urllib.request.Request(
   f"https://dataportal.eso.org/dataPortal/file/{sample['dp_id']}",
   headers={"User-Agent":"SQUAD-banded-covariance/1.0"})
  with urllib.request.urlopen(req,timeout=120) as response,path.open("wb") as out:
   while True:
    b=response.read(1024*1024)
    if not b: break
    out.write(b)
 with fits.open(path,memmap=True) as h:
  tab=next(x for x in h if getattr(getattr(x,"data",None),"names",None)
           and {"WAVE","FLUX","ERR"}.issubset(set(x.data.names)))
  nms=list(tab.data.names); row=tab.data[0]
  w=np.asarray(row["WAVE"]).squeeze().astype(float)
  f=np.asarray(row["FLUX"]).squeeze().astype(float)
  e=np.asarray(row["ERR"]).squeeze().astype(float)
  st=np.asarray(row["STATUS"]).squeeze() if "STATUS" in nms else np.ones(w.size)
  npac=np.asarray(row["NPACLIP"]).squeeze() if "NPACLIP" in nms else np.ones(w.size)
  R=float(h[0].header.get("SPEC_RES",np.nan))
 n=min(len(w),len(f),len(e),len(st),len(npac))
 w,f,e,st,npac=[x[:n] for x in (w,f,e,st,npac)]
 ok=np.isfinite(w)&np.isfinite(f)&np.isfinite(e)&(e>0)&(st==1)&(npac>0)
 order=np.argsort(w)
 return w[order],f[order],e[order],ok[order],R,path

def polyfit_covariance(wave,flux,error,valid,block_size=BLOCK,max_lag=MAX_LAG,lag_shrink=0.8):
 products=[[] for _ in range(max_lag)]
 pair_counts=[0]*max_lag
 block_reports=[]
 nblocks=(len(wave)+block_size-1)//block_size
 for bi in range(nblocks):
  lo=bi*block_size; hi=min(len(wave),(bi+1)*block_size)
  g=valid[lo:hi]
  if g.sum()<0.85*(hi-lo): continue
  x=wave[lo:hi]; f=flux[lo:hi]; e=error[lo:hi]
  good=g.copy()
  if np.median(f[g])<0.94 or np.percentile(f[g],10)<0.70:
   continue
  t=np.linspace(-1,1,len(x))
  coeff=None
  for _ in range(5):
   if good.sum()<100: break
   coeff=np.polyfit(t[good],f[good],deg=2,w=1/e[good])
   cont=np.polyval(coeff,t)
   r=(f-cont)/e
   med=float(np.median(r[good]))
   scat=float(1.4826*np.median(np.abs(r[good]-med)))
   thresh=max(3.0,3.5*scat)
   new=g&(np.abs(r-med)<thresh)
   if np.array_equal(new,good): break
   good=new
  if coeff is None or good.sum()<100: continue
  cont=np.polyval(coeff,t)
  r=(f-cont)/e
  r=r-float(np.median(r[good]))
  r=np.clip(r,-4.0,4.0)
  for lag in range(1,max_lag+1):
   pair=good[:-lag]&good[lag:]
   if pair.sum()<40: continue
   x1=r[:-lag][pair]; x2=r[lag:][pair]
   products[lag-1].extend((x1*x2).tolist())
   pair_counts[lag-1]+=int(pair.sum())
  block_reports.append({
   "block_index":bi,"pixel_start":lo,"pixel_end":hi,
   "median_flux":float(np.median(f[g])),"q10_flux":float(np.percentile(f[g],10)),
   "accepted_residual_pixels":int(good.sum()),
   "normalized_residual_robust_sigma":scat,
  })
 rhos=[float(np.mean(p)) if p else None for p in products]
 residual_scales=[x["normalized_residual_robust_sigma"] for x in block_reports]
 scale2=float(np.median(np.square(residual_scales))) if residual_scales else 1.0
 cov_rho=[(x/scale2 if x is not None else None) for x in rhos]
 cov_rho=[(x*lag_shrink**(i+1) if x is not None else None) for i,x in enumerate(cov_rho)]
 return {
  "block_size_pixels":block_size,"lag_shrink_base":lag_shrink,
  "accepted_blocks":len(block_reports),
  "continuum_block_reports":block_reports,
  "residual_scale_median":float(np.median(residual_scales)) if residual_scales else None,
  "acf_pair_counts":pair_counts,
  "rho_lags_1_to_8_shrunk":cov_rho,
  "method":"Weighted quadratic continuum per selected block, iterative 3.5-sigma clipping, standardized residual ACF pooled within blocks; geometric lag shrinkage. Approximate stationary banded covariance, not an official ESO covariance matrix."
 }

def tri_weights(x):
 dx=np.diff(x); w=np.zeros(x.size)
 if x.size<2:return w
 w[0]=dx[0]/2; w[-1]=dx[-1]/2
 if x.size>2:w[1:-1]=(dx[:-1]+dx[1:])/2
 return w

def ew_errors(wave,flux,error,valid,z,rest,other_rest,line_index,rhos,half=300):
 centre=rest*(1+z); other=other_rest*(1+z); midpoint=(centre+other)/2; dv=half/C
 lo=centre*(1-dv); hi=centre*(1+dv)
 if line_index==0: hi=min(hi,midpoint)
 else: lo=max(lo,midpoint)
 m=valid&(wave>=lo)&(wave<=hi)
 if m.sum()<3: return {"pixels":int(m.sum()),"status":"insufficient"}
 x=wave[m]; f=flux[m]; e=error[m]; a=tri_weights(x)
 ew=float(trapezoid(1-f,x)/(1+z))
 diagvar=float(np.sum((a*e)**2))
 covvar=diagvar
 for lag,rho in enumerate(rhos,1):
  if rho is None or len(a)<=lag: continue
  covvar+=2*float(rho)*float(np.sum((a[:-lag]*e[:-lag])*(a[lag:]*e[lag:])))
 covvar=max(0.0,covvar)
 diag=math.sqrt(diagvar)/(1+z)
 band=math.sqrt(covvar)/(1+z)
 return {
  "pixels":int(m.sum()),"EW_rest_A":ew,
  "diagonal_ERR_A":diag,
  "banded_covariance_ERR_A":band,
  "banded_to_diagonal_error_factor":band/diag if diag>0 else None,
  "EW_over_diagonal_error":ew/diag if diag>0 else None,
  "EW_over_banded_covariance_error":ew/band if band>0 else None,
 }

def main():
 settings=[(400,0.6),(400,0.8),(400,1.0),
           (800,0.6),(800,0.8),(800,1.0),
           (1200,0.6),(1200,0.8),(1200,1.0)]
 all_line_rows=[]; all_system_rows=[]; noise_rows=[]
 for sample in SAMPLES:
  print("COVARIANCE_SENSITIVITY",sample["target"],flush=True)
  wave,flux,err,valid,R,path=get_spectrum(sample)
  for block_size,shrink in settings:
   noise=polyfit_covariance(wave,flux,err,valid,block_size=block_size,
                            max_lag=MAX_LAG,lag_shrink=shrink)
   acf=noise["rho_lags_1_to_8_shrunk"]
   factors=[]
   for z in sample["systems"]:
    for ion,restlines in IONS.items():
     pair=[]
     for j,rest in enumerate(restlines):
      row=ew_errors(wave,flux,err,valid,z,rest,restlines[1-j],j,acf)
      row.update({"target":sample["target"],"z_abs":z,"ion":ion,
                  "rest_wavelength_A":rest,"block_size_pixels":block_size,
                  "lag_shrink_base":shrink,"accepted_covariance_blocks":noise["accepted_blocks"]})
      pair.append(row); all_line_rows.append(row)
      if row.get("banded_to_diagonal_error_factor") is not None:
       factors.append(row["banded_to_diagonal_error_factor"])
     if len(pair)==2 and all("banded_covariance_ERR_A" in r for r in pair):
      all_system_rows.append({
       "target":sample["target"],"z_abs":z,"ion":ion,
       "block_size_pixels":block_size,"lag_shrink_base":shrink,
       "EW1_A":pair[0]["EW_rest_A"],"EW2_A":pair[1]["EW_rest_A"],
       "diag_err1_A":pair[0]["diagonal_ERR_A"],"diag_err2_A":pair[1]["diagonal_ERR_A"],
       "banded_err1_A":pair[0]["banded_covariance_ERR_A"],"banded_err2_A":pair[1]["banded_covariance_ERR_A"],
       "err_factor1":pair[0]["banded_to_diagonal_error_factor"],
       "err_factor2":pair[1]["banded_to_diagonal_error_factor"],
       "diag_snr1":pair[0]["EW_over_diagonal_error"],"diag_snr2":pair[1]["EW_over_diagonal_error"],
       "banded_snr1":pair[0]["EW_over_banded_covariance_error"],"banded_snr2":pair[1]["EW_over_banded_covariance_error"],
       "EW_ratio":pair[0]["EW_rest_A"]/pair[1]["EW_rest_A"] if pair[1]["EW_rest_A"]!=0 else None,
      })
   noise_rows.append({
    "target":sample["target"],"block_size_pixels":block_size,
    "lag_shrink_base":shrink,"accepted_blocks":noise["accepted_blocks"],
    "residual_scale_median":noise["residual_scale_median"],
    "rho_lags_1_to_8":acf,
    "median_EW_error_factor":float(np.median(factors)) if factors else None
   })
 settings_summary=[]
 for block_size,shrink in settings:
  q=[r["banded_to_diagonal_error_factor"] for r in all_line_rows
     if r["block_size_pixels"]==block_size and r["lag_shrink_base"]==shrink
     and r.get("banded_to_diagonal_error_factor") is not None]
  entry={"block_size_pixels":block_size,"lag_shrink_base":shrink,
         "median_error_factor":float(np.median(q)) if q else None,
         "min_error_factor":float(np.min(q)) if q else None,
         "max_error_factor":float(np.max(q)) if q else None}
  for ion in IONS:
   qi=[r["banded_to_diagonal_error_factor"] for r in all_line_rows
       if r["ion"]==ion and r["block_size_pixels"]==block_size and
       r["lag_shrink_base"]==shrink and r.get("banded_to_diagonal_error_factor") is not None]
   entry[ion+"_median_error_factor"]=float(np.median(qi)) if qi else None
  settings_summary.append(entry)
 with (OUT/"sensitivity_line_error_comparison.csv").open("w",newline="") as f:
  w=csv.DictWriter(f,fieldnames=list(all_line_rows[0].keys()));w.writeheader();w.writerows(all_line_rows)
 with (OUT/"sensitivity_system_error_comparison.csv").open("w",newline="") as f:
  w=csv.DictWriter(f,fieldnames=list(all_system_rows[0].keys()));w.writeheader();w.writerows(all_system_rows)
 with (OUT/"sensitivity_noise_parameters.csv").open("w",newline="") as f:
  w=csv.DictWriter(f,fieldnames=list(noise_rows[0].keys()));w.writeheader();w.writerows(noise_rows)
 summary={
  "title":"Sensitivity test for the exploratory banded SQUAD covariance estimate",
  "scope":"Six UVES SQUAD DR1 sightlines, seven catalogue DLA systems, both C IV and Mg II doublets; 9 covariance settings.",
  "settings":settings_summary,
  "sensitivity_range_over_all_settings":[
    min(x["median_error_factor"] for x in settings_summary if x["median_error_factor"] is not None),
    max(x["median_error_factor"] for x in settings_summary if x["median_error_factor"] is not None)
  ],
  "median_factor_by_block_size":{
   str(b):float(np.median([x["median_error_factor"] for x in settings_summary if x["block_size_pixels"]==b]))
   for b in (400,800,1200)
  },
  "median_factor_by_lag_shrink":{
   str(sh):float(np.median([x["median_error_factor"] for x in settings_summary if x["lag_shrink_base"]==sh]))
   for sh in (0.6,0.8,1.0)
  },
  "caveats":[
   "This remains an exploratory stationary banded covariance approximation, not a validated GLS uncertainty or an official ESO covariance product.",
   "Continuum-window selection, quadratic detrending, clipping and lag shrinkage are heuristic; the parameter-grid spread is only a sensitivity check.",
   "A wavelength-dependent or non-stationary noise model may be required; the empirical ACF in continuum regions may not describe absorption regions."
  ]
 }
 (OUT/"covariance_sensitivity_summary.json").write_text(json.dumps(summary,indent=2,allow_nan=False))
 print("COVARIANCE_SENSITIVITY_SUMMARY="+json.dumps(summary,indent=2),flush=True)
 print("SENSITIVITY_ROWS",len(all_system_rows),flush=True)

if __name__=="__main__": main()
