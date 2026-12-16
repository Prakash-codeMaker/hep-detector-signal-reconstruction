#!/usr/bin/env python3
"""Multi-sightline SQUAD DLA validation: EW, noise ACF and tied Voigt doublets."""
from __future__ import annotations
import json, math, sys, urllib.request
from pathlib import Path

import numpy as np
from astropy.io import fits
from scipy.ndimage import gaussian_filter1d
from scipy.integrate import trapezoid

sys.path.insert(0, str(Path(__file__).resolve().parent))
import eso_voigt_joint_fit as vfit

C = 299792.458
ROOT = Path.cwd()
DATA = ROOT / "multi_sightline_data"
OUT = ROOT / "multi_sightline_results"
DATA.mkdir(exist_ok=True)
OUT.mkdir(exist_ok=True)

# Target identifiers, DLA redshifts and H I columns are from Table 3 of
# Murphy et al. (2019), MNRAS 482, 3458. DP IDs are independently resolved
# through the public ESO ObsCore TAP service.
SAMPLES = [
    {"target":"J000149-015939", "dp_id":"ADP.2019-03-12T05:26:43.817",
     "zem":2.815, "systems":[
         {"zabs":2.095, "logNHI":20.65, "sigma_logNHI":0.10},
         {"zabs":2.154, "logNHI":20.30, "sigma_logNHI":0.10}]},
    {"target":"J000815-095854", "dp_id":"ADP.2019-03-12T05:26:43.832",
     "zem":1.955, "systems":[
         {"zabs":1.768, "logNHI":20.85, "sigma_logNHI":0.15}]},
    {"target":"J001602-001225", "dp_id":"ADP.2019-03-12T05:26:43.850",
     "zem":2.085, "systems":[
         {"zabs":1.973, "logNHI":20.83, "sigma_logNHI":0.05}]},
    {"target":"J003023-181956", "dp_id":"ADP.2019-03-12T05:26:43.868",
     "zem":2.550, "systems":[
         {"zabs":2.402, "logNHI":21.75, "sigma_logNHI":0.10}]},
    {"target":"J004131-493611", "dp_id":"ADP.2019-03-12T05:26:43.874",
     "zem":3.240, "systems":[
         {"zabs":2.248, "logNHI":20.46, "sigma_logNHI":0.13}]},
    {"target":"J010516-184642", "dp_id":"ADP.2019-03-12T05:26:43.955",
     "zem":3.025, "systems":[
         {"zabs":2.370, "logNHI":21.00, "sigma_logNHI":0.08}]},
]

def download_product(dp_id: str) -> Path:
    path = DATA / (dp_id.replace(":", "-") + ".fits")
    if path.exists() and path.stat().st_size > 100_000:
        return path
    url = f"https://dataportal.eso.org/dataPortal/file/{dp_id}"
    req = urllib.request.Request(url, headers={"User-Agent":"SQUAD-multisightline-validation/1.0"})
    with urllib.request.urlopen(req, timeout=120) as response, path.open("wb") as out:
        while True:
            chunk = response.read(1024 * 1024)
            if not chunk:
                break
            out.write(chunk)
    if path.stat().st_size < 100_000:
        raise RuntimeError(f"ESO product unexpectedly small: {dp_id} ({path.stat().st_size} bytes)")
    return path

def read_product(path: Path):
    with fits.open(path, memmap=True) as hdus:
        hdu = next(h for h in hdus if getattr(getattr(h,"data",None),"names",None)
                   and {"WAVE","FLUX","ERR"}.issubset(set(h.data.names)))
        names = list(hdu.data.names)
        row = hdu.data[0]
        wave = np.asarray(row["WAVE"]).squeeze().astype(float)
        flux = np.asarray(row["FLUX"]).squeeze().astype(float)
        err = np.asarray(row["ERR"]).squeeze().astype(float)
        status = np.asarray(row["STATUS"]).squeeze() if "STATUS" in names else np.ones(wave.size)
        np_after = np.asarray(row["NPACLIP"]).squeeze() if "NPACLIP" in names else np.ones(wave.size)
        header = dict(hdus[0].header)
        spec_res = float(hdus[0].header.get("SPEC_RES", np.nan))
    n = min(len(wave),len(flux),len(err),len(status),len(np_after))
    wave,flux,err,status,np_after = [a[:n] for a in (wave,flux,err,status,np_after)]
    valid = (np.isfinite(wave)&np.isfinite(flux)&np.isfinite(err)&(err>0)&
             (status==1)&(np_after>0))
    order = np.argsort(wave)
    return wave[order],flux[order],err[order],valid[order],spec_res,header

def continuum_noise_metrics(wave, flux, err, valid):
    # High-pass residuals in continuum-dominated regions. This mask is an
    # empirical diagnostic, not a certified line-free or telluric-free mask.
    smooth = gaussian_filter1d(flux, sigma=8, mode="nearest")
    grad = np.gradient(smooth)
    norm_resid = (flux-smooth)/err
    mask = (valid & np.isfinite(norm_resid) & (smooth>0.90) & (smooth<1.10) &
            (np.abs(grad)<0.003) & (np.abs(norm_resid)<3.0))
    rr = norm_resid[mask]
    if rr.size < 500:
        raise RuntimeError(f"Too few continuum-dominated pixels for ACF estimate: {rr.size}")
    med = float(np.median(rr))
    robust_sigma = float(1.4826*np.median(np.abs(rr-med)))
    acf = []
    for lag in range(1,11):
        n = len(mask)-lag
        pair = np.ones(n,dtype=bool)
        for shift in range(lag+1):
            pair &= mask[shift:shift+n]
        x = norm_resid[:n][pair]
        y = norm_resid[lag:lag+n][pair]
        rho = float(np.corrcoef(x,y)[0,1]) if len(x)>=100 else None
        acf.append({"lag_pixels":lag,"pairs":int(len(x)),"rho":rho})
    rho_sum = sum(x["rho"] for x in acf if x["rho"] is not None)
    vif = max(1.0, 1.0 + 2.0*rho_sum)
    return {
        "continuum_dominated_pixel_count":int(mask.sum()),
        "normalized_highpass_residual_robust_sigma":robust_sigma,
        "lag_autocorrelation":acf,
        "approximate_variance_inflation_factor_lags_1_to_10":float(vif),
        "approximate_EW_error_scale_factor":float(math.sqrt(vif)),
        "method_note":"Empirical ACF from high-pass residuals in continuum-dominated pixels; not a complete covariance matrix."
    }

def trapezoid_weights(x):
    dx = np.diff(x)
    w = np.zeros(x.size)
    if x.size < 2:
        return w
    w[0] = dx[0]/2
    w[-1] = dx[-1]/2
    if x.size > 2:
        w[1:-1] = (dx[:-1]+dx[1:])/2
    return w

def direct_ews(wave, flux, err, valid, zabs):
    systems = {}
    for ion, rests in vfit.IONS.items():
        centres = [r*(1+zabs) for r in rests["rest"]]
        midpoint = sum(centres)/2
        ionrows = []
        for j,(rest,centre) in enumerate(zip(rests["rest"],centres)):
            lo = centre*(1-300/C)
            hi = centre*(1+300/C)
            if j==0: hi=min(hi,midpoint)
            else: lo=max(lo,midpoint)
            m = valid&(wave>=lo)&(wave<=hi)
            if m.sum()<3:
                ionrows.append({"rest_wavelength_A":rest,"valid_pixels":int(m.sum()),
                                "coverage":"insufficient"})
                continue
            x=wave[m]; f=flux[m]; e=err[m]; w=trapezoid_weights(x)
            ew_obs=float(trapezoid(1-f,x))
            sigma_obs=float(np.sqrt(np.sum((w*e)**2)))
            ionrows.append({
                "rest_wavelength_A":rest,"valid_pixels":int(m.sum()),
                "window_A":[float(lo),float(hi)],
                "EW_rest_A":ew_obs/(1+zabs),
                "EW_diagonal_ERR_A":sigma_obs/(1+zabs),
                "median_flux":float(np.median(f)),
            })
        systems[ion]=ionrows
        if len(ionrows)==2 and all("EW_rest_A" in x for x in ionrows):
            systems[ion+"_doublet"]={
                "ratio_stronger_over_weaker":ionrows[0]["EW_rest_A"]/ionrows[1]["EW_rest_A"],
                "total_rest_EW_A":ionrows[0]["EW_rest_A"]+ionrows[1]["EW_rest_A"],
            }
    return systems

def main():
    all_results = {
        "catalogue":"Murphy et al. 2019, MNRAS 482, 3458, Table 3",
        "scope":"Six SQUAD sightlines; seven published DLA redshift systems; C IV and Mg II doublets where coverage permits.",
        "targets":[],
        "cautions":[
            "Direct-EW error uses diagonal Phase-3 ERR only; ACF-derived error inflation is an approximate stationarity diagnostic.",
            "The continuum-dominated mask is empirical and is not a vetted line-free or telluric-free mask.",
            "Gaussian LSF is initialized from the product nominal resolving power; no direct LSF calibration from an unresolved calibration line is claimed.",
            "Voigt component counts and columns are exploratory unless residuals and covariance checks support the model.",
            "The DLA redshift and H I column density are catalogue metadata, not fit outputs."
        ]
    }
    for sample in SAMPLES:
        print("PROCESSING",sample["target"],flush=True)
        path=download_product(sample["dp_id"])
        wave,flux,err,valid,spec_res,header=read_product(path)
        if not np.isfinite(spec_res) or spec_res<=0:
            spec_res=float(header.get("SPEC_RES",np.nan))
        noise=continuum_noise_metrics(wave,flux,err,valid)
        target_result={
            "target":sample["target"],"dp_id":sample["dp_id"],
            "published_z_em":sample["zem"],"file_bytes":path.stat().st_size,
            "wavelength_range_A":[float(wave.min()),float(wave.max())],
            "pixel_count":int(wave.size),"valid_pixels":int(valid.sum()),
            "valid_fraction":float(valid.mean()),
            "nominal_resolving_power_header":spec_res,
            "nominal_instrumental_FWHM_km_s":float(C/spec_res),
            "median_pixel_velocity_spacing_km_s":float(C*np.median(np.diff(np.log(wave)))),
            "median_phase3_ERR":float(np.median(err[valid])),
            "noise_covariance_diagnostic":noise,
            "systems":[]
        }
        for system in sample["systems"]:
            zabs=system["zabs"]
            measurement=direct_ews(wave,flux,err,valid,zabs)
            # Coverage is checked independently from the EW window pixel counts.
            cover={}
            for ion,spec in vfit.IONS.items():
                centres=[r*(1+zabs) for r in spec["rest"]]
                cover[ion]=[
                    bool(centre*(1-300/C)>=wave.min() and centre*(1+300/C)<=wave.max())
                    for centre in centres
                ]
            sysrow={
                **system,"direct_EW":measurement,
                "doublet_coverage":cover,
                "voigt_fit":{
                    "CIV":"not_run","MgII":"not_run"
                }
            }
            for ion in ("CIV","MgII"):
                if not all(cover[ion]):
                    sysrow["voigt_fit"][ion]="not_run_incomplete_wavelength_coverage"
                    continue
                vfit.Z_ABS=zabs
                vfit.OUT=OUT/f"{sample['target']}_z{zabs:.3f}"
                vfit.OUT.mkdir(parents=True,exist_ok=True)
                unique_name=f"{ion}_{sample['target']}_z{zabs:.3f}"
                summary=vfit.fit_ion(
                    unique_name,vfit.IONS[ion],wave,flux,err,err,valid,spec_res
                )
                sysrow["voigt_fit"][ion]=summary
            target_result["systems"].append(sysrow)
        all_results["targets"].append(target_result)
    out=OUT/"multi_sightline_summary.json"
    out.write_text(json.dumps(all_results,indent=2,allow_nan=False))
    print("MULTISIGHTLINE_SUMMARY="+json.dumps(all_results,indent=2,allow_nan=False),flush=True)
    print("RESULTS_WRITTEN",out,flush=True)

if __name__=="__main__":
    main()
