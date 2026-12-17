#!/usr/bin/env python3
"""Extract empirical ThAr line profiles from the 84 UPL inputs.

Coordinates are interpreted as FITS-style one-based pixel coordinates:
row = Y - 1, column centre = X - 1. This is tested against extracted image
signals and against the original WPol XWidth measurements. Outputs are
per-line diagnostics and per-input/chip/wavelength-bin empirical profiles.
The outputs are calibration-profile evidence, not yet the final coadd LSF.
"""
from __future__ import annotations
import csv, json, math, re
from collections import defaultdict
from pathlib import Path
from typing import Any

import numpy as np
from astropy.io import fits

ROOT = Path.cwd()
TARGET = "J003023-181956"
SEARCH_ROOT = ROOT / "reduction_extract"
OUT = ROOT / "uves_empirical_lsf_profiles"
C_KMS = 299792.458
GAUSS_FWHM = 2.354820045
PROFILE_RADIUS_PIX = 12.0
PROFILE_BACKGROUND_EDGE_PIX = 9.5
MIN_LINE_SEPARATION_PIX = 14.0
OFFSET_GRID = np.arange(-PROFILE_RADIUS_PIX, PROFILE_RADIUS_PIX + 0.0001, 0.25)
VELOCITY_GRID = np.arange(-50.0, 50.0001, 0.5)
WAVE_BIN_A = 100.0
OUT.mkdir(parents=True, exist_ok=True)

def sval(v: Any) -> str:
    if v is None: return ""
    if isinstance(v, bytes): return v.decode("ascii", "replace").strip()
    try:
        if np.ma.is_masked(v): return ""
    except Exception: pass
    return str(v).strip()

def fval(v: Any):
    try:
        if v is None or np.ma.is_masked(v): return None
        x = float(v)
        return x if math.isfinite(x) else None
    except Exception: return None

def ival(v: Any, default=0):
    x=fval(v)
    return int(x) if x is not None else default

def parse_upl(path: Path):
    general, records = {}, {}
    for raw in path.read_text(encoding="utf-8", errors="replace").splitlines():
        line=raw.strip()
        m=re.match(r"^([A-Za-z0-9_]+)\s*=\s*(.*?)\s*$",line)
        if not m: continue
        key,value=m.groups()
        item=re.match(r"^(\d{3})_(PATH|FLUX|ERRO|WPOL|VSHT|DTRT)$",key)
        if item: records.setdefault(item.group(1),{})[item.group(2)]=value
        else: general[key]=value
    return general,records

def locate(filename: str):
    if not filename: return None
    matches=sorted(SEARCH_ROOT.rglob(Path(filename).name))
    return matches[0] if matches else None

def find_wpol_table(hdul):
    for h in hdul:
        data=h.data
        names=list(getattr(getattr(data,"dtype",None),"names",[]) or [])
        u={n.upper():n for n in names}
        if {"X","Y","WAVEC","XWIDTH","PIXEL","NLINSOL"}.issubset(u):
            return data,u
    return None,None


def read_uvpopler_order_bounds(hdul):
    """Read v1.00's FABSORD/LABSORD order range from the wavelength HDU.

    UVES_popler assigns zero-based order index i to physical diffraction order
    FABSORD + i*sign(LABSORD-FABSORD).  WPol table ORDER is the physical order
    number; it must not be replaced by detector Y/image row.
    """
    headers = [hdul[5].header] if len(hdul) > 5 else []
    headers += [h.header for i, h in enumerate(hdul) if i != 5]
    found = {}
    for hdr in headers:
        for card in hdr.cards:
            if card.keyword != "HISTORY":
                continue
            value = str(card.value).strip()
            for key in ("FABSORD", "LABSORD"):
                if key not in found:
                    match = re.search(rf"\b{key}\s*[,=]?\s*(-?\d+)\b", value)
                    if match:
                        found[key] = int(match.group(1))
        if "FABSORD" in found and "LABSORD" in found:
            break
    if "FABSORD" not in found or "LABSORD" not in found:
        raise RuntimeError("Could not recover FABSORD/LABSORD from WPol wavelength HDU")
    first, last = found["FABSORD"], found["LABSORD"]
    slope = 1 if last >= first else -1
    return first, last, slope, abs(last - first) + 1


def line_fwhm(profile: np.ndarray, xgrid: np.ndarray):
    if profile.size<3 or not np.all(np.isfinite(profile)): return None
    peak_i=int(np.argmax(profile)); peak=float(profile[peak_i])
    if peak<=0: return None
    half=peak/2.0
    left=None; right=None
    for i in range(peak_i-1,-1,-1):
        if profile[i] < half <= profile[i+1]:
            frac=(half-profile[i])/(profile[i+1]-profile[i]) if profile[i+1]!=profile[i] else 0.5
            left=float(xgrid[i]+frac*(xgrid[i+1]-xgrid[i])); break
    for i in range(peak_i,profile.size-1):
        if profile[i] >= half > profile[i+1]:
            frac=(half-profile[i])/(profile[i+1]-profile[i]) if profile[i+1]!=profile[i] else 0.5
            right=float(xgrid[i]+frac*(xgrid[i+1]-xgrid[i])); break
    if left is None or right is None or right<=left: return None
    return right-left

def nearest_distances(lines):
    byrow=defaultdict(list)
    for i,r in enumerate(lines):
        byrow[int(r["row"])].append((float(r["x0"]),i))
    out=[math.inf]*len(lines)
    for arr in byrow.values():
        arr.sort()
        for k,(_,idx) in enumerate(arr):
            ds=[]
            if k: ds.append(arr[k][0]-arr[k-1][0])
            if k+1<len(arr): ds.append(arr[k+1][0]-arr[k][0])
            out[idx]=min(ds) if ds else math.inf
    return out

def main():
    upl_candidates=sorted(SEARCH_ROOT.rglob(f"{TARGET}.upl"))
    if not upl_candidates: raise FileNotFoundError("Final SQUAD UPL not found")
    upl_candidates.sort(key=lambda p:("final-spectrum" not in str(p).lower(),len(str(p))))
    upl=upl_candidates[0]
    upl_settings,inputs=parse_upl(upl)
    line_rows_out=[]
    profile_groups=defaultdict(list)
    input_summaries=[]
    counts=defaultdict(int)
    coordinate_rows=defaultdict(int)

    for upl_index,rec in sorted(inputs.items()):
        flux_name=Path(rec.get("FLUX","")).name
        wpol_name=Path(rec.get("WPOL","")).name
        flux=locate(flux_name)
        wpol=locate(wpol_name)
        stem=wpol_name[len("wpol_"):] if wpol_name.startswith("wpol_") else ""
        thar_name=f"thar_{stem}" if stem else ""
        thar=locate(thar_name)
        chip=stem.rsplit("_",1)[-1].replace(".fits","").upper() if stem else ""
        if not all([flux,wpol,thar]):
            input_summaries.append({"upl_index":upl_index,"flux":flux_name,"wpol":wpol_name,
                                    "thar":thar_name,"status":"missing_product"})
            counts["inputs_missing_product"]+=1
            continue

        with fits.open(wpol,memmap=False,ignore_missing_end=True) as wh:
            first_order, last_order, order_slope, n_orders = read_uvpopler_order_bounds(wh)
            table,col=find_wpol_table(wh)
            if table is None:
                input_summaries.append({"upl_index":upl_index,"flux":flux_name,"wpol":wpol_name,
                                        "thar":thar_name,"status":"no_line_table"})
                counts["inputs_no_line_table"]+=1
                continue
            raw=[]
            for rr in table:
                nlin=ival(rr[col["NLINSOL"]])
                select=ival(rr[col["SELECT"]],1) if "SELECT" in col else 1
                if nlin!=1 or select!=1: continue
                x=fval(rr[col["X"]]); y=fval(rr[col["Y"]])
                wave=fval(rr[col["WAVEC"]]); width=fval(rr[col["XWIDTH"]]); disp=fval(rr[col["PIXEL"]])
                if None in (x,y,wave,width,disp) or width<=0 or wave<=0 or disp==0: continue
                row=int(round(y))-1
                order_id=fval(rr[col["ORDER"]]) if "ORDER" in col else None
                abs_order=fval(rr[col["ABSORDER"]]) if "ABSORDER" in col else None
                order_index=None
                if order_id is not None:
                    physical_order=int(round(order_id))
                    order_index=(physical_order-first_order)*order_slope
                    if not (0 <= order_index < n_orders):
                        counts["invalid_physical_order_mapping"]+=1
                        order_index=None
                raw.append({"x":x,"y":y,"x0":x-1.0,"row":row,
                            "order_id":order_id,"abs_order":abs_order,
                            "uvpopler_order_index":order_index,
                            "wave_A":wave,"xwidth_sigma_pix":width,"pixel_A_per_pix":abs(disp)})
        nearest=nearest_distances(raw)

        with fits.open(thar,memmap=False,ignore_missing_end=True) as th:
            image=np.asarray(th[0].data,dtype=float) if th[0].data is not None else None
            if image is None or image.ndim!=2:
                input_summaries.append({"upl_index":upl_index,"flux":flux_name,"wpol":wpol_name,
                                        "thar":thar_name,"status":"thar_not_2d"})
                counts["inputs_thar_not_2d"]+=1
                continue
            nr,nc=image.shape
            valid=0; extracted=0; isolated=0; high_snr=0; included=0
            for j,line in enumerate(raw):
                row=line["row"]; x0=line["x0"]
                if row<0 or row>=nr or x0<PROFILE_RADIUS_PIX or x0>=nc-PROFILE_RADIUS_PIX:
                    counts["invalid_xy"]+=1
                    continue
                valid+=1
                abs_x=x0+OFFSET_GRID
                pix_axis=np.arange(nc,dtype=float)
                prof=np.interp(abs_x,pix_axis,image[row])
                left=np.nanmedian(prof[OFFSET_GRID<=-PROFILE_BACKGROUND_EDGE_PIX])
                right=np.nanmedian(prof[OFFSET_GRID>=PROFILE_BACKGROUND_EDGE_PIX])
                frac=(OFFSET_GRID-OFFSET_GRID.min())/(OFFSET_GRID.max()-OFFSET_GRID.min())
                baseline=left+(right-left)*frac
                sig=prof-baseline
                edge=np.concatenate((sig[OFFSET_GRID<=-PROFILE_BACKGROUND_EDGE_PIX],sig[OFFSET_GRID>=PROFILE_BACKGROUND_EDGE_PIX]))
                noise=1.4826*np.nanmedian(np.abs(edge-np.nanmedian(edge))) if edge.size else 0.0
                peak=float(np.nanmax(sig))
                snr=peak/max(float(noise),1e-12)
                signal=np.clip(sig,0.0,None)
                fwhm=line_fwhm(signal,OFFSET_GRID)
                peak_i=int(np.argmax(signal))
                core=(np.abs(OFFSET_GRID)<=3.0)
                denom=float(np.sum(signal[core]))
                centroid=float(np.sum(OFFSET_GRID[core]*signal[core])/denom) if denom>0 else None
                expected=GAUSS_FWHM*line["xwidth_sigma_pix"]
                blend_sep=nearest[j]
                is_isolated=blend_sep>=MIN_LINE_SEPARATION_PIX
                is_high=snr>=10.0
                good=(is_isolated and is_high and fwhm is not None and 0.6<=fwhm<=8.0)
                counts["valid_coordinates"]+=1
                coordinate_rows["y_one_based_row"]+=1
                if peak>0: extracted+=1; counts["profiles_with_signal"]+=1
                if is_isolated: isolated+=1; counts["isolated_lines"]+=1
                if is_high: high_snr+=1; counts["snr_ge_10"]+=1
                if good: included+=1; counts["profile_lines_included"]+=1

                dv_pix=C_KMS*line["pixel_A_per_pix"]/line["wave_A"]
                empirical_fwhm_kms=fwhm*dv_pix if fwhm is not None else None
                line_table_fwhm_kms=expected*dv_pix
                line_rows_out.append({
                    "upl_index":upl_index,"flux_file":flux_name,"wpol_file":wpol_name,"thar_file":thar_name,
                    "chip":chip,"wave_A":line["wave_A"],"x_table_1based":line["x"],
                    "y_table_1based":line["y"],"image_x0_zero_based":x0,"image_row_zero_based":row,
                    "detector_image_row_zero_based":line["row"],
                    "uvpopler_order_index_zero_based":line.get("uvpopler_order_index"),
                    "line_table_order_physical":line.get("order_id"),
                    "line_table_absolute_order":line.get("abs_order"),
                    "wpol_fabsord":first_order,"wpol_labsord":last_order,
                    "xwidth_sigma_pix":line["xwidth_sigma_pix"],"line_table_fwhm_pix":expected,
                    "empirical_fwhm_pix":fwhm,"empirical_fwhm_km_s":empirical_fwhm_kms,
                    "line_table_fwhm_km_s":line_table_fwhm_kms,
                    "empirical_resolving_power_R":C_KMS/empirical_fwhm_kms if empirical_fwhm_kms and empirical_fwhm_kms>0 else None,
                    "line_table_resolving_power_R":C_KMS/line_table_fwhm_kms if line_table_fwhm_kms>0 else None,
                    "empirical_to_line_table_fwhm_ratio":fwhm/expected if fwhm and expected>0 else None,
                    "profile_centroid_offset_pix":centroid,"nearest_line_separation_pix":blend_sep,
                    "background_subtracted_peak":peak,"edge_noise_mad_sigma":noise,"profile_snr":snr,
                    "isolated_5pix":is_isolated,"snr_ge_10":is_high,"used_for_kernel":good
                })

                if good:
                    velocity=OFFSET_GRID*dv_pix
                    area=float(np.trapz(signal,velocity))
                    if not math.isfinite(area) or area<=0: continue
                    norm=signal/area
                    sampled=np.interp(VELOCITY_GRID,velocity,norm,left=0.0,right=0.0)
                    sampled_area=float(np.trapz(sampled,VELOCITY_GRID))
                    if sampled_area<=0: continue
                    sampled=sampled/sampled_area
                    wave_bin=int(math.floor(line["wave_A"]/WAVE_BIN_A)*WAVE_BIN_A)
                    if line.get("uvpopler_order_index") is not None:
                        profile_groups[("input",flux_name,chip,-1,wave_bin)].append(sampled)
                        profile_groups[("order",flux_name,chip,line["uvpopler_order_index"],wave_bin)].append(sampled)
                    else:
                        counts["kernel_profiles_without_order_mapping"]+=1
            input_summaries.append({
                "upl_index":upl_index,"flux_file":flux_name,"wpol_file":wpol_name,"thar_file":thar_name,
                "chip":chip,"thar_image_shape":[nr,nc],"line_table_rows":len(table),
                "wpol_fabsord":first_order,"wpol_labsord":last_order,
                "uvpopler_order_count":n_orders,"order_direction":order_slope,
                "accepted_nlin_sol_select_lines":len(raw),"valid_coordinate_lines":valid,
                "profiles_with_positive_signal":extracted,"isolated_lines_5pix":isolated,
                "snr_ge_10":high_snr,"profiles_used_for_kernels":included,"status":"complete"
            })

    def write_csv(path,rows,fieldnames=None):
        if fieldnames is None: fieldnames=list(rows[0].keys()) if rows else []
        with path.open("w",newline="",encoding="utf-8") as f:
            w=csv.DictWriter(f,fieldnames=fieldnames,extrasaction="ignore")
            w.writeheader(); w.writerows(rows)

    kernel_rows=[]
    for key,profiles in sorted(profile_groups.items(),key=lambda x:str(x[0])):
        kind,input_name,chip,order_index,wbin=key
        arr=np.asarray(profiles,dtype=float)
        med=np.median(arr,axis=0)
        p16=np.percentile(arr,16,axis=0); p84=np.percentile(arr,84,axis=0)
        for k,v in enumerate(VELOCITY_GRID):
            kernel_rows.append({
                "kernel_type":kind,"input_file":input_name,"chip":chip,
                "order_index_zero_based":order_index,
                "wavelength_bin_min_A":wbin,"wavelength_bin_max_A":wbin+WAVE_BIN_A,
                "velocity_offset_km_s":float(v),"median_kernel_density_per_km_s":float(med[k]),
                "p16_kernel_density_per_km_s":float(p16[k]),"p84_kernel_density_per_km_s":float(p84[k]),
                "n_lines":len(profiles)
            })

    ratios=[r["empirical_to_line_table_fwhm_ratio"] for r in line_rows_out
            if r["used_for_kernel"] and r["empirical_to_line_table_fwhm_ratio"] is not None]
    centroid=[abs(r["profile_centroid_offset_pix"]) for r in line_rows_out
              if r["used_for_kernel"] and r["profile_centroid_offset_pix"] is not None]
    out_lines=OUT/"per_line_empirical_profile_diagnostics.csv"
    out_kernels=OUT/"empirical_velocity_kernels.csv"
    out_inputs=OUT/"per_input_profile_extraction_summary.csv"
    write_csv(out_lines,line_rows_out)
    write_csv(out_kernels,kernel_rows)
    write_csv(out_inputs,input_summaries)
    def chip_width_stats(chip_name):
        selected=[r for r in line_rows_out if r.get("chip")==chip_name and r.get("used_for_kernel")
                  and r.get("empirical_to_line_table_fwhm_ratio") is not None]
        vals=np.asarray([r["empirical_to_line_table_fwhm_ratio"] for r in selected],dtype=float)
        offs=np.asarray([abs(r["profile_centroid_offset_pix"]) for r in selected
                         if r.get("profile_centroid_offset_pix") is not None],dtype=float)
        return {
            "n":int(vals.size),
            "median_empirical_over_line_table_fwhm":float(np.median(vals)) if vals.size else None,
            "p16":float(np.percentile(vals,16)) if vals.size else None,
            "p84":float(np.percentile(vals,84)) if vals.size else None,
            "within_20_percent_fraction":float(np.mean((vals>=0.8)&(vals<=1.2))) if vals.size else None,
            "median_abs_centroid_offset_pix":float(np.median(offs)) if offs.size else None
        }
    ratio_stats={
        "n":len(ratios),
        "median_empirical_over_line_table_fwhm":float(np.median(ratios)) if ratios else None,
        "p16":float(np.percentile(ratios,16)) if ratios else None,
        "p84":float(np.percentile(ratios,84)) if ratios else None,
        "within_20_percent_fraction":float(np.mean((np.asarray(ratios)>=0.8)&(np.asarray(ratios)<=1.2))) if ratios else None,
        "median_abs_centroid_offset_pix":float(np.median(centroid)) if centroid else None,
        "by_chip":{chip:chip_width_stats(chip) for chip in sorted({r.get("chip","") for r in line_rows_out})}
    }
    report={
        "status":"complete","target":TARGET,"source_upl":str(upl.relative_to(ROOT)),
        "upl_input_count":len(inputs),"upl_settings":upl_settings,
        "coordinate_convention":{
            "x_column":"X - 1",
            "detector_image_row":"Y - 1; used only to sample the ThAr image profile",
            "uvpopler_order_index":"(round(ORDER) - FABSORD) * sign(LABSORD - FABSORD)",
            "basis":"The run-3 probe validated X/Y for ThAr image sampling. The physical ORDER field is mapped to UVES_popler's zero-based order index using the same FABSORD/LABSORD convention as UVES_r2Dspec.c; detector Y is not an order-index key."
        },
        "counts":dict(counts),
        "profile_width_validation":ratio_stats,
        "profile_selection":{"nlin_sol":1,"select":1,"nearest_line_separation_min_pix":MIN_LINE_SEPARATION_PIX,
            "profile_snr_min":10.0,"empirical_fwhm_range_pix":[0.6,8.0],\n            "profile_radius_pix":PROFILE_RADIUS_PIX,\n            "background_edge_begin_pix":PROFILE_BACKGROUND_EDGE_PIX,
            "wavelength_bin_width_A":WAVE_BIN_A,"velocity_grid_km_s":[float(VELOCITY_GRID[0]),float(VELOCITY_GRID[-1]),float(VELOCITY_GRID[1]-VELOCITY_GRID[0])]},
        "input_products":input_summaries,
        "kernel_files":{"per_line_diagnostics":str(out_lines.relative_to(ROOT)),
            "velocity_kernels":str(out_kernels.relative_to(ROOT)),
            "per_input_summary":str(out_inputs.relative_to(ROOT))},
        "scientific_limits":[
            "The extracted profiles are empirical ThAr calibration-line shapes from the archived extracted arc products, not automatically the science-object LSF under different slit illumination.",
            "The WPol XWidth comparison validates pixel mapping and profile extraction but does not prove that line blends, saturation, or calibration illumination are negligible for all lines.",
            "The per-input velocity kernels are not yet the final coadd LSF. A wavelength-dependent contribution mixture must use the actual UPL input mapping, UVES_popler redispersion overlap, inverse-variance weights and sigma-clipping decisions.",
            "The pooled chip kernels are reference summaries only; they must not be substituted for the final coadd kernel."
        ]
    }
    (OUT/"empirical_lsf_profile_extraction_summary.json").write_text(json.dumps(report,indent=2,allow_nan=False),encoding="utf-8")
    print("EMPIRICAL_LSF_PROFILE_EXTRACTION="+json.dumps({
        "status":report["status"],"upl_inputs":len(inputs),"counts":dict(counts),
        "profile_width_validation":ratio_stats,
        "input_summaries":input_summaries,
        "kernel_group_count":len(profile_groups),"kernel_row_count":len(kernel_rows),
        "outputs":report["kernel_files"]
    },allow_nan=False),flush=True)
    return 0

if __name__=="__main__":
    raise SystemExit(main())
