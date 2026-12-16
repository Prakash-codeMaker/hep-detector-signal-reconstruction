#!/usr/bin/env python3
"""Retrieve ESO-matched UVES LINE_TABLE products and estimate wavelength-dependent Gaussian-core widths."""
from __future__ import annotations
import csv, io, json, math, re, time
from pathlib import Path
from typing import Any

import numpy as np
import requests
from astropy.io import fits
from astropy.io.votable import parse as parse_votable

TAP_URL = "https://archive.eso.org/tap_obs/sync"
CALSELECTOR_URL = "https://archive.eso.org/calselector/v1/associations"
ROOT = Path.cwd()
RAW_DIR = ROOT / "uves_lsf_calibration/downloads"
OUT = ROOT / "uves_lsf_calibration/results"
RAW_DIR.mkdir(parents=True, exist_ok=True)
OUT.mkdir(parents=True, exist_ok=True)
C_KMS = 299792.458
FWHM_PER_SIGMA = 2.354820045

TARGETS = [
    {"target":"J000149-015939","science_dp_id":"ADP.2019-03-12T05:26:43.817","mjd_obs":51837.99889170006},
    {"target":"J003023-181956","science_dp_id":"ADP.2019-03-12T05:26:43.868","mjd_obs":52945.00011064019},
    {"target":"J010516-184642","science_dp_id":"ADP.2019-03-12T05:26:43.955","mjd_obs":52183.1697190199},
]
S = requests.Session()
S.headers.update({"User-Agent":"SQUAD-UVES-LSF-calibration-audit/1.0 (reproducible research)"})


def tap_csv(query: str) -> list[dict[str,str]]:
    r = S.get(TAP_URL, params={"REQUEST":"doQuery","LANG":"ADQL","FORMAT":"csv","QUERY":query}, timeout=120)
    if not r.ok:
        raise RuntimeError(f"ESO TAP HTTP {r.status_code}: {r.text[:1200]}")
    body = r.text
    if body.lstrip().startswith("<"):
        raise RuntimeError("ESO TAP returned XML instead of CSV: " + body[:1000])
    return list(csv.DictReader(io.StringIO(body)))


def get_schema() -> dict[str,str]:
    # ESO's public CalSelector example queries dbo.raw directly. Discover its
    # field names from a one-row query rather than assuming TAP_SCHEMA layout.
    rows = tap_csv("SELECT TOP 1 * FROM dbo.raw")
    if not rows:
        raise RuntimeError("SELECT TOP 1 * FROM dbo.raw returned no metadata row")
    cols = {}
    for key in rows[0].keys():
        name = (key or "").strip().lower()
        if name:
            cols[name] = "double" if name in ("mjd_obs", "mjd") else ""
    if not cols:
        raise RuntimeError("Could not discover dbo.raw column names")
    return cols


def pick(cols: dict[str,str], *names: str) -> str | None:
    return next((n for n in names if n in cols), None)


def numeric(dtype: str) -> bool:
    return any(x in (dtype or "").lower() for x in ("int","float","double","real","decimal","numeric"))


def raw_frames(target: dict[str,Any], cols: dict[str,str]) -> list[dict[str,str]]:
    dp = pick(cols,"dp_id")
    cat = pick(cols,"dp_cat","dp_category")
    ins = pick(cols,"instrument","ins_id","instrument_id")
    obj = pick(cols,"object","target","target_name","targ_name")
    mjd = pick(cols,"mjd_obs","mjd")
    if not all([dp,cat,ins,obj]):
        raise RuntimeError(f"Required columns unavailable: dp={dp}, cat={cat}, instrument={ins}, object={obj}; columns={sorted(cols)}")
    # ESO's TAP ADQL parser rejects LOWER(); UVES and SQUAD target IDs are
    # stored in uppercase in the archive metadata.
    terms = [f"{cat}='SCIENCE'", f"{ins}='UVES'",
             f"{obj} LIKE '%{target['target']}%'"]
    if mjd and numeric(cols[mjd]):
        x = float(target["mjd_obs"])
        terms.append(f"{mjd} BETWEEN {x-45:.6f} AND {x+45:.6f}")
    fields = [dp,cat,ins,obj]
    optional = ["mjd_obs","date_obs","dpr_catg","dpr_type","dpr_tech","ins_mode",
                "ins_wlen","ins_slit1_name","ins_slit1_wid","ins_binx","ins_biny",
                "prog_id","tpl_start","exp_time","ra","dec","release_date"]
    fields += [c for c in optional if c in cols and c not in fields]
    rows = tap_csv("SELECT TOP 250 " + ", ".join(fields) + " FROM dbo.raw WHERE " + " AND ".join(terms))
    def distance(r):
        try: return abs(float(r.get(mjd) or target["mjd_obs"]) - float(target["mjd_obs"]))
        except Exception: return 1e9
    rows.sort(key=distance)
    return rows


def votable_table(content: bytes):
    return parse_votable(io.BytesIO(content)).get_first_table().to_table(use_names_over_ids=True)


def txt(x: Any) -> str:
    if x is None: return ""
    if isinstance(x,bytes): return x.decode("utf-8","replace").strip()
    return str(x).strip()


def associate(dp_id: str):
    r = S.get(CALSELECTOR_URL, params={"dp_id":dp_id,"mode":"raw2master","responseformat":"votable"}, timeout=120)
    r.raise_for_status()
    table = votable_table(r.content)
    rows = [{k:txt(row[k]) for k in table.colnames} for row in table]
    current = next((x for x in rows if x.get("semantics")=="#this"),{})
    return current, [x for x in rows if x.get("semantics")=="#calibration"]


def filename(s: str) -> str:
    return re.sub(r"[^A-Za-z0-9_.-]+","_",s).strip("_") + ".fits"


def download(url: str, name: str) -> Path:
    p = RAW_DIR / name
    if p.exists() and p.stat().st_size > 1000: return p
    r = S.get(url,stream=True,timeout=(30,180))
    r.raise_for_status()
    total = 0
    with p.open("wb") as f:
        for chunk in r.iter_content(1024*1024):
            if not chunk: continue
            total += len(chunk)
            if total > 500*1024*1024: raise RuntimeError("Calibration file exceeded 500 MB cap")
            f.write(chunk)
    if p.stat().st_size < 1000: raise RuntimeError("Downloaded calibration is unexpectedly small")
    return p


def widths_from_linetable(path: Path, metadata: dict[str,Any]) -> list[dict[str,Any]]:
    out = []
    with fits.open(path,memmap=True) as hdus:
        ph = hdus[0].header
        procat = ph.get("HIERARCH ESO PRO CATG",ph.get("PRODCATG",""))
        arcfile = ph.get("ARCFILE","")
        origfile = ph.get("ORIGFILE","")
        for hi,hdu in enumerate(hdus):
            data = getattr(hdu,"data",None)
            names = getattr(data,"names",None)
            if not names: continue
            cm = {str(n).lower():str(n) for n in names}
            if not all(k in cm for k in ("xwidth","wavec","pixel")): continue
            def col(name,default):
                return np.asarray(data[cm[name]]) if name in cm else np.full(len(data),default)
            xw = np.asarray(col("xwidth",np.nan),float).ravel()
            wave = np.asarray(col("wavec",np.nan),float).ravel()
            pix = np.asarray(col("pixel",np.nan),float).ravel()
            sel = np.asarray(col("select",1)).ravel()
            nls = np.asarray(col("nlinsol",1)).ravel()
            order = np.asarray(col("order",-1)).ravel()
            ident = np.asarray(col("ident",np.nan)).ravel()
            residual = np.asarray(col("residual_pix",np.nan)).ravel()
            good = np.isfinite(xw)&(xw>0)&np.isfinite(wave)&(wave>0)&np.isfinite(pix)&(pix>0)
            good &= np.asarray(sel,dtype=float)>0
            good &= np.asarray(nls,dtype=float)>0
            for i in np.flatnonzero(good):
                fwhm_a = FWHM_PER_SIGMA*xw[i]*pix[i]
                out.append({
                    **metadata, "file_name":path.name, "pro_catg":txt(procat),
                    "arcfile":txt(arcfile), "origfile":txt(origfile),
                    "hdu_index":hi, "extension":str(hdu.name), "line_index":int(i),
                    "order":txt(order[i]), "wave_A":float(wave[i]), "sigma_pix":float(xw[i]),
                    "dispersion_A_per_pix":float(pix[i]), "fwhm_A":float(fwhm_a),
                    "fwhm_km_s":float(C_KMS*fwhm_a/wave[i]),
                    "resolving_power_R":float(wave[i]/fwhm_a),
                    "ident_A":txt(ident[i]), "residual_pix":txt(residual[i]),
                })
    return out


def binned(lines: list[dict[str,Any]], step:float=300.0):
    if not lines: return []
    w=np.asarray([r["wave_A"] for r in lines],float)
    f=np.asarray([r["fwhm_A"] for r in lines],float)
    fv=np.asarray([r["fwhm_km_s"] for r in lines],float)
    rr=np.asarray([r["resolving_power_R"] for r in lines],float)
    lo=math.floor(w.min()/step)*step; hi=math.ceil(w.max()/step)*step
    edges=np.arange(lo,hi+step,step); out=[]
    for a,b in zip(edges[:-1],edges[1:]):
        m=(w>=a)&(w<b)
        if m.sum()<3: continue
        out.append({"wave_bin_low_A":float(a),"wave_bin_high_A":float(b),
            "n_lines":int(m.sum()),"median_fwhm_A":float(np.median(f[m])),
            "mad_fwhm_A":float(1.4826*np.median(np.abs(f[m]-np.median(f[m])))),
            "median_fwhm_km_s":float(np.median(fv[m])),
            "median_resolving_power_R":float(np.median(rr[m]))})
    return out


def write_csv(path:Path,rows:list[dict[str,Any]]):
    if not rows: path.write_text(""); return
    with path.open("w",newline="",encoding="utf-8") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)


def main():
    report={"title":"ESO UVES matched calibration line-width audit",
        "method":"ESO TAP raw-science discovery; CalSelector raw2master association; LINE_TABLE XWidth converted from sigma pixels to Gaussian-core FWHM using 2.354820045*XWidth*Pixel.",
        "targets":[],"associations":[],"errors":[],"caveats":[
            "This is a Gaussian-core width proxy from fitted ThAr line widths, not a full non-Gaussian LSF kernel.",
            "The raw science observations must be confirmed as contributors to each coadded SQUAD spectrum.",
            "Calibration matching/certification and detector arm, chip, slit, binning, wavelength setting, and date must be checked.",
            "Optimal extraction uses the object-window (WIN2) wavelength solution per ESO UVES documentation.",
            "Raw arc profiles must be inspected to quantify non-Gaussian wings, asymmetry, blends and sampling effects before claiming a full empirical LSF."
        ]}
    cols=get_schema()
    report["raw_table_schema"]=[{"column":k,"datatype":v} for k,v in sorted(cols.items())]
    print("ESO_RAW_SCHEMA="+json.dumps(report["raw_table_schema"]),flush=True)
    inventories=[]; all_lines=[]
    for target in TARGETS:
        td={"target":target["target"],"phase3_product":target["science_dp_id"],
            "phase3_mjd_obs":target["mjd_obs"],"raw_frames":[]}
        try:
            frames=raw_frames(target,cols)
            td["candidate_frame_count"]=len(frames)
            print(f"{target['target']}: {len(frames)} raw science candidates",flush=True)
        except Exception as e:
            report["errors"].append({"target":target["target"],"stage":"tap_query","error":repr(e)})
            report["targets"].append(td); continue
        for raw in frames[:12]:
            dp_id=txt(raw.get("dp_id"))
            if not dp_id: continue
            rd={"raw_science_dp_id":dp_id,**raw}
            try:
                this,calibs=associate(dp_id)
                desc=this.get("description","")
                linecal=[x for x in calibs if "LINE_TABLE" in x.get("eso_category","").upper()]
                rd.update({"association_description":desc,"calibration_count":len(calibs),
                    "line_table_count":len(linecal),"line_table_categories":sorted(set(x.get("eso_category","") for x in linecal))})
                td["raw_frames"].append(rd)
                report["associations"].append({"target":target["target"],"raw_science_dp_id":dp_id,
                    "description":desc,"calibration_categories":sorted(set(x.get("eso_category","") for x in calibs))})
                for cal in linecal:
                    cat=cal.get("eso_category","LINE_TABLE")
                    calid=cal.get("ID",cal.get("id",""))
                    fname=filename(f"{dp_id}_{cat}_{calid}")
                    item={"target":target["target"],"science_dp_id":target["science_dp_id"],
                        "raw_science_dp_id":dp_id,"calibration_dp_id":calid,"category":cat,
                        "description":cal.get("description",""),"file_name":fname,
                        "downloaded":False,"n_lines":0}
                    try:
                        path=download(cal["access_url"],fname)
                        meta={"target":target["target"],"science_dp_id":target["science_dp_id"],
                            "raw_science_dp_id":dp_id,"calibration_dp_id":calid,"category":cat,
                            "mjd_raw":raw.get("mjd_obs",""),"instrument_mode":raw.get("ins_mode","")}
                        lines=widths_from_linetable(path,meta)
                        item["downloaded"]=True; item["size_bytes"]=path.stat().st_size
                        item["n_lines"]=len(lines)
                        if lines:
                            item["wave_min_A"]=min(x["wave_A"] for x in lines)
                            item["wave_max_A"]=max(x["wave_A"] for x in lines)
                            item["median_fwhm_km_s"]=float(np.median([x["fwhm_km_s"] for x in lines]))
                            item["median_R"]=float(np.median([x["resolving_power_R"] for x in lines]))
                            all_lines.extend(lines)
                        else:
                            item["warning"]="No XWidth/WaveC/Pixel table found"
                    except Exception as e:
                        item["error"]=repr(e)
                        report["errors"].append({"target":target["target"],"raw_science_dp_id":dp_id,
                            "category":cat,"stage":"line_table_download_parse","error":repr(e)})
                    inventories.append(item)
                print(f"  {dp_id}: {len(calibs)} calibrations, {len(linecal)} line tables",flush=True)
                time.sleep(0.2)
            except Exception as e:
                rd["calselector_error"]=repr(e); td["raw_frames"].append(rd)
                report["errors"].append({"target":target["target"],"raw_science_dp_id":dp_id,
                    "stage":"calselector","error":repr(e)})
        report["targets"].append(td)
    bins=binned(all_lines)
    write_csv(OUT/"line_table_inventory.csv",inventories)
    write_csv(OUT/"individual_line_widths.csv",all_lines)
    write_csv(OUT/"binned_width_trend_300A.csv",bins)
    report["line_table_products"]=inventories
    report["line_measurement_count"]=len(all_lines)
    report["binned_width_trend_300A"]=bins
    report["overall_summary"]=None if not all_lines else {
        "n_lines":len(all_lines),"wave_min_A":min(x["wave_A"] for x in all_lines),
        "wave_max_A":max(x["wave_A"] for x in all_lines),
        "median_fwhm_km_s":float(np.median([x["fwhm_km_s"] for x in all_lines])),
        "median_R":float(np.median([x["resolving_power_R"] for x in all_lines]))}
    (OUT/"uves_lsf_calibration_report.json").write_text(json.dumps(report,indent=2,allow_nan=False))
    print("UVES_LSF_SUMMARY="+json.dumps({"targets":len(report["targets"]),
        "line_table_products":len(inventories),"measurements":len(all_lines),
        "overall":report["overall_summary"],"errors":report["errors"]}),flush=True)

if __name__=="__main__": main()
