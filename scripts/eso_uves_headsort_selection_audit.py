#!/usr/bin/env python3
"""Audit one SQUAD science exposure using the original UVES_headsort WAVE rules."""
from __future__ import annotations
import csv, datetime as dt, gzip, io, json, math, re, subprocess, time, urllib.parse, urllib.request
from pathlib import Path
from astropy.io import fits

ROOT=Path.cwd()
OUT=ROOT/"uves_headsort_audit"
RAW=OUT/"raw"
REPORTS=OUT/"reports"
RAW.mkdir(parents=True,exist_ok=True); REPORTS.mkdir(parents=True,exist_ok=True)
SCIENCE="UVES.2011-11-04T00:36:20.079"
CALSELECTOR_ARC="UVES.2011-11-04T12:33:55.276"
TAP="https://archive.eso.org/tap_obs/sync"
HOURS_BEFORE=12.0; HOURS_AFTER=12.0
ATTACHED_BEFORE=2.0; ATTACHED_AFTER=4.0
EARLY_AFTER=0.2*ATTACHED_AFTER

def emit(message):
    print(message, flush=True)

def tap(sql):
    params={"REQUEST":"doQuery","LANG":"ADQL","FORMAT":"text/csv","QUERY":sql}
    url=TAP+"?"+urllib.parse.urlencode(params)
    req=urllib.request.Request(url,headers={"User-Agent":"UVES-SQUAD-headsort-audit/1.0"})
    with urllib.request.urlopen(req,timeout=180) as r:
        body=r.read().decode("utf-8-sig",errors="replace")
    if body.lstrip().startswith("<"): raise RuntimeError("TAP did not return CSV: "+body[:500])
    return list(csv.DictReader(io.StringIO(body)))

def download(url,path):
    req=urllib.request.Request(url,headers={"User-Agent":"UVES-SQUAD-headsort-audit/1.0"})
    last=None
    for attempt in range(4):
        try:
            with urllib.request.urlopen(req,timeout=240) as r: data=r.read()
            if data.startswith(b"SIMPLE  "): raw=data
            elif data.startswith(b"\x1f\x8b"):
                raw=gzip.decompress(data)
            elif data.startswith(b"\x1f\x9d"):
                p=subprocess.run(["gzip","-dc"],input=data,stdout=subprocess.PIPE,stderr=subprocess.PIPE)
                if p.returncode: raise RuntimeError(p.stderr.decode(errors="replace"))
                raw=p.stdout
            else: raise RuntimeError(f"Unexpected payload prefix={data[:24]!r}, bytes={len(data)}")
            if not raw.startswith(b"SIMPLE  "): raise RuntimeError("decompressed payload is not FITS")
            path.write_bytes(raw); return
        except Exception as e:
            last=repr(e); time.sleep(2*(attempt+1))
    raise RuntimeError(f"Unable to download {url}: {last}")

def val(hdus,key,default=None):
    for h in hdus:
        v=h.header.get(key)
        if v is not None: return v
    return default

def read_header(path,dp_id):
    with fits.open(path,memmap=False,ignore_missing_end=True) as hdus:
        get=lambda k,d=None:val(hdus,k,d)
        ins_path=str(get("HIERARCH ESO INS PATH","")).upper()
        ins_mode=str(get("HIERARCH ESO INS MODE","")).upper()
        if "RED" in ins_path:
            arm="red"; wl=get("HIERARCH ESO INS GRAT2 WLEN"); enc=get("HIERARCH ESO INS GRAT2 ENC"); slit=get("HIERARCH ESO INS SLIT3 WID")
        elif "BLUE" in ins_path:
            arm="blue"; wl=get("HIERARCH ESO INS GRAT1 WLEN"); enc=get("HIERARCH ESO INS GRAT1 ENC"); slit=get("HIERARCH ESO INS SLIT2 WID")
        else:
            arm="unknown"; wl=enc=slit=None
        cwl=None if wl is None else int(math.floor(float(wl)+0.5))
        if arm=="blue" and cwl is not None: cwl=min(499,cwl)
        if arm=="red" and cwl is not None: cwl=max(500,cwl)
        mode="dic" if "DIC" in ins_mode else ("blue" if "BLUE" in ins_mode else ("red" if "RED" in ins_mode else ins_mode.lower()))
        mjd=get("MJD-OBS"); exptime=get("EXPTIME")
        rd=get("HIERARCH ESO DET EXP RDTTIME",0) or 0
        xf=get("HIERARCH ESO DET EXP XFERTIM",0) or 0
        end=None if mjd is None or exptime is None else float(mjd)+(float(exptime)+max(float(rd),float(xf)))/86400
        return {
            "dp_id":dp_id,"path":str(path.relative_to(ROOT)),
            "dpr_type":str(get("HIERARCH ESO DPR TYPE","")),
            "dpr_catg":str(get("HIERARCH ESO DPR CATG","")),
            "origfile":str(get("ORIGFILE","")),"arcfile":str(get("ARCFILE","")),
            "mjd_start":None if mjd is None else float(mjd),"mjd_end":end,
            "arm":arm,"cwl_nm":cwl,"mode":mode,"mode_raw":ins_mode,
            "binx":get("HIERARCH ESO DET WIN1 BINX"),"biny":get("HIERARCH ESO DET WIN1 BINY"),
            "slit_width":None if slit is None else float(slit),
            "encoder":None if enc is None else int(enc),
            "grating_wavelength_nm":None if wl is None else float(wl),
            "ins_path":ins_path,
            "chip1_name":str(get("HIERARCH ESO DET CHIP1 NAME",""))
        }

def distance_seconds(sc,c):
    s0,s1=sc["mjd_start"],sc["mjd_end"]
    c0,c1=c["mjd_start"],c["mjd_end"] or c["mjd_start"]
    if c1<s0:return (s0-c1)*86400
    if c0>s1:return (c0-s1)*86400
    return abs((0.5*(s0+s1)-0.5*(c0+c1))*86400)

def same_setup(sc,c):
    if sc["cwl_nm"] is None or sc["slit_width"] is None: return False
    return (sc["arm"]==c["arm"] and sc["cwl_nm"]==c["cwl_nm"]
        and sc["mode"]==c["mode"] and sc["binx"]==c["binx"] and sc["biny"]==c["biny"]
        and c["slit_width"] is not None and abs(sc["slit_width"]-c["slit_width"])<=1e-8)

def main():
    moment=dt.datetime.fromisoformat(SCIENCE.split("UVES.",1)[1])
    start=(moment-dt.timedelta(hours=HOURS_BEFORE)).strftime("%Y-%m-%dT%H:%M:%S")
    end=(moment+dt.timedelta(hours=HOURS_AFTER)).strftime("%Y-%m-%dT%H:%M:%S")
    sql=("SELECT dp_id,dp_cat,dp_type,date_obs,mjd_obs,origfile,access_url FROM dbo.raw "
         "WHERE instrument='UVES' AND dp_cat='CALIB' AND dp_type LIKE '%WAVE%' "
         f"AND date_obs >= '{start}' AND date_obs <= '{end}' ORDER BY date_obs")
    tap_rows=tap(sql)
    cand=[]; failures=[]
    for row in tap_rows:
        dp=row["dp_id"]; path=RAW/(re.sub(r"[^A-Za-z0-9_.-]+","_",dp)+".fits")
        try:
            if not path.exists(): download(row["access_url"],path)
            h=read_header(path,dp)
            h.update({"tap_date_obs":row.get("date_obs"),"tap_dp_type":row.get("dp_type"),"tap_origfile":row.get("origfile"),"access_url":row.get("access_url")})
            cand.append(h)
        except Exception as e: failures.append({"dp_id":dp,"error":repr(e)})
    sci_path=RAW/(re.sub(r"[^A-Za-z0-9_.-]+","_",SCIENCE)+".fits")
    if not sci_path.exists():download("https://dataportal.eso.org/dataPortal/file/"+SCIENCE,sci_path)
    sc=read_header(sci_path,SCIENCE)
    if sc["mjd_start"] is None or sc["mjd_end"] is None: raise RuntimeError("Science FITS lacks MJD-OBS/EXPTIME")
    eligible=[]
    for c in cand:
        if c["mjd_start"] is None or not same_setup(sc,c):continue
        c["distance_seconds"]=distance_seconds(sc,c)
        c["same_encoder"]=sc["encoder"] is not None and c["encoder"]==sc["encoder"]
        c["in_attached_window"]=(
            (c["mjd_end"] is not None and c["mjd_end"]<sc["mjd_start"] and c["distance_seconds"]<ATTACHED_BEFORE*3600)
            or (sc["mjd_end"]<c["mjd_start"] and c["distance_seconds"]<ATTACHED_AFTER*3600))
        c["preferred_early_after"]=(
            sc["mjd_end"]<c["mjd_start"] and c["distance_seconds"]<EARLY_AFTER*3600 and c["same_encoder"])
        eligible.append(c)
    eligible.sort(key=lambda x:x["distance_seconds"])
    early=[x for x in eligible if x["preferred_early_after"]]
    attached=[x for x in eligible if x["in_attached_window"] and x["same_encoder"]]
    if early:selected=early[0];basis="same encoder after science within first 20% of forward attached window"
    elif attached:selected=attached[0];basis="nearest same-encoder candidate in 2h-back/4h-forward attached window"
    elif eligible:selected=eligible[0];basis="nearest exact-setup candidate in full 12h window"
    else:selected=None;basis="no exact-setup WAVE candidate"
    report={
        "status":"complete","science_dp_id":SCIENCE,"science_header":sc,
        "tap_query":sql,"tap_candidate_count":len(tap_rows),"downloaded_candidate_count":len(cand),
        "download_errors":failures,"exact_setup_candidate_count":len(eligible),
        "selection_windows_hours":{"full":{"before":12,"after":12},"attached":{"before":2,"after":4}},
        "early_attached_preference_hours":EARLY_AFTER,
        "candidates":eligible,"all_candidate_headers":cand,
        "headsort_selected":selected,"selection_basis":basis,
        "calselector_arc_dp_id":CALSELECTOR_ARC,
        "calselector_arc_in_exact_setup_candidates":any(x["dp_id"]==CALSELECTOR_ARC for x in eligible),
        "calselector_arc_selected_by_headsort":bool(selected and selected["dp_id"]==CALSELECTOR_ARC),
        "source_code":"https://github.com/MTMurphy77/UVES_headsort",
        "limitations":[
            "Reproduces the public default UVES_headsort selection logic for one exposure, not a full execution of the original C binary.",
            "The original SQUAD UPL and reduction tar must be checked for non-default calibration window options or saved reduction SOF/list outputs.",
            "Identifying the raw ThAr frame does not itself identify its exact processed LINE_TABLE product or final coadd LSF."
        ]
    }
    (REPORTS/"uves_headsort_selection_audit.json").write_text(json.dumps(report,indent=2),encoding="utf-8")
    with (REPORTS/"uves_headsort_candidates.csv").open("w",newline="",encoding="utf-8") as f:
        fields=["dp_id","tap_origfile","arm","cwl_nm","mode","binx","biny","slit_width","encoder","distance_seconds","same_encoder","in_attached_window","preferred_early_after"]
        w=csv.DictWriter(f,fieldnames=fields);w.writeheader()
        for c in eligible:w.writerow({
            "dp_id":c["dp_id"],"tap_origfile":c.get("tap_origfile"),"arm":c["arm"],"cwl_nm":c["cwl_nm"],
            "mode":c["mode"],"binx":c["binx"],"biny":c["biny"],"slit_width":c["slit_width"],
            "encoder":c["encoder"],"distance_seconds":c["distance_seconds"],"same_encoder":c["same_encoder"],
            "in_attached_window":c["in_attached_window"],"preferred_early_after":c["preferred_early_after"]})
    emit(json.dumps({
        "science_dp_id":SCIENCE,"science_setup":{k:sc.get(k) for k in ("arm","cwl_nm","mode","binx","biny","slit_width","encoder")},
        "tap_wave_candidates":len(tap_rows),"downloaded":len(cand),"download_errors":failures,
        "exact_setup_candidates":[{k:x.get(k) for k in ("dp_id","tap_origfile","distance_seconds","same_encoder","in_attached_window","preferred_early_after")} for x in eligible],
        "headsort_selected":None if selected is None else {k:selected.get(k) for k in ("dp_id","distance_seconds","same_encoder","in_attached_window")},
        "selection_basis":basis,"calselector_arc_selected_by_headsort":report["calselector_arc_selected_by_headsort"]
    },indent=2),flush=True)

if __name__=="__main__":main()
