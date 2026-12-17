#!/usr/bin/env python3
"""Probe whether archived UVES ThAr products retain pixel-level line profiles.

This is an evidence-gathering step only. It does not claim an effective coadd LSF.
It resolves the 84 UPL inputs to archived WPol/FITS products, inspects image axes,
and tests the line-table X/Order coordinates against the corresponding ThAr image.
"""
from __future__ import annotations
import csv, json, re
from pathlib import Path
from typing import Any
import numpy as np
from astropy.io import fits

ROOT = Path.cwd()
TARGET = "J003023-181956"
OUT = ROOT / "uves_empirical_lsf_probe"
OUT.mkdir(parents=True, exist_ok=True)

def text(v: Any) -> str:
    if v is None: return ""
    return str(v.decode("ascii", "replace") if isinstance(v, bytes) else v).strip()

def safe_float(v: Any):
    try:
        x = float(v)
        return x if np.isfinite(x) else None
    except Exception:
        return None

def parse_upl(path: Path):
    general, records = {}, {}
    for raw in path.read_text(encoding="utf-8", errors="replace").splitlines():
        line = raw.strip()
        m = re.match(r"^([A-Za-z0-9_]+)\s*=\s*(.*?)\s*$", line)
        if not m: continue
        key, value = m.groups()
        idx = re.match(r"^(\d{3})_(PATH|FLUX|ERRO|WPOL|VSHT|DTRT)$", key)
        if idx:
            records.setdefault(idx.group(1), {})[idx.group(2)] = value
        else:
            general[key] = value
    return general, records

def locate(root: Path, filename: str):
    if not filename: return None
    matches = sorted(root.rglob(Path(filename).name))
    return matches[0] if matches else None

def hdu_summary(path: Path):
    out = {"path": str(path.relative_to(ROOT)), "exists": path.exists()}
    if not path.exists(): return out
    with fits.open(path, memmap=False, ignore_missing_end=True) as hdul:
        out["hdus"] = []
        for i, h in enumerate(hdul):
            arr = h.data
            cols = list(getattr(getattr(arr, "dtype", None), "names", []) or [])
            out["hdus"].append({
                "index": i, "name": str(h.header.get("EXTNAME", h.name)),
                "shape": list(arr.shape) if arr is not None and hasattr(arr, "shape") else None,
                "dtype": str(getattr(arr, "dtype", "")),
                "columns": cols,
                "category": text(h.header.get("HIERARCH ESO PRO CATG", "")),
                "date_obs": text(h.header.get("DATE-OBS", "")),
                "arcfile": text(h.header.get("ARCFILE", "")),
                "raw1": text(h.header.get("HIERARCH ESO PRO REC1 RAW1 NAME", "")),
            })
    return out

def main():
    upls = list(ROOT.rglob(f"{TARGET}.upl"))
    if not upls:
        raise FileNotFoundError("Could not locate final J003023-181956.upl in downloaded archive")
    upl = sorted(upls, key=lambda p: ("final-spectrum" not in str(p).lower(), len(str(p))))[0]
    general, inputs = parse_upl(upl)
    # Restrict lookups to the target's reduction tree, not the coadd bundle.
    target_roots = [p for p in (ROOT / "reduction_extract" / TARGET).glob("*") if p.is_dir()]
    reduction_root = next((p for p in target_roots if p.name == TARGET), None)
    if reduction_root is None:
        reduction_root = ROOT / "reduction_extract" / TARGET

    rows, samples, problems = [], [], []
    for idx, rec in sorted(inputs.items()):
        flux = locate(reduction_root, rec.get("FLUX", ""))
        erro = locate(reduction_root, rec.get("ERRO", ""))
        wpol = locate(reduction_root, rec.get("WPOL", ""))
        base = Path(rec.get("WPOL", "")).name
        stem = base[len("wpol_"):] if base.startswith("wpol_") else ""
        chip = stem.rsplit("_", 1)[-1].replace(".fits", "").upper()
        thar_name = f"thar_{stem}" if stem else ""
        thar = locate(reduction_root, thar_name)
        flux_summary = hdu_summary(flux) if flux else {"exists": False}
        error_summary = hdu_summary(erro) if erro else {"exists": False}
        thar_summary = hdu_summary(thar) if thar else {"exists": False}
        line_rows = []
        line_hdu_index = None
        if wpol and thar:
            with fits.open(wpol, memmap=False, ignore_missing_end=True) as wh:
                for hi, h in enumerate(wh):
                    names = list(getattr(getattr(h.data, "dtype", None), "names", []) or [])
                    upper = {n.upper(): n for n in names}
                    if {"X", "WAVEC", "NLINSOL"}.issubset(upper):
                        line_hdu_index = hi
                        tab = h.data
                        for row in tab:
                            line_rows.append({
                                "x": safe_float(row[upper["X"]]),
                                "y": safe_float(row[upper["Y"]]) if "Y" in upper else None,
                                "order": safe_float(row[upper["ORDER"]]) if "ORDER" in upper else None,
                                "absorder": safe_float(row[upper["ABSORDER"]]) if "ABSORDER" in upper else None,
                                "wave_A": safe_float(row[upper["WAVEC"]]),
                                "xwidth_sigma_pix": safe_float(row[upper["XWIDTH"]]) if "XWIDTH" in upper else None,
                                "pixel_A_per_pix": safe_float(row[upper["PIXEL"]]) if "PIXEL" in upper else None,
                                "nlin_sol": int(row[upper["NLINSOL"]]) if "NLINSOL" in upper else 0,
                                "select": int(row[upper["SELECT"]]) if "SELECT" in upper else 0,
                            })
                        break
        accepted = [r for r in line_rows if r["nlin_sol"] == 1 and r["x"] is not None and r["wave_A"] is not None]
        image_shape = None
        if thar and accepted:
            with fits.open(thar, memmap=False, ignore_missing_end=True) as th:
                img = np.asarray(th[0].data, dtype=float) if th[0].data is not None else None
                if img is not None:
                    image_shape = list(img.shape)
                    if img.ndim == 2:
                        nr, nc = img.shape
                        for line in accepted[:12]:
                            x = int(round(line["x"]))
                            o = line["order"]
                            options = []
                            for axis_name, order_val in (
                                ("order", o),
                                ("order-1", o - 1 if o is not None else None),
                                ("absorder", line["absorder"]),
                                ("y-zero-based", line["y"]),
                                ("y-one-based", line["y"] - 1 if line["y"] is not None else None),
                            ):
                                if order_val is None: continue
                                ri = int(round(order_val))
                                if 0 <= ri < nr and 0 <= x < nc:
                                    lo, hi = max(0, x - 8), min(nc, x + 9)
                                    vec = img[ri, lo:hi]
                                    vals = np.asarray(vec, dtype=float)
                                    edge = np.concatenate((vals[:3], vals[-3:])) if vals.size >= 6 else vals
                                    background = float(np.nanmedian(edge)) if vals.size else 0.0
                                    signal = np.clip(vals - background, 0.0, None)
                                    peak = float(np.nanmax(signal)) if signal.size else 0.0
                                    half = peak / 2.0
                                    above = np.flatnonzero(signal >= half) if peak > 0 else np.asarray([], dtype=int)
                                    fwhm_pix = float(above[-1] - above[0] + 1) if above.size else None
                                    options.append({
                                        "row_mapping": axis_name, "row": ri, "x": x,
                                        "x_window_start": lo, "profile": [safe_float(v) for v in vals],
                                        "background_edge_median": safe_float(background),
                                        "background_subtracted_peak": safe_float(peak),
                                        "background_subtracted_sum": safe_float(np.sum(signal)),
                                        "sampled_fwhm_pixels_integer": fwhm_pix,
                                        "line_center_value": safe_float(img[ri,x]),
                                    })
                            samples.append({
                                "upl_index": idx, "wpol": wpol.name, "thar": thar.name,
                                "chip_suffix": chip, "wpol_line_hdu": line_hdu_index,
                                "line": line, "candidate_image_samples": options
                            })
        arc_date = ""
        if thar:
            with fits.open(thar,memmap=False,ignore_missing_end=True) as th:
                for h in th:
                    if h.header.get("DATE-OBS"):
                        arc_date = text(h.header.get("DATE-OBS")); break
        rows.append({
            "upl_index": idx,
            "upl_path": rec.get("PATH",""),
            "flux_name": rec.get("FLUX",""), "error_name": rec.get("ERRO",""), "wpol_name": rec.get("WPOL",""),
            "flux_found": bool(flux), "error_found": bool(erro), "wpol_found": bool(wpol), "thar_found": bool(thar),
            "thar_name": thar.name if thar else "", "thar_date_obs": arc_date,
            "line_hdu_index": line_hdu_index, "line_table_rows": len(line_rows),
            "accepted_nlin_sol_lines": len(accepted), "thar_primary_image_shape": image_shape,
            "flux_hdus": flux_summary.get("hdus", []),
            "error_hdus": error_summary.get("hdus", []),
            "thar_hdus": thar_summary.get("hdus", []),
        })
        if not all([flux, erro, wpol, thar]):
            problems.append({"upl_index":idx,"missing":[k for k,v in [("flux",flux),("error",erro),("wpol",wpol),("thar",thar)] if not v]})

    fields = ["upl_index","flux_name","error_name","wpol_name","flux_found","error_found","wpol_found","thar_found","thar_name","thar_date_obs","line_hdu_index","line_table_rows","accepted_nlin_sol_lines","thar_primary_image_shape"]
    with (OUT/"upl_input_product_map.csv").open("w",newline="",encoding="utf-8") as f:
        w=csv.DictWriter(f,fieldnames=fields); w.writeheader()
        for r in rows: w.writerow({k:r.get(k) for k in fields})
    report = {
        "status":"complete", "target":TARGET, "upl_path":str(upl.relative_to(ROOT)),
        "upl_general_settings":general, "upl_inputs":len(inputs),
        "counts":{
            "flux_found":sum(r["flux_found"] for r in rows),
            "error_found":sum(r["error_found"] for r in rows),
            "wpol_found":sum(r["wpol_found"] for r in rows),
            "thar_found":sum(r["thar_found"] for r in rows),
            "accepted_line_table_rows":sum(r["accepted_nlin_sol_lines"] for r in rows),
        },
        "missing_products":problems,
        "input_products":rows,
        "sampled_line_pixel_profiles":samples,
        "interpretation":"A ThAr primary-image array is a candidate source for empirical line profiles only if its image axes can be unambiguously mapped to the paired line table's X/Order coordinates. The sample pixel values are diagnostics, not a coadd LSF."
    }
    (OUT/"empirical_lsf_probe.json").write_text(json.dumps(report,indent=2,allow_nan=False),encoding="utf-8")
    print(json.dumps({"status":report["status"],"upl_inputs":len(inputs),"counts":report["counts"],
                      "missing_products":problems[:20],"sample_profiles":samples[:8]},indent=2),flush=True)

if __name__ == "__main__":
    main()
