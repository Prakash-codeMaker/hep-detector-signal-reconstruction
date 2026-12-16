#!/usr/bin/env python3
"""Resolve published SQUAD DLA sightlines to ESO Phase-3 spectral products."""
from __future__ import annotations
import csv, io, json, urllib.parse, urllib.request
from pathlib import Path

TARGETS = [
    {"name": "J000443-555044", "zem": 2.100, "zabs": 1.886, "logNHI": 20.40, "ref": 23},
    {"name": "J000815-095854", "zem": 1.955, "zabs": 1.768, "logNHI": 20.85, "ref": 20},
    {"name": "J001306+000431", "zem": 2.164, "zabs": 2.025, "logNHI": 20.95, "ref": 20},
    {"name": "J004216-333754", "zem": 2.480, "zabs": 2.224, "logNHI": 20.60, "ref": 20},
    {"name": "J004508-291432", "zem": 2.388, "zabs": 1.809, "logNHI": 20.40, "ref": 20},
    {"name": "J010516-184642", "zem": 3.025, "zabs": 2.370, "logNHI": 21.00, "ref": 20},
    {"name": "J011504-302514", "zem": 2.985, "zabs": 2.418, "logNHI": 20.50, "ref": 20},
    {"name": "J033854-000521", "zem": 3.050, "zabs": 2.230, "logNHI": 21.05, "ref": 20},
    {"name": "J043403-435547", "zem": 2.649, "zabs": 2.302, "logNHI": 20.78, "ref": 20},
]
BASE = "https://archive.eso.org/tap_obs/sync"
FIELDS = "dp_id,target_name,obs_title,obs_collection,dataproduct_type,dataproduct_subtype,em_min,em_max,em_res_power,snr,access_url"

def query_for(pattern: str):
    adql = (
        f"SELECT TOP 30 {FIELDS} FROM ivoa.ObsCore "
        f"WHERE instrument_name='UVES' AND target_name LIKE '%{pattern}%'"
    )
    params = urllib.parse.urlencode({
        "REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": adql
    })
    url = BASE + "?" + params
    req = urllib.request.Request(url, headers={"User-Agent": "ESO-SQUAD-reproducibility/1.0"})
    with urllib.request.urlopen(req, timeout=90) as response:
        raw = response.read().decode("utf-8", "replace")
    reader = csv.DictReader(io.StringIO(raw))
    rows = [dict(r) for r in reader]
    return adql, url, rows, raw[:1200]

def main():
    all_results = {"catalogue": "Murphy et al. 2019, SQUAD DR1 Table 3",
                   "targets": [], "collection_spectra_long_red": [], "notes": [
        "DLA parameters are transcribed from the published catalogue.",
        "This step resolves ESO products only; a DLA in Table 3 is not by itself proof that both metal doublets are covered.",
    ]}
    for target in TARGETS:
        adql, url, rows, preview = query_for(target["name"].split("-")[0])
        # Narrow matches to the actual coordinate code rather than any incidental substring.
        prefix = target["name"].replace("J", "").split("-")[0]
        matched = []
        for row in rows:
            target_name = (row.get("target_name") or "").upper().replace(" ", "")
            if prefix in target_name or target["name"].upper() in target_name:
                matched.append(row)
        if not matched:
            # Preserve all TAP matches and diagnostic output for manual inspection.
            matched = rows
        all_results["targets"].append({
            **target, "adql": adql, "tap_rows": matched,
            "tap_row_count": len(rows), "raw_preview": preview,
            "matched_by_name": any(
                prefix in (r.get("target_name") or "").upper().replace(" ", "")
                for r in matched
            ),
        })
    # Query the whole SQUAD DR1 collection once to find further spectra with
    # enough red coverage for Mg II at the published absorber redshifts.
    adql = ("SELECT TOP 1000 " + FIELDS +
            " FROM ivoa.ObsCore WHERE obs_collection='UVES_SQUAD' "
            "AND dataproduct_type='spectrum'")
    params = urllib.parse.urlencode({
        "REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": adql
    })
    req = urllib.request.Request(BASE + "?" + params,
        headers={"User-Agent": "ESO-SQUAD-reproducibility/1.0"})
    with urllib.request.urlopen(req, timeout=90) as response:
        all_rows = list(csv.DictReader(io.StringIO(
            response.read().decode("utf-8", "replace"))))
    for row in all_rows:
        try:
            lo, hi = float(row["em_min"])*1e10, float(row["em_max"])*1e10
        except (TypeError, ValueError, KeyError):
            continue
        if hi >= 8500:
            all_results["collection_spectra_long_red"].append({
                **row, "em_min_A": lo, "em_max_A": hi
            })
    out = Path("squad_target_products.json")
    out.write_text(json.dumps(all_results, indent=2))
    summary = [
        {"target": t["name"], "zabs": t["zabs"], "rows": t["tap_row_count"],
         "products": [
             {"dp_id": r.get("dp_id"), "target_name": r.get("target_name"),
              "obs_collection": r.get("obs_collection"),
              "dataproduct_type": r.get("dataproduct_type"),
              "dataproduct_subtype": r.get("dataproduct_subtype"),
              "em_min": r.get("em_min"), "em_max": r.get("em_max"),
              "em_res_power": r.get("em_res_power"), "snr": r.get("snr"),
              "access_url": r.get("access_url")}
             for r in t["tap_rows"]
         ]}
        for t in all_results["targets"]
    ]
    print("SQUAD_TAP_PRODUCT_RESOLUTION=" + json.dumps(summary, indent=2))
    print("SQUAD_LONG_RED_PRODUCTS=" + json.dumps([
        {k: row.get(k) for k in ("dp_id","target_name","em_min","em_max",
          "em_res_power","snr","obs_collection","access_url")}
        for row in all_results["collection_spectra_long_red"]
    ], indent=2))
    if not any(t["tap_rows"] for t in all_results["targets"]):
        raise RuntimeError("ESO TAP returned no products for any candidate DLA sightline")
if __name__ == "__main__":
    main()
