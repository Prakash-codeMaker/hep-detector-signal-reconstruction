#!/usr/bin/env python3
"""Inventory the published UVES asteroid validation observations through ESO TAP.

This is an archive-discovery stage only. It does not claim that spectra were
retrieved or that an LSF comparison has been performed.
"""
from __future__ import annotations
import csv, json, os, sys, time, urllib.parse, urllib.request
import xml.etree.ElementTree as ET
from pathlib import Path

OUT = Path("asteroid_lsf_validation")
OUT.mkdir(exist_ok=True)
TAP = "https://archive.eso.org/tap_obs/sync"
HEADERS = {"User-Agent": "UVES-asteroid-LSF-validation/1.0"}

# Date windows transcribed from Rahmani et al. (2013), Table 2.
WINDOWS = [
    ("IRIS_2006", "2006-12-19", "2006-12-27"),
    ("CERES_2010", "2010-10-30", "2010-11-04"),
    ("CERES_2011", "2011-10-31", "2011-11-02"),
    ("IRIS_2012", "2012-03-29", "2012-04-02"),
    ("EROS_2012", "2012-03-27", "2012-04-01"),
]
TARGETS = ("IRIS", "CERES", "EROS")

def tap(adql: str, maxrec: int = 50000) -> bytes:
    body = urllib.parse.urlencode({
        "REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "votable",
        "MAXREC": str(maxrec), "QUERY": adql,
    }).encode()
    req = urllib.request.Request(TAP, data=body, headers=HEADERS)
    last = None
    for attempt in range(4):
        try:
            with urllib.request.urlopen(req, timeout=180) as response:
                return response.read()
        except Exception as exc:
            last = exc
            time.sleep(2 * (attempt + 1))
    raise RuntimeError(f"ESO TAP request failed: {last}")

def votable_rows(payload: bytes):
    root = ET.fromstring(payload)
    ns = {"v": "http://www.ivoa.net/xml/VOTable/v1.3"}
    fields = root.findall(".//v:FIELD", ns)
    names = [f.attrib.get("name", f"col{i}") for i, f in enumerate(fields)]
    rows = []
    for tr in root.findall(".//v:TR", ns):
        vals = [(td.text or "").strip() for td in tr.findall("v:TD", ns)]
        rows.append(dict(zip(names, vals)))
    errors = [x.text or "" for x in root.findall(".//v:INFO[@name='QUERY_STATUS']", ns)
              if x.attrib.get("value") == "ERROR"]
    if errors:
        raise RuntimeError("ESO TAP query error: " + "; ".join(errors))
    return rows

def write_csv(path: Path, rows):
    if not rows:
        path.write_text("", encoding="utf-8")
        return
    fields = list(dict.fromkeys(k for row in rows for k in row))
    with path.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader(); w.writerows(rows)

def main():
    schema = votable_rows(tap(
        "SELECT column_name, datatype, description FROM TAP_SCHEMA.columns "
        "WHERE table_name='dbo.raw' ORDER BY column_name", 1000))
    (OUT / "dbo_raw_schema.json").write_text(json.dumps(schema, indent=2), encoding="utf-8")
    available = {r["column_name"].lower(): r["column_name"] for r in schema}
    candidates = [
        "dp_id", "dp_cat", "dp_tech", "ins_id", "date_obs", "mjd_obs",
        "target", "target_name", "object", "prog_id", "ob_id", "exptime", "ra", "dec",
        "filter", "instrument", "obs_mode", "dpr_type", "dpr_cat",
        "tpl_start", "tpl_id", "origfile", "arcfile", "release_date",
    ]
    selected = [available[x] for x in candidates if x in available]
    required = [x for x in ("dp_id", "date_obs") if x not in available]
    if required:
        raise RuntimeError(f"Expected dbo.raw columns unavailable: {required}; see schema JSON")
    cols = ", ".join(selected)
    rows_all, query_log = [], []
    for label, start, end in WINDOWS:
        # Keep query broad by date and UVES instrument; target names are audited
        # locally because archive target strings can contain aliases/designations.
        q = (
            f"SELECT {cols} FROM dbo.raw WHERE instrument='UVES' "
            f"AND date_obs >= '{start} 00:00:00' "
            f"AND date_obs < '{end} 00:00:00' ORDER BY date_obs"
        )
        try:
            rows = votable_rows(tap(q))
            for row in rows:
                row["paper_window"] = label
            rows_all.extend(rows)
            query_log.append({"window": label, "start": start, "end_exclusive": end,
                              "status": "ok", "rows": len(rows), "query": q})
            print(f"{label}: {len(rows)} UVES raw rows", flush=True)
        except Exception as exc:
            query_log.append({"window": label, "status": "error", "error": repr(exc), "query": q})
            raise
    # Deduplicate by DP.ID across overlapping date windows.
    by_id = {}
    for row in rows_all:
        by_id[row.get(available["dp_id"], "")] = row
    rows = sorted(by_id.values(), key=lambda r: r.get(available["date_obs"], ""))
    write_csv(OUT / "uves_raw_candidates_all.csv", rows)
    target_key = available.get("object") or available.get("target_name") or available.get("target")
    matched = []
    if target_key:
        for row in rows:
            target = row.get(target_key, "").upper()
            if any(name in target for name in TARGETS):
                matched.append(row)
    write_csv(OUT / "uves_asteroid_target_matches.csv", matched)
    summary = {
        "status": "complete",
        "source": "ESO tap_obs dbo.raw",
        "paper": "Rahmani et al. 2013, MNRAS 435, 861-878, Table 2",
        "windows": query_log,
        "schema_columns": [r["column_name"] for r in schema],
        "selected_columns": selected,
        "unique_uv es_rows".replace(" ", ""): len(rows),
        "target_column": target_key,
        "asteroid_target_match_count": len(matched),
        "target_match_dp_ids": [r.get(available["dp_id"]) for r in matched],
        "interpretation": (
            "Archive discovery only. Target-name matches must be checked against "
            "published observing dates, exposure times, UVES setting, slit width, "
            "and raw FITS headers before any spectrum is accepted."
        ),
    }
    (OUT / "archive_inventory_summary.json").write_text(
        json.dumps(summary, indent=2), encoding="utf-8")
    (OUT / "query_log.json").write_text(json.dumps(query_log, indent=2), encoding="utf-8")
    print(json.dumps({
        "status": summary["status"], "unique_uv es_rows".replace(" ", ""): len(rows),
        "target_matches": len(matched), "target_column": target_key,
    }, indent=2), flush=True)

if __name__ == "__main__":
    main()
