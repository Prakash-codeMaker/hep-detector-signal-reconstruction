#!/usr/bin/env python3
"""Retrieve ESO UVES QC1 rows for dates of provenance-linked raw arc exposures."""
from __future__ import annotations

import ast
import csv
import datetime as dt
import json
import re
import time
import urllib.parse
import urllib.request
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path.cwd()
ASSOCIATIONS = ROOT / "uves_lsf_results" / "calibration_associations.csv"
EXISTING_LOG = ROOT / "qc1_results" / "uves_qc1_query_log.csv"
OUT = ROOT / "qc1_arc_results"
OUT.mkdir(parents=True, exist_ok=True)
QC1_URL = "https://archive.eso.org/bin/qc1_cgi"
USER_AGENT = "SQUAD-UVES-QC1-arc-date-match/1.0 (research reproducibility)"
FIELDS = [
    "mjd_obs", "civil_date", "arcfile", "pipefile", "resol_med", "resol_rms",
    "fwhm_med", "nlin_sol", "lambda_central", "ins_mode", "bin", "slit_width", "chip",
]
OUTPUT_FIELDS = FIELDS + ["source_date", "query_url"]


def fetch(url: str, timeout: int = 90, retries: int = 4) -> bytes:
    last_error = None
    for attempt in range(retries):
        try:
            request = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
            with urllib.request.urlopen(request, timeout=timeout) as response:
                return response.read()
        except Exception as exc:
            last_error = exc
            if attempt + 1 < retries:
                time.sleep(1.5 * (attempt + 1))
    raise RuntimeError(f"GET failed after {retries} attempts: {url}: {last_error}")


def qc1_day_url(day: str) -> str:
    params = {
        "action": "qc1_browse_get", "table": "uves_wave",
        "field_civil_date": "civil_date", "field_mjd_obs": "mjd_obs",
        "field_arcfile": "arcfile", "field_pipefile": "pipefile",
        "field_resol_med": "resol_med", "field_resol_rms": "resol_rms",
        "field_fwhm_med": "fwhm_med", "field_nlin_sol": "nlin_sol",
        "field_lambda_central": "lambda_central", "field_ins_mode": "ins_mode",
        "field_chip": "chip", "field_bin": "bin", "field_slit_width": "slit_width",
        "from": day, "to": day, "output": "ascii",
    }
    return QC1_URL + "?" + urllib.parse.urlencode(params)


def parse_ascii(body: bytes, day: str, url: str):
    content = body.decode("utf-8", errors="replace")
    parsed, errors = [], []
    for line_number, line in enumerate(content.splitlines(), 1):
        line = line.strip()
        if not line or line.startswith(("!", "<")):
            continue
        parts = line.split()
        if len(parts) != len(FIELDS):
            errors.append({"line": line_number, "reason": f"expected {len(FIELDS)} fields, got {len(parts)}", "text": line[:300]})
            continue
        row = dict(zip(FIELDS, parts))
        if row["civil_date"] != day.replace("-", ""):
            errors.append({"line": line_number, "reason": "civil_date differs from requested date", "text": line[:300]})
            continue
        for key in ("mjd_obs", "resol_med", "resol_rms", "fwhm_med", "nlin_sol", "lambda_central", "slit_width"):
            value = row[key]
            try:
                row[key] = float(value) if value.lower() not in {"none", "null", "nan"} else None
            except (AttributeError, ValueError):
                row[key] = None
        row["source_date"] = day
        row["query_url"] = url
        parsed.append(row)
    return parsed, errors, content[:500] if not parsed else None


def main():
    if not ASSOCIATIONS.exists():
        raise FileNotFoundError(f"Expected downloaded LSF inventory: {ASSOCIATIONS}")
    if not EXISTING_LOG.exists():
        raise FileNotFoundError(f"Expected completed science-date QC1 query log: {EXISTING_LOG}")

    arcs = {}
    with ASSOCIATIONS.open(newline="", encoding="utf-8") as handle:
        for association in csv.DictReader(handle):
            parent = association.get("raw_dp_id", "")
            try:
                items = ast.literal_eval(association.get("raw_arc_exposures") or "[]")
            except (ValueError, SyntaxError) as exc:
                raise ValueError(f"Cannot parse raw_arc_exposures for {parent}: {exc}") from exc
            for item in items:
                dp_id = item.get("dp_id")
                category = item.get("eso_category", "")
                if not dp_id:
                    continue
                match = re.match(r"^UVES\.(\d{4}-\d{2}-\d{2})T", dp_id)
                if not match:
                    continue
                record = arcs.setdefault(dp_id, {"dp_id": dp_id, "category": category, "parents": set()})
                record["parents"].add(parent)

    arc_dates = defaultdict(list)
    query_dates_for_arc = defaultdict(set)
    for dp_id in arcs:
        utc_day = dt.date.fromisoformat(dp_id.split("UVES.", 1)[1][:10])
        arc_dates[utc_day.isoformat()].append(dp_id)
        # QC1 civil_date is commonly one day before the UTC date encoded by MJD.
        # Query both adjacent civil dates to cover the observed historical convention.
        for query_day in (utc_day - dt.timedelta(days=1), utc_day):
            query_dates_for_arc[query_day.isoformat()].add(dp_id)

    already_queried = set()
    with EXISTING_LOG.open(newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            if row.get("date"):
                already_queried.add(row["date"])

    new_days = sorted(set(query_dates_for_arc) - already_queried)
    all_rows, logs, errors = [], [], []
    for day in new_days:
        url = qc1_day_url(day)
        ids = sorted(query_dates_for_arc[day])
        arc_utc_dates = sorted({dp_id.split("UVES.", 1)[1][:10] for dp_id in ids})
        print(f"QC1 civil-date query {day}: {len(ids)} raw arc IDs across UTC dates {','.join(arc_utc_dates)}", flush=True)
        try:
            body = fetch(url)
            rows, parse_errors, preview = parse_ascii(body, day, url)
            all_rows.extend(rows)
            errors.extend({"date": day, "type": "parse", **item} for item in parse_errors)
            logs.append({
                "date": day, "raw_arc_utc_dates": arc_utc_dates, "raw_arc_dp_ids": ids,
                "raw_science_parent_ids": sorted({p for dp in ids for p in arcs[dp]["parents"]}),
                "http_success": True, "bytes": len(body), "row_count": len(rows),
                "url": url, "empty_response_preview": preview,
            })
            print(f"  rows={len(rows)}", flush=True)
        except Exception as exc:
            logs.append({
                "date": day, "raw_arc_utc_dates": arc_utc_dates, "raw_arc_dp_ids": ids,
                "raw_science_parent_ids": sorted({p for dp in ids for p in arcs[dp]["parents"]}),
                "http_success": False, "bytes": 0, "row_count": 0,
                "url": url, "error": str(exc),
            })
            errors.append({"date": day, "type": "fetch", "error": str(exc)})

    with (OUT / "uves_qc1_arc_date_matched_rows.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=OUTPUT_FIELDS)
        writer.writeheader()
        writer.writerows(all_rows)

    with (OUT / "uves_qc1_arc_date_query_log.csv").open("w", newline="", encoding="utf-8") as handle:
        fields = ["date", "raw_arc_utc_dates", "raw_arc_dp_ids", "raw_science_parent_ids", "http_success", "bytes", "row_count", "url", "empty_response_preview", "error"]
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        for row in logs:
            writer.writerow({
                **row,
                "raw_arc_utc_dates": ";".join(row.get("raw_arc_utc_dates", [])),
                "raw_arc_dp_ids": ";".join(row.get("raw_arc_dp_ids", [])),
                "raw_science_parent_ids": ";".join(row.get("raw_science_parent_ids", [])),
            })

    category_counts = Counter(record["category"] for record in arcs.values())
    report = {
        "title": "ESO UVES QC1 records retrieved on provenance-linked raw arc dates",
        "unique_raw_arc_dp_ids": len(arcs),
        "unique_raw_arc_dates": len(arc_dates),
        "science_provenance_dates_already_queried": len(already_queried),
        "arc_utc_dates_with_existing_adjacent_civil_date_coverage": sum(
            any(day in already_queried for day in (dt.date.fromisoformat(arc_day) - dt.timedelta(days=1), dt.date.fromisoformat(arc_day)))
            for arc_day in arc_dates
        ),
        "new_qc1_civil_dates_queried_for_arc_utc_dates": len(new_days),
        "new_qc1_civil_dates_with_rows": sum(bool(row["row_count"]) for row in logs),
        "new_qc1_rows": len(all_rows),
        "fetch_or_parse_errors": len(errors),
        "raw_arc_category_counts": dict(category_counts),
        "queried_dates": logs,
        "errors": errors,
        "interpretation": (
            "The query expands coverage to civil dates adjacent to the UTC dates in raw arc DP.IDs and "
            "retains QC1 arcfile and pipefile identifiers. Populated arcfile values support direct raw-ID "
            "joins; historical rows with NULL arcfile require an explicitly labeled timestamp-and-chip fallback."
        ),
        "limitations": [
            "QC1 arcfile is populated only for part of the historical record; rows with NULL arcfile require timestamp-based fallback matching.",
            "QC1 civil_date and the UTC calendar date encoded by MJD commonly differ by one day; timestamp matching must use MJD UTC.",
            "MJD values with only three decimal places have roughly 86.4 seconds of quantization and cannot establish sub-minute identity.",
            "QC1 resolving power and FWHM are arc-lamp calibration diagnostics, not the effective LSF of the extracted and coadded SQUAD science spectrum.",
        ],
    }
    (OUT / "uves_qc1_arc_date_match_summary.json").write_text(json.dumps(report, indent=2))
    print("UVES_QC1_ARC_DATE_AGGREGATE=" + json.dumps({k: report[k] for k in report if k not in {"queried_dates", "errors"}}), flush=True)


if __name__ == "__main__":
    main()
