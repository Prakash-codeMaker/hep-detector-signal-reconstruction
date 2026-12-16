#!/usr/bin/env python3
"""Extract ESO UVES QC1 wavelength-calibration rows on SQUAD provenance dates.

This is a time-matched QC1 comparison, not a reconstruction of the exact LSF
for the resampled SQUAD science coadds. It preserves all setup columns to avoid
mixing instrument modes, slit widths, chips, binning, or grating settings.
"""
from __future__ import annotations

import csv
import json
import re
import statistics
import time
import urllib.parse
import urllib.request
from collections import Counter, defaultdict
from pathlib import Path

from astropy.io import fits

ROOT = Path.cwd()
DATA = ROOT / "qc1_data"
OUT = ROOT / "qc1_results"
DATA.mkdir(exist_ok=True)
OUT.mkdir(exist_ok=True)

SAMPLES = [
    ("J000149-015939", "ADP.2019-03-12T05:26:43.817"),
    ("J003023-181956", "ADP.2019-03-12T05:26:43.868"),
    ("J010516-184642", "ADP.2019-03-12T05:26:43.955"),
]
PHASE3_URL = "https://dataportal.eso.org/dataPortal/file/{dp_id}"
QC1_URL = "https://archive.eso.org/bin/qc1_cgi"
USER_AGENT = "SQUAD-UVES-QC1-date-match/1.0 (research reproducibility)"

FIELDS = [
    "mjd_obs", "civil_date", "arcfile", "pipefile", "resol_med", "resol_rms",
    "fwhm_med", "nlin_sol", "lambda_central", "ins_mode", "bin", "slit_width", "chip",
]


def fetch(url: str, timeout: int = 90, retries: int = 4) -> bytes:
    last_error = None
    for attempt in range(retries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
            with urllib.request.urlopen(req, timeout=timeout) as response:
                return response.read()
        except Exception as exc:
            last_error = exc
            if attempt + 1 < retries:
                time.sleep(1.5 * (attempt + 1))
    raise RuntimeError(f"GET failed after {retries} attempts: {url}: {last_error}")


def clean_id(value) -> str:
    value = value.decode("utf-8", "replace") if isinstance(value, bytes) else str(value)
    value = value.strip().strip("'\"")
    value = re.sub(r"\.fits(?:\.fz)?$", "", value, flags=re.I)
    return value


def phase3_provenance(dp_id: str, target: str):
    path = DATA / f"{target}.fits"
    if not path.exists() or path.stat().st_size < 100_000:
        payload = fetch(PHASE3_URL.format(dp_id=dp_id), timeout=180)
        path.write_bytes(payload)

    identifiers = []
    header_inventory = []
    with fits.open(path, memmap=True) as hdus:
        for hdu_index, hdu in enumerate(hdus):
            for key in hdu.header.keys():
                key_upper = str(key).upper()
                if re.fullmatch(r"PROV\d+", key_upper):
                    value = clean_id(hdu.header.get(key))
                    if value:
                        identifiers.append(value)
                        header_inventory.append({
                            "hdu": hdu_index, "keyword": str(key), "dp_id": value
                        })

            if str(hdu.header.get("EXTNAME", "")).upper() == "PHASE3PROVENANCE":
                table = hdu.data
                if table is not None and getattr(table, "names", None):
                    columns = {name.upper(): name for name in table.names}
                    if "PROV" in columns:
                        for value in table[columns["PROV"]]:
                            value = clean_id(value)
                            if value:
                                identifiers.append(value)

    identifiers = sorted(set(identifiers))
    dated = []
    for identifier in identifiers:
        match = re.match(r"^UVES\.(\d{4}-\d{2}-\d{2})T", identifier, flags=re.I)
        if match:
            dated.append({"dp_id": identifier, "date": match.group(1)})
    return path, dated, header_inventory


def qc1_day_url(day: str) -> str:
    params = {
        "action": "qc1_browse_get",
        "table": "uves_wave",
        "field_civil_date": "civil_date",
        "field_mjd_obs": "mjd_obs",
        "field_arcfile": "arcfile",
        "field_pipefile": "pipefile",
        "field_resol_med": "resol_med",
        "field_resol_rms": "resol_rms",
        "field_fwhm_med": "fwhm_med",
        "field_nlin_sol": "nlin_sol",
        "field_lambda_central": "lambda_central",
        "field_ins_mode": "ins_mode",
        "field_chip": "chip",
        "field_bin": "bin",
        "field_slit_width": "slit_width",
        "from": day,
        "to": day,
        "output": "ascii",
    }
    return QC1_URL + "?" + urllib.parse.urlencode(params)


def parse_qc1_ascii(body: bytes, day: str, query_url: str):
    text = body.decode("utf-8", errors="replace")
    rows = []
    errors = []
    for line_number, line in enumerate(text.splitlines(), start=1):
        line = line.strip()
        if not line or line.startswith("!") or line.startswith("<"):
            continue
        fields = line.split()
        if len(fields) != len(FIELDS):
            errors.append({
                "line": line_number,
                "text": line[:300],
                "reason": f"expected {len(FIELDS)} whitespace-separated fields, got {len(fields)}",
            })
            continue
        row = dict(zip(FIELDS, fields))
        if row["civil_date"] != day.replace("-", ""):
            errors.append({"line": line_number, "text": line[:300],
                           "reason": "QC1 date differs from requested date"})
            continue
        for name in ("mjd_obs", "resol_med", "resol_rms", "fwhm_med",
                     "nlin_sol", "lambda_central", "slit_width"):
            value = row[name]
            try:
                row[name] = float(value) if value.lower() not in {"none", "null", "nan"} else None
            except (AttributeError, ValueError):
                row[name] = None
        row["source_date"] = day
        row["query_url"] = query_url
        rows.append(row)
    return rows, errors, text[:500] if not rows else None


def main():
    product_records = []
    date_to_targets = defaultdict(set)
    date_to_provenance = defaultdict(list)

    for target, dp_id in SAMPLES:
        print(f"Reading SQUAD provenance: {target}", flush=True)
        path, dated, header_inventory = phase3_provenance(dp_id, target)
        dates = sorted({x["date"] for x in dated})
        product_records.append({
            "target": target,
            "phase3_dp_id": dp_id,
            "phase3_fits": path.name,
            "phase3_bytes": path.stat().st_size,
            "raw_science_provenance_count": len(dated),
            "distinct_provenance_dates": dates,
            "raw_science_ids": [x["dp_id"] for x in dated],
            "provenance_header_inventory": header_inventory,
        })
        for item in dated:
            date_to_targets[item["date"]].add(target)
            date_to_provenance[item["date"]].append(item["dp_id"])

    all_rows = []
    query_log = []
    errors = []
    for day in sorted(date_to_targets):
        url = qc1_day_url(day)
        print(f"QC1 query {day}: targets={','.join(sorted(date_to_targets[day]))}", flush=True)
        try:
            body = fetch(url)
            rows, parse_errors, empty_preview = parse_qc1_ascii(body, day, url)
            all_rows.extend(rows)
            errors.extend({
                "date": day, "error_type": "parse", **item
            } for item in parse_errors)
            query_log.append({
                "date": day,
                "targets": sorted(date_to_targets[day]),
                "raw_science_ids": sorted(set(date_to_provenance[day])),
                "url": url,
                "http_success": True,
                "bytes": len(body),
                "row_count": len(rows),
                "empty_response_preview": empty_preview,
            })
            print(f"  QC1 rows={len(rows)}", flush=True)
        except Exception as exc:
            query_log.append({
                "date": day,
                "targets": sorted(date_to_targets[day]),
                "raw_science_ids": sorted(set(date_to_provenance[day])),
                "url": url,
                "http_success": False,
                "row_count": 0,
                "error": str(exc),
            })
            errors.append({"date": day, "error_type": "fetch", "error": str(exc)})

    reference_settings = [
        {
            "name": "BLUE_437_B_1x1_0p4arcsec",
            "lambda_central": 4370.0, "ins_mode": "BLU", "chip": "B",
            "bin": "1x1", "slit_width": 0.4,
        },
        {
            "name": "REDL_5800_L_1x1_0p3arcsec",
            "lambda_central": 5800.0, "ins_mode": "RED", "chip": "L",
            "bin": "1x1", "slit_width": 0.3,
        },
        {
            "name": "REDU_5800_U_1x1_0p3arcsec",
            "lambda_central": 5800.0, "ins_mode": "RED", "chip": "U",
            "bin": "1x1", "slit_width": 0.3,
        },
    ]

    def summarize_values(rows):
        r_values = [r["resol_med"] for r in rows if r["resol_med"] is not None]
        f_values = [r["fwhm_med"] for r in rows if r["fwhm_med"] is not None]
        nlin_values = [r["nlin_sol"] for r in rows if r["nlin_sol"] is not None]
        return {
            "n": len(rows),
            "n_dates": len({r["source_date"] for r in rows}),
            "dates": sorted({r["source_date"] for r in rows}),
            "median_resolving_power": statistics.median(r_values) if r_values else None,
            "min_resolving_power": min(r_values) if r_values else None,
            "max_resolving_power": max(r_values) if r_values else None,
            "median_line_fwhm_pixels": statistics.median(f_values) if f_values else None,
            "nlin_sol_non_null": len(nlin_values),
            "median_nlin_sol": statistics.median(nlin_values) if nlin_values else None,
        }

    by_target = {}
    for target, _ in SAMPLES:
        dates = {
            day for day, targets in date_to_targets.items()
            if target in targets
        }
        target_rows = [r for r in all_rows if r["source_date"] in dates]
        target_reference = {}
        for setting in reference_settings:
            selected = [
                r for r in target_rows
                if r["lambda_central"] is not None
                and abs(r["lambda_central"] - setting["lambda_central"]) < 0.01
                and r["ins_mode"] == setting["ins_mode"]
                and r["chip"] == setting["chip"]
                and r["bin"] == setting["bin"]
                and r["slit_width"] is not None
                and abs(r["slit_width"] - setting["slit_width"]) < 0.001
            ]
            target_reference[setting["name"]] = summarize_values(selected)
        by_target[target] = {
            "provenance_dates": sorted(dates),
            "n_provenance_dates": len(dates),
            "qc1_dates_with_rows": len({r["source_date"] for r in target_rows}),
            "qc1_rows_on_provenance_dates": len(target_rows),
            "rows_by_chip": dict(Counter(str(r["chip"]) for r in target_rows)),
            "rows_by_central_wavelength_A": dict(Counter(
                str(r["lambda_central"]) for r in target_rows
            )),
            "reference_setting_summaries": target_reference,
            "note": (
                "Date-matched QC1 arc-lamp records; not asserted to be the exact "
                "calibration exposure or science-coadd LSF."
            ),
        }

    by_setup = defaultdict(list)
    for row in all_rows:
        key = (
            str(row["lambda_central"]), str(row["ins_mode"]), str(row["chip"]),
            str(row["bin"]), str(row["slit_width"])
        )
        by_setup[key].append(row)

    setup_summary = []
    for key, rows in sorted(by_setup.items()):
        summary = summarize_values(rows)
        setup_summary.append({
            "lambda_central": key[0], "ins_mode": key[1], "chip": key[2],
            "bin": key[3], "slit_width": key[4], **summary,
        })

    reference_setting_summary = {}
    for setting in reference_settings:
        selected = [
            r for r in all_rows
            if r["lambda_central"] is not None
            and abs(r["lambda_central"] - setting["lambda_central"]) < 0.01
            and r["ins_mode"] == setting["ins_mode"]
            and r["chip"] == setting["chip"]
            and r["bin"] == setting["bin"]
            and r["slit_width"] is not None
            and abs(r["slit_width"] - setting["slit_width"]) < 0.001
        ]
        reference_setting_summary[setting["name"]] = {
            "settings": setting,
            **summarize_values(selected),
        }

    report = {
        "title": "ESO UVES QC1 date-matched wavelength-calibration diagnostics",
        "retrieved_on_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "phase3_products": product_records,
        "aggregate": {
            "phase3_products": len(product_records),
            "unique_raw_science_exposures": sum(
                p["raw_science_provenance_count"] for p in product_records
            ),
            "distinct_provenance_dates": len(date_to_targets),
            "qc1_days_queried": len(query_log),
            "qc1_days_with_rows": sum(bool(x.get("row_count")) for x in query_log),
            "qc1_rows": len(all_rows),
            "fetch_or_parse_errors": len(errors),
            "interpretation": (
                "The QC1 uves_wave table supplies arc-lamp wavelength-calibration "
                "diagnostics on the same calendar dates as SQUAD raw science exposures. "
                "These are date-matched contextual records, not guaranteed to be the "
                "specific arc calibration used for each science exposure and not a "
                "reconstruction of the final resampled/coadded science LSF."
            ),
        },
        "by_target": by_target,
        "by_setup": setup_summary,
        "standard_health_check_settings": reference_setting_summary,
        "query_log": query_log,
        "errors": errors,
        "limitations": [
            "QC1 date overlap does not prove identity with the arc exposure associated with each science frame.",
            "A QC1 resolving power and line FWHM are calibration diagnostics; slit illumination, seeing, extraction and science coaddition change the effective science-spectrum LSF.",
            "The QC1 output contains setup labels and summary statistics, not the full per-line profile arrays or non-Gaussian LSF kernel.",
            "Some historic records have nlin_sol unset; this field is preserved as null rather than inferred.",
            "Rows from different central wavelengths, grating modes, chips, binning and slit widths must not be pooled into one instrumental-resolution distribution.",
        ],
    }

    (OUT / "uves_qc1_date_matched_summary.json").write_text(
        json.dumps(report, indent=2, allow_nan=False)
    )
    if all_rows:
        with (OUT / "uves_qc1_date_matched_rows.csv").open("w", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=list(all_rows[0].keys()))
            writer.writeheader()
            writer.writerows(all_rows)
    else:
        (OUT / "uves_qc1_date_matched_rows.csv").write_text("source_date\n")
    with (OUT / "uves_qc1_setup_summary.csv").open("w", newline="") as f:
        fields = ["lambda_central", "ins_mode", "chip", "bin", "slit_width", "n", "n_dates",
                  "median_resolving_power", "min_resolving_power", "max_resolving_power",
                  "median_line_fwhm_pixels", "nlin_sol_non_null", "median_nlin_sol", "dates"]
        writer = csv.DictWriter(f, fieldnames=fields)
        writer.writeheader()
        for row in setup_summary:
            writer.writerow({**row, "dates": ";".join(row["dates"])})
    with (OUT / "uves_qc1_query_log.csv").open("w", newline="") as f:
        fields = ["date", "targets", "raw_science_ids", "http_success", "bytes",
                  "row_count", "url", "empty_response_preview", "error"]
        writer = csv.DictWriter(f, fieldnames=fields)
        writer.writeheader()
        for row in query_log:
            writer.writerow({
                **row,
                "targets": ";".join(row.get("targets", [])),
                "raw_science_ids": ";".join(row.get("raw_science_ids", [])),
            })

    print("UVES_QC1_AGGREGATE=" + json.dumps(report["aggregate"]), flush=True)
    print("UVES_QC1_BY_TARGET=" + json.dumps(by_target), flush=True)


if __name__ == "__main__":
    main()
