#!/usr/bin/env python3
"""Match associated UVES arc DP_ID timestamps with QC1 MJD timestamps.

QC1 civil_date is a night label and may differ by one day from the UTC date
implied by mjd_obs. Querying the arc date and preceding civil date captures
both conventions. DP_ID equality is not claimed because QC1 omits that field.
"""
import csv
import datetime as dt
import json
import re
import statistics
import time
import urllib.parse
import urllib.request
from collections import defaultdict, Counter
from pathlib import Path

ROOT = Path.cwd()
INV = ROOT / "uves_lsf_results" / "uves_lsf_inventory.json"
OUT = ROOT / "qc1_results"
OUT.mkdir(exist_ok=True, parents=True)
FIELDS = ["mjd_obs", "civil_date", "resol_med", "resol_rms", "fwhm_med",
          "nlin_sol", "lambda_central", "ins_mode", "bin", "slit_width", "chip"]
EPOCH = dt.datetime(1858, 11, 17, tzinfo=dt.timezone.utc)
ENDPOINT = "https://archive.eso.org/bin/qc1_cgi"


def get(url):
    req = urllib.request.Request(url, headers={"User-Agent": "SQUAD-UVES-QC1-arc-match/1.1"})
    with urllib.request.urlopen(req, timeout=90) as response:
        return response.read()


def day_url(day):
    params = {
        "action": "qc1_browse_get", "table": "uves_wave",
        "field_civil_date": "civil_date", "field_mjd_obs": "mjd_obs",
        "field_resol_med": "resol_med", "field_resol_rms": "resol_rms",
        "field_fwhm_med": "fwhm_med", "field_nlin_sol": "nlin_sol",
        "field_lambda_central": "lambda_central", "field_ins_mode": "ins_mode",
        "field_chip": "chip", "field_bin": "bin", "field_slit_width": "slit_width",
        "from": day, "to": day, "output": "ascii",
    }
    return ENDPOINT + "?" + urllib.parse.urlencode(params)


def arc_time(dp_id):
    m = re.search(r"UVES\.(\d{4}-\d\d-\d\dT\d\d:\d\d:\d\d(?:\.\d+)?)", dp_id)
    if not m:
        raise ValueError("Unparseable UVES DP_ID: " + dp_id)
    stamp = m.group(1)
    fmt = "%Y-%m-%dT%H:%M:%S.%f" if "." in stamp else "%Y-%m-%dT%H:%M:%S"
    return dt.datetime.strptime(stamp, fmt).replace(tzinfo=dt.timezone.utc)


def parse_rows(body, day, url):
    rows, errors = [], []
    for line_no, line in enumerate(body.decode("utf-8", "replace").splitlines(), 1):
        line = line.strip()
        if not line or line.startswith("!") or line.startswith("<"):
            continue
        values = line.split()
        if len(values) != len(FIELDS) or values[1] != day.replace("-", ""):
            errors.append({"line": line_no, "text": line[:250]})
            continue
        row = dict(zip(FIELDS, values))
        for col in ("mjd_obs", "resol_med", "resol_rms", "fwhm_med",
                    "nlin_sol", "lambda_central", "slit_width"):
            try:
                row[col] = float(row[col])
            except (TypeError, ValueError):
                row[col] = None
        row["source_date"] = day
        row["query_url"] = url
        rows.append(row)
    return rows, errors


def main():
    if not INV.exists():
        raise FileNotFoundError(f"Required inventory artifact missing: {INV}")
    inv = json.loads(INV.read_text())
    arcs = {}
    for assoc in inv.get("calibration_associations", []):
        for raw in assoc.get("raw_arc_exposures", []):
            dp = raw.get("dp_id")
            if not dp:
                continue
            a = arcs.setdefault(dp, {"dp_id": dp, "categories": set(), "science_ids": set()})
            a["categories"].add(raw.get("eso_category", ""))
            a["science_ids"].add(assoc.get("raw_dp_id", ""))

    items = []
    for dp, a in arcs.items():
        t = arc_time(dp)
        cats = sorted(x for x in a["categories"] if x)
        arm = "BLUE" if any("BLUE" in x.upper() for x in cats) else "RED"
        items.append({
            "dp_id": dp, "time": t, "day": t.date().isoformat(),
            "category": "|".join(cats), "arm": arm,
            "chips": ["B"] if arm == "BLUE" else ["L", "U"],
            "science_ids": sorted(x for x in a["science_ids"] if x),
        })

    arc_dates = {a["day"] for a in items}
    # ESO's civil_date is an observing-night label; query both that date and
    # the immediately preceding civil date for every arc UTC date.
    query_dates = set(arc_dates)
    query_dates.update(
        (dt.date.fromisoformat(day) - dt.timedelta(days=1)).isoformat()
        for day in arc_dates
    )

    qc1_by_source_date_chip = defaultdict(list)
    query_log, errors = [], []
    for day in sorted(query_dates):
        url = day_url(day)
        try:
            body = get(url)
            rows, bad = parse_rows(body, day, url)
            for row in rows:
                qc1_by_source_date_chip[(day, row["chip"])].append(row)
            query_log.append({
                "source_civil_date": day, "qc1_rows": len(rows),
                "parse_errors": len(bad), "http_success": True,
                "response_bytes": len(body), "url": url,
            })
            errors.extend({"date": day, **x} for x in bad)
            print(f"QC1 civil_date={day}: rows={len(rows)} parse_errors={len(bad)}", flush=True)
        except Exception as exc:
            query_log.append({
                "source_civil_date": day, "qc1_rows": 0,
                "http_success": False, "url": url, "error": str(exc),
            })
            errors.append({"date": day, "fetch_error": str(exc)})

    matches = []
    for a in items:
        arc_mjd = (a["time"] - EPOCH).total_seconds() / 86400.0
        previous_day = (dt.date.fromisoformat(a["day"]) - dt.timedelta(days=1)).isoformat()
        for chip in a["chips"]:
            # Compare the QC1 MJD timestamp across both civil-date conventions.
            candidates = (
                qc1_by_source_date_chip.get((previous_day, chip), [])
                + qc1_by_source_date_chip.get((a["day"], chip), [])
            )
            best = min(candidates, key=lambda r: abs(r["mjd_obs"] - arc_mjd)) if candidates else None
            delta = abs(best["mjd_obs"] - arc_mjd) * 86400.0 if best else None
            qc1_utc = EPOCH + dt.timedelta(days=best["mjd_obs"]) if best and best["mjd_obs"] is not None else None
            matches.append({
                "arc_dp_id": a["dp_id"], "arc_utc": a["time"].isoformat(),
                "arc_utc_date": a["day"], "arc_category": a["category"],
                "arm": a["arm"], "expected_chip": chip,
                "associated_science_count": len(a["science_ids"]),
                "associated_science_ids": "|".join(a["science_ids"]),
                "qc1_candidate_rows_two_civil_dates": len(candidates),
                "nearest_qc1_source_civil_date": best["source_date"] if best else "",
                "nearest_qc1_utc_date_from_mjd": qc1_utc.date().isoformat() if qc1_utc else "",
                "nearest_delta_seconds": round(delta, 4) if delta is not None else "",
                "nearest_delta_minutes": round(delta / 60, 4) if delta is not None else "",
                "qc1_mjd_obs": best["mjd_obs"] if best else "",
                "qc1_resol_med": best["resol_med"] if best else "",
                "qc1_resol_rms": best["resol_rms"] if best else "",
                "qc1_fwhm_med_pixels": best["fwhm_med"] if best else "",
                "qc1_nlin_sol": best["nlin_sol"] if best else "",
                "qc1_lambda_central": best["lambda_central"] if best else "",
                "qc1_ins_mode": best["ins_mode"] if best else "",
                "qc1_bin": best["bin"] if best else "",
                "qc1_slit_width": best["slit_width"] if best else "",
                "qc1_chip": best["chip"] if best else "",
                "within_1s": delta is not None and delta <= 1,
                "within_60s": delta is not None and delta <= 60,
                "within_5min": delta is not None and delta <= 300,
                "within_15min": delta is not None and delta <= 900,
                "within_1h": delta is not None and delta <= 3600,
            })

    deltas = [r["nearest_delta_seconds"] for r in matches if r["nearest_delta_seconds"] != ""]
    by_category = {}
    for cat in sorted({r["arc_category"] for r in matches}):
        sel = [r for r in matches if r["arc_category"] == cat]
        by_category[cat] = {
            "arc_chip_pairs": len(sel),
            "pairs_with_qc1_candidate": sum(r["nearest_delta_seconds"] != "" for r in sel),
            "pairs_within_1s": sum(r["within_1s"] for r in sel),
            "pairs_within_60s": sum(r["within_60s"] for r in sel),
            "pairs_within_5min": sum(r["within_5min"] for r in sel),
            "pairs_within_15min": sum(r["within_15min"] for r in sel),
            "pairs_within_1h": sum(r["within_1h"] for r in sel),
        }

    all_qc1 = [r for rows in qc1_by_source_date_chip.values() for r in rows]
    utc_day_offsets = Counter()
    for row in all_qc1:
        if row["mjd_obs"] is not None:
            utc_day = (EPOCH + dt.timedelta(days=row["mjd_obs"])).date()
            source_day = dt.date.fromisoformat(row["source_date"])
            utc_day_offsets[str((utc_day - source_day).days)] += 1

    report = {
        "title": "ESO UVES associated arc to QC1 MJD timestamp comparison",
        "retrieved_on_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "aggregate": {
            "unique_arc_exposures": len(items),
            "distinct_arc_utc_dates": len(arc_dates),
            "qc1_civil_dates_queried": len(query_dates),
            "qc1_dates_with_rows": sum(x["qc1_rows"] > 0 for x in query_log),
            "qc1_rows_retrieved": len(all_qc1),
            "qc1_utc_day_minus_source_civil_date_counts": dict(utc_day_offsets),
            "expected_arc_chip_pairs": len(matches),
            "pairs_with_qc1_candidates": sum(r["nearest_delta_seconds"] != "" for r in matches),
            "arc_exposures_within_1s": len({r["arc_dp_id"] for r in matches if r["within_1s"]}),
            "arc_chip_pairs_within_1s": sum(r["within_1s"] for r in matches),
            "arc_exposures_within_60s": len({r["arc_dp_id"] for r in matches if r["within_60s"]}),
            "arc_chip_pairs_within_60s": sum(r["within_60s"] for r in matches),
            "arc_exposures_within_5min": len({r["arc_dp_id"] for r in matches if r["within_5min"]}),
            "arc_chip_pairs_within_5min": sum(r["within_5min"] for r in matches),
            "arc_exposures_within_15min": len({r["arc_dp_id"] for r in matches if r["within_15min"]}),
            "arc_chip_pairs_within_15min": sum(r["within_15min"] for r in matches),
            "arc_exposures_within_1h": len({r["arc_dp_id"] for r in matches if r["within_1h"]}),
            "arc_chip_pairs_within_1h": sum(r["within_1h"] for r in matches),
            "median_nearest_delta_seconds": statistics.median(deltas) if deltas else None,
            "fetch_or_parse_errors": len(errors),
        },
        "by_arc_category": by_category,
        "limitations": [
            "Nearest rows are selected only from the arc UTC date and preceding QC1 civil_date, accounting for the observed date-label offset.",
            "QC1 export omits the arc DP_ID; matching by MJD timestamp and compatible chip is strong temporal evidence, not direct identifier equality.",
            "Where multiple QC1 rows share a chip, the closest MJD timestamp is selected; its mode, central wavelength, slit width and binning are retained for inspection.",
            "QC1 resolving power and FWHM remain arc-lamp diagnostics, not a final science-coadd LSF or a non-Gaussian LSF kernel.",
        ],
        "query_log": query_log, "errors": errors,
    }

    with (OUT / "uves_qc1_arc_timestamp_matches.csv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(matches[0]))
        w.writeheader()
        w.writerows(matches)
    with (OUT / "uves_qc1_arc_date_rows.csv").open("w", newline="") as f:
        fields = FIELDS + ["source_date", "query_url"]
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        w.writerows(all_qc1)
    with (OUT / "uves_qc1_arc_query_log.csv").open("w", newline="") as f:
        fields = ["source_civil_date", "qc1_rows", "parse_errors", "http_success",
                  "response_bytes", "url", "error"]
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        w.writerows(query_log)
    (OUT / "uves_qc1_arc_timestamp_summary.json").write_text(json.dumps(report, indent=2))
    print("UVES_ARC_QC1_AGGREGATE=" + json.dumps(report["aggregate"]), flush=True)
    print("UVES_ARC_QC1_BY_CATEGORY=" + json.dumps(by_category), flush=True)


if __name__ == "__main__":
    main()
