#!/usr/bin/env python3
"""Compare associated UVES arc DP_ID timestamps with same-date QC1 rows.

Queries all calendar dates represented by the associated arc exposures.
"""
import csv
import datetime as dt
import json
import re
import statistics
import time
import urllib.parse
import urllib.request
from collections import defaultdict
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
    req = urllib.request.Request(url, headers={"User-Agent": "SQUAD-UVES-QC1-arc-match/1.0"})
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
            item = arcs.setdefault(dp, {"dp_id": dp, "categories": set(), "science_ids": set()})
            item["categories"].add(raw.get("eso_category", ""))
            item["science_ids"].add(assoc.get("raw_dp_id", ""))

    items = []
    for dp, a in arcs.items():
        t = arc_time(dp)
        cats = sorted(x for x in a["categories"] if x)
        arm = "BLUE" if any("BLUE" in x.upper() for x in cats) else "RED"
        chips = ["B"] if arm == "BLUE" else ["L", "U"]
        items.append({"dp_id": dp, "time": t, "day": t.date().isoformat(),
                      "category": "|".join(cats), "arm": arm, "chips": chips,
                      "science_ids": sorted(x for x in a["science_ids"] if x)})

    date_arcs = defaultdict(list)
    for a in items:
        date_arcs[a["day"]].append(a)

    qc1_by_day_chip = defaultdict(list)
    query_log, errors = [], []
    for day in sorted(date_arcs):
        url = day_url(day)
        print(f"QC1 {day}: {len(date_arcs[day])} arc IDs", flush=True)
        try:
            body = get(url)
            nrows, bad = 0, 0
            for line_no, line in enumerate(body.decode("utf-8", "replace").splitlines(), 1):
                line = line.strip()
                if not line or line.startswith("!") or line.startswith("<"):
                    continue
                values = line.split()
                if len(values) != len(FIELDS) or values[1] != day.replace("-", ""):
                    bad += 1
                    errors.append({"date": day, "line": line_no, "text": line[:250]})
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
                qc1_by_day_chip[(day, row["chip"])].append(row)
                nrows += 1
            query_log.append({"date": day, "arc_count": len(date_arcs[day]),
                              "qc1_rows": nrows, "parse_errors": bad, "url": url,
                              "http_success": True, "response_bytes": len(body)})
            print(f"  rows={nrows}; parse_errors={bad}", flush=True)
        except Exception as exc:
            query_log.append({"date": day, "arc_count": len(date_arcs[day]),
                              "qc1_rows": 0, "url": url, "http_success": False,
                              "error": str(exc)})
            errors.append({"date": day, "fetch_error": str(exc)})

    matches = []
    for a in items:
        mjd_arc = (a["time"] - EPOCH).total_seconds() / 86400.0
        for chip in a["chips"]:
            candidates = qc1_by_day_chip.get((a["day"], chip), [])
            best = min(candidates, key=lambda r: abs(r["mjd_obs"] - mjd_arc)) if candidates else None
            delta = abs(best["mjd_obs"] - mjd_arc) * 86400 if best else None
            matches.append({
                "arc_dp_id": a["dp_id"], "arc_utc": a["time"].isoformat(),
                "arc_date": a["day"], "arc_category": a["category"], "arm": a["arm"],
                "expected_chip": chip, "associated_science_count": len(a["science_ids"]),
                "associated_science_ids": "|".join(a["science_ids"]),
                "qc1_rows_same_date_chip": len(candidates),
                "nearest_delta_seconds": round(delta, 3) if delta is not None else "",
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

    available = [r["nearest_delta_seconds"] for r in matches if r["nearest_delta_seconds"] != ""]
    arc_with_row = {r["arc_dp_id"] for r in matches if r["nearest_delta_seconds"] != ""}
    arc_within_1s = {r["arc_dp_id"] for r in matches if r["within_1s"]}
    by_category = {}
    for cat in sorted({r["arc_category"] for r in matches}):
        selected = [r for r in matches if r["arc_category"] == cat]
        by_category[cat] = {
            "arc_chip_pairs": len(selected),
            "pairs_with_same_date_chip_qc1": sum(r["nearest_delta_seconds"] != "" for r in selected),
            "pairs_within_1s": sum(r["within_1s"] for r in selected),
            "pairs_within_60s": sum(r["within_60s"] for r in selected),
            "pairs_within_5min": sum(r["within_5min"] for r in selected),
            "pairs_within_15min": sum(r["within_15min"] for r in selected),
            "pairs_within_1h": sum(r["within_1h"] for r in selected),
        }
    report = {
        "title": "ESO UVES associated arc to QC1 timestamp comparison",
        "retrieved_on_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "aggregate": {
            "unique_arc_exposures": len(items), "distinct_arc_dates": len(date_arcs),
            "qc1_dates_queried": len(query_log),
            "qc1_dates_with_rows": sum(x["qc1_rows"] > 0 for x in query_log),
            "qc1_rows_retrieved": sum(x["qc1_rows"] for x in query_log),
            "expected_arc_chip_pairs": len(matches),
            "arcs_with_same_date_chip_qc1": len(arc_with_row),
            "arcs_within_1s": len(arc_within_1s),
            "arc_chip_pairs_within_1s": sum(r["within_1s"] for r in matches),
            "arc_chip_pairs_within_60s": sum(r["within_60s"] for r in matches),
            "arc_chip_pairs_within_5min": sum(r["within_5min"] for r in matches),
            "arc_chip_pairs_within_15min": sum(r["within_15min"] for r in matches),
            "arc_chip_pairs_within_1h": sum(r["within_1h"] for r in matches),
            "median_nearest_delta_seconds": statistics.median(available) if available else None,
            "fetch_or_parse_errors": len(errors),
        },
        "by_arc_category": by_category,
        "limitations": [
            "Only same-UTC-date QC1 entries on the expected detector chip are compared.",
            "QC1 export lacks the calibration DP_ID, so timestamp coincidence is not direct identifier equality.",
            "A near-exact time and compatible chip are temporal evidence, not definitive DP_ID-level linkage.",
            "QC1 resolving power and FWHM are arc-lamp diagnostics, not the final science-coadd LSF.",
            "Central wavelength, mode, slit width and binning are preserved per nearest row and must not be pooled.",
        ],
        "query_log": query_log, "errors": errors,
    }
    if matches:
        with (OUT / "uves_qc1_arc_timestamp_matches.csv").open("w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(matches[0]))
            w.writeheader(); w.writerows(matches)
    qc_rows = [r for rows in qc1_by_day_chip.values() for r in rows]
    with (OUT / "uves_qc1_arc_date_rows.csv").open("w", newline="") as f:
        fields = FIELDS + ["source_date", "query_url"]
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader(); w.writerows(qc_rows)
    with (OUT / "uves_qc1_arc_query_log.csv").open("w", newline="") as f:
        fields = ["date", "arc_count", "qc1_rows", "parse_errors",
                  "http_success", "response_bytes", "url", "error"]
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader(); w.writerows(query_log)
    (OUT / "uves_qc1_arc_timestamp_summary.json").write_text(json.dumps(report, indent=2))
    print("UVES_ARC_QC1_AGGREGATE=" + json.dumps(report["aggregate"]), flush=True)
    print("UVES_ARC_QC1_BY_CATEGORY=" + json.dumps(by_category), flush=True)


if __name__ == "__main__":
    main()
