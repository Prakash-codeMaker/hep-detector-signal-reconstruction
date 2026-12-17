#!/usr/bin/env python3
"""Match asteroid science-associated raw ThAr arcs to ESO QC1 and compare widths reproducibly.

Only direct QC1 arcfile identity joins are used for the primary comparison.
Timestamp-only candidates are retained separately and never promoted to exact
calibration matches.
"""
from __future__ import annotations

import ast
import csv
import datetime as dt
import json
import re
import time
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path.cwd()
INVENTORY = ROOT / "asteroid_lsf_results" / "eso_uves_asteroid_archive_inventory.json"
SOLAR_FIT = ROOT / "asteroid_solar_lsf_fit" / "asteroid_solar_lsf_by_product.csv"
OUT = ROOT / "asteroid_arc_qc1_validation"
OUT.mkdir(exist_ok=True)

DATALINK_URL = "https://archive.eso.org/datalink/links"
QC1_URL = "https://archive.eso.org/bin/qc1_cgi"
HEADERS = {"User-Agent": "UVES-asteroid-arc-QC1-validation/1.0"}
C_KMS = 299792.458
FIELDS = [
    "mjd_obs", "civil_date", "pipefile", "arcfile", "resol_med", "resol_rms",
    "fwhm_med", "nlin_sol", "lambda_central", "ins_mode", "bin", "slit_width", "chip",
]


def fetch(url, timeout=180, retries=4):
    last = None
    for attempt in range(retries):
        try:
            request = urllib.request.Request(url, headers=HEADERS)
            with urllib.request.urlopen(request, timeout=timeout) as response:
                return response.read()
        except Exception as exc:
            last = exc
            if attempt + 1 < retries:
                time.sleep(1.5 * (attempt + 1))
    raise RuntimeError(f"GET failed: {url}: {last}")


def parse_votable(payload):
    root = ET.fromstring(payload)
    ns = {"v": "http://www.ivoa.net/xml/VOTable/v1.3"}
    names = [x.attrib.get("name", f"col{i}") for i, x in enumerate(root.findall(".//v:FIELD", ns))]
    rows = []
    for tr in root.findall(".//v:TR", ns):
        vals = [(x.text or "").strip() for x in tr.findall("v:TD", ns)]
        rows.append(dict(zip(names, vals)))
    return rows


def archive_dp_id(access_url):
    path = urllib.parse.urlparse(str(access_url or "")).path
    value = path.rsplit("/", 1)[-1]
    return re.sub(r"\.fits(?:\.fz|\.Z)?$", "", value, flags=re.I)


def normalize_id(value):
    value = str(value or "").strip().strip("'\"").rsplit("/", 1)[-1]
    return re.sub(r"\.fits(?:\.fz)?$", "", value, flags=re.I).casefold()


def science_arc_associations(raw_dp_id):
    query = urllib.parse.urlencode({
        "ID": f"ivo://eso.org/ID?{raw_dp_id}",
        "eso_download": "calSelector_raw2master",
    })
    url = DATALINK_URL + "?" + query
    rows = parse_votable(fetch(url))
    main = next((x for x in rows if x.get("semantics") == "#this"), {})
    calibrations = [x for x in rows if x.get("semantics") == "#calibration"]
    arcs = []
    for row in calibrations:
        category = str(row.get("eso_category") or "").upper()
        if category.startswith("ARC_LAMP") and "FORM" not in category:
            arcs.append({
                "science_dp_id": raw_dp_id,
                "arc_dp_id": archive_dp_id(row.get("access_url", "")),
                "arc_category": row.get("eso_category", ""),
                "access_url": row.get("access_url", ""),
                "description": row.get("description", ""),
            })
    return {"url": url, "mode_description": main.get("description", ""), "arcs": arcs}


def qc1_day_url(day):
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


def parse_qc1(body, day):
    text = body.decode("utf-8", errors="replace")
    out = []
    for line in text.splitlines():
        line = line.strip()
        if not line or line.startswith("!") or line.startswith("<"):
            continue
        values = line.split()
        if len(values) != len(FIELDS):
            continue
        row = dict(zip(FIELDS, values))
        if row["civil_date"] != day.replace("-", ""):
            continue
        for name in ("mjd_obs", "resol_med", "resol_rms", "fwhm_med",
                     "nlin_sol", "lambda_central", "slit_width"):
            try:
                row[name] = float(row[name]) if row[name].lower() not in {"none", "null", "nan"} else None
            except (AttributeError, ValueError):
                row[name] = None
        row["query_date"] = day
        out.append(row)
    return out


def mjd_to_datetime(value):
    return dt.datetime(1858, 11, 17, tzinfo=dt.timezone.utc) + dt.timedelta(days=float(value))


def main():
    inventory = json.loads(INVENTORY.read_text(encoding="utf-8"))
    with SOLAR_FIT.open(newline="", encoding="utf-8") as stream:
        science_fit_rows = list(csv.DictReader(stream))

    # Only the 11 clean single-night OBs used in the solar fit are included.
    product_by_ob_arm = {}
    for row in science_fit_rows:
        if row.get("status") != "fit_complete":
            continue
        setting = ast.literal_eval(row["setting"])
        arm = "BLUE" if setting.get("blue_central_wavelength_nm") else "RED"
        central_nm = (
            setting.get("blue_central_wavelength_nm")
            if arm == "BLUE" else setting.get("red_central_wavelength_nm")
        )
        row["_science_central_wavelength_A"] = float(central_nm) * 10.0 if central_nm else None
        product_by_ob_arm[(str(row.get("obs_id")), arm)] = row

    raw_science = []
    for row in inventory.get("candidate_rows", []):
        ob_id = str(row.get("ob_id") or "")
        if not ob_id or not row.get("published_log_match_candidates"):
            continue
        if (ob_id, str(row.get("arm_name") or "").upper()) not in product_by_ob_arm:
            continue
        raw_science.append(row)
    # Deduplicate repeated archive rows while preserving one raw DP per arm/OB.
    unique_science = {str(x["dp_id"]): x for x in raw_science}
    raw_science = sorted(unique_science.values(), key=lambda x: x["dp_id"])

    association_rows, arc_map = [], {}
    for science in raw_science:
        try:
            result = science_arc_associations(science["dp_id"])
            for arc in result["arcs"]:
                arc.update({
                    "science_ob_id": str(science.get("ob_id")),
                    "science_arm": str(science.get("arm_name") or "").upper(),
                    "science_object": science.get("object"),
                    "science_exp_start": science.get("exp_start"),
                    "science_slit_width_arcsec": science.get("slit_wid"),
                    "science_programme": science.get("prog_id"),
                    "science_mode_description": result["mode_description"],
                })
                association_rows.append(arc)
                if arc["arc_dp_id"]:
                    arc_map.setdefault(arc["arc_dp_id"], []).append(arc)
        except Exception as exc:
            association_rows.append({
                "science_dp_id": science["dp_id"],
                "science_ob_id": str(science.get("ob_id")),
                "science_arm": science.get("arm_name"),
                "association_error": repr(exc),
            })

    query_days = set()
    for arc_id in arc_map:
        match = re.search(r"(\d{4}-\d{2}-\d{2})T", arc_id)
        if match:
            day = dt.date.fromisoformat(match.group(1))
            query_days.add(day.isoformat())
            query_days.add((day - dt.timedelta(days=1)).isoformat())

    qc_rows, query_log = [], []
    for day in sorted(query_days):
        url = qc1_day_url(day)
        try:
            body = fetch(url, timeout=120)
            rows = parse_qc1(body, day)
            qc_rows.extend(rows)
            query_log.append({
                "query_date": day, "url": url, "http_success": True,
                "bytes": len(body), "row_count": len(rows),
            })
        except Exception as exc:
            query_log.append({
                "query_date": day, "url": url, "http_success": False,
                "row_count": 0, "error": repr(exc),
            })

    qc_by_arc_chip = defaultdict(list)
    for row in qc_rows:
        key = normalize_id(row.get("arcfile"))
        if key:
            qc_by_arc_chip[(key, str(row.get("chip") or "").upper())].append(row)

    comparisons, unmatched = [], []
    for arc_id, parents in sorted(arc_map.items()):
        category = str(parents[0].get("arc_category") or "").upper()
        expected = ["B"] if "BLUE" in category else ["L", "U"]
        matched = []
        for chip in expected:
            matched.extend(qc_by_arc_chip.get((normalize_id(arc_id), chip), []))
        if not matched:
            unmatched.append({
                "arc_dp_id": arc_id, "arc_category": category,
                "science_dp_ids": ";".join(sorted({x["science_dp_id"] for x in parents})),
                "expected_chips": ";".join(expected),
                "reason": "no exact QC1 arcfile plus expected-chip match",
            })
            continue
        for qc in matched:
            qc_r = qc.get("resol_med")
            science_parents = parents
            for parent in science_parents:
                ob_id = parent["science_ob_id"]
                arm = parent["science_arm"]
                fit = product_by_ob_arm.get((ob_id, arm))
                if not fit:
                    continue
                science_fwhm = float(fit["median_fwhm_km_s"])
                qc_fwhm = C_KMS / qc_r if qc_r and qc_r > 0 else None
                science_slit = float(parent.get("science_slit_width_arcsec") or "nan")
                qc_slit = qc.get("slit_width")
                science_central = fit.get("_science_central_wavelength_A")
                qc_central = qc.get("lambda_central")
                setup_compatible = bool(
                    science_slit == science_slit and qc_slit is not None
                    and abs(science_slit - qc_slit) <= 0.05
                    and science_central is not None and qc_central is not None
                    and abs(science_central - qc_central) <= 10.0
                )
                comparisons.append({
                    "science_dp_id": parent["science_dp_id"],
                    "science_ob_id": ob_id,
                    "science_object": parent["science_object"],
                    "science_programme": parent["science_programme"],
                    "science_arm": arm,
                    "science_exp_start": parent["science_exp_start"],
                    "science_slit_width_arcsec": parent["science_slit_width_arcsec"],
                    "science_central_wavelength_A": science_central,
                    "science_fwhm_km_s": science_fwhm,
                    "science_resolving_power": float(fit["median_resolving_power"]),
                    "arc_dp_id": arc_id,
                    "arc_category": parent["arc_category"],
                    "qc1_arcfile": qc.get("arcfile"),
                    "qc1_pipefile": qc.get("pipefile"),
                    "qc1_chip": qc.get("chip"),
                    "qc1_mjd_obs": qc.get("mjd_obs"),
                    "qc1_utc_timestamp": mjd_to_datetime(qc["mjd_obs"]).isoformat() if qc.get("mjd_obs") else None,
                    "qc1_central_wavelength_A": qc.get("lambda_central"),
                    "qc1_mode": qc.get("ins_mode"),
                    "qc1_binning": qc.get("bin"),
                    "qc1_slit_width_arcsec": qc.get("slit_width"),
                    "qc1_resolving_power": qc_r,
                    "qc1_fwhm_km_s": qc_fwhm,
                    "science_to_qc1_fwhm_ratio": science_fwhm / qc_fwhm if qc_fwhm else None,
                    "setup_compatible": setup_compatible,
                    "qc1_fwhm_pixels": qc.get("fwhm_med"),
                    "qc1_nlin_sol": qc.get("nlin_sol"),
                })

    def write_csv(name, rows):
        if not rows:
            return
        fields = list(dict.fromkeys(k for row in rows for k in row))
        with (OUT / name).open("w", newline="", encoding="utf-8") as stream:
            writer = csv.DictWriter(stream, fieldnames=fields)
            writer.writeheader()
            writer.writerows(rows)

    write_csv("asteroid_science_raw_arc_associations.csv", association_rows)
    write_csv("asteroid_direct_qc1_science_lsf_comparison.csv", comparisons)
    write_csv("asteroid_unmatched_raw_arcs.csv", unmatched)

    setup_rows = [x for x in comparisons if x.get("setup_compatible")]
    direct_arc_ids = {row["arc_dp_id"] for row in comparisons}
    import statistics
    summary = {
        "status": "complete",
        "science_raw_exposures": len(raw_science),
        "unique_raw_arc_ids": len(arc_map),
        "qc1_query_days": len(query_days),
        "qc1_rows": len(qc_rows),
        "qc1_days_with_rows": sum(x["row_count"] > 0 for x in query_log),
        "arcs_with_direct_arcfile_chip_match": len(direct_arc_ids),
        "arcs_without_direct_match": len(unmatched),
        "science_arc_comparison_rows": len(comparisons),
        "setup_compatible_comparison_rows": len(setup_rows),
        "setup_compatible_unique_arc_ids": len({x["arc_dp_id"] for x in setup_rows}),
        "comparison_by_arm": {
            arm: {
                "n": sum(x["science_arm"] == arm for x in setup_rows),
                "unique_science_exposures": len({x["science_dp_id"] for x in setup_rows if x["science_arm"] == arm}),
                "unique_arc_ids": len({x["arc_dp_id"] for x in setup_rows if x["science_arm"] == arm}),
                "median_science_fwhm_km_s": statistics.median(
                    x["science_fwhm_km_s"] for x in setup_rows if x["science_arm"] == arm
                ) if any(x["science_arm"] == arm for x in setup_rows) else None,
                "median_qc1_fwhm_km_s": statistics.median(
                    x["qc1_fwhm_km_s"] for x in setup_rows
                    if x["science_arm"] == arm and x["qc1_fwhm_km_s"] is not None
                ) if any(x["science_arm"] == arm and x["qc1_fwhm_km_s"] is not None for x in setup_rows) else None,
                "median_science_to_qc1_fwhm_ratio": statistics.median(
                    x["science_to_qc1_fwhm_ratio"] for x in setup_rows
                    if x["science_arm"] == arm and x["science_to_qc1_fwhm_ratio"] is not None
                ) if any(x["science_arm"] == arm and x["science_to_qc1_fwhm_ratio"] is not None for x in setup_rows) else None,
            } for arm in ("BLUE", "RED")
        },
        "query_log": query_log,
        "limitations": [
            "The primary comparison uses only non-FORM ARC_LAMP rows with exact QC1 arcfile identity, expected chip, matching slit width, and matching central wavelength.",
            "QC1 resolving power is an arc-lamp scalar diagnostic; it does not encode the full non-Gaussian line profile.",
            "A DataLink association identifies the archive-linked raw arc, but not necessarily every intermediate processed calibration applied by the pipeline.",
            "The science FWHM comes from Phase-3 extracted/resampled asteroid spectra and is measured against the independent IAG solar flux atlas.",
            "The red science product spans both red chips; chip-specific QC1 comparisons should be interpreted by wavelength coverage, not pooled blindly.",
        ],
    }
    (OUT / "asteroid_arc_qc1_validation_summary.json").write_text(
        json.dumps(summary, indent=2, allow_nan=False), encoding="utf-8"
    )
    print(json.dumps({
        "status": summary["status"],
        "science_raw_exposures": summary["science_raw_exposures"],
        "unique_raw_arc_ids": summary["unique_raw_arc_ids"],
        "qc1_rows": summary["qc1_rows"],
        "arcs_with_direct_match": summary["arcs_with_direct_arcfile_chip_match"],
        "comparison_rows": summary["science_arc_comparison_rows"],
        "by_arm": summary["comparison_by_arm"],
    }, indent=2))


if __name__ == "__main__":
    main()
