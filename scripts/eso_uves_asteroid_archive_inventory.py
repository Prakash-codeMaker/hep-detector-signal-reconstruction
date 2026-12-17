#!/usr/bin/env python3
"""Inventory published UVES asteroid observations for an independent LSF check.

This is an archive-discovery stage only. It does not claim that a matching raw
exposure has been downloaded, reduced, or validated until those steps complete.
"""
from __future__ import annotations

import csv
import json
import os
from pathlib import Path

import pyvo

TAP_URL = "https://archive.eso.org/tap_obs"
OUT = Path("asteroid_lsf_results")
TARGETS = {
    "IRIS": [
        ("2006-12-19", "2006-12-27"),
        ("2012-03-29", "2012-04-02"),
    ],
    "CERES": [
        ("2010-10-30", "2010-11-04"),
        ("2011-10-31", "2011-11-03"),
    ],
    "EROS": [("2012-03-27", "2012-04-01")],
}
PUBLISHED_LOG = [
    ("IRIS", "2006-12-19", 300, 0.6, 81592),
    ("IRIS", "2006-12-23", 300, 0.6, 82215),
    ("IRIS", "2006-12-24", 300, 0.6, 81523),
    ("IRIS", "2006-12-25", 300, 0.6, 81381),
    ("IRIS", "2006-12-26", 450, 0.6, 81479),
    ("IRIS", "2012-03-29", 600, 0.8, 59107),
    ("IRIS", "2012-03-30", 600, 0.8, 59151),
    ("IRIS", "2012-03-31", 600, 0.8, 58439),
    ("IRIS", "2012-04-01", 600, 0.8, 58538),
    ("CERES", "2011-10-31", 180, 0.8, 57897),
    ("CERES", "2011-10-31", 180, 0.8, 57810),
    ("CERES", "2011-11-01", 180, 0.8, 62204),
    ("CERES", "2010-10-30", 180, 0.8, 60828),
    ("CERES", "2010-11-01", 180, 0.7, 60621),
    ("CERES", "2010-11-03", 180, 0.8, 60415),
    ("EROS", "2012-03-27", 600, 0.8, 58852),
    ("EROS", "2012-03-28", 600, 0.8, 58535),
    ("EROS", "2012-03-29", 600, 0.8, 58841),
    ("EROS", "2012-03-31", 600, 0.8, 57681),
]


def main() -> None:
    OUT.mkdir(exist_ok=True)
    tap = pyvo.dal.TAPService(TAP_URL)
    schema = tap.search(
        "SELECT column_name FROM TAP_SCHEMA.columns "
        "WHERE table_name='ist.uves' ORDER BY column_name"
    ).to_table()
    columns = {str(x).lower() for x in schema["column_name"]}
    required = {"dp_id", "object", "exp_start"}
    missing = required - columns
    if missing:
        raise RuntimeError(f"ist.uves schema missing required columns: {sorted(missing)}")

    preferred = [
        "dp_id", "object", "date_obs", "exp_start", "exptime", "prog_id",
        "dpr_catg", "dpr_type", "dp_cat", "dp_type", "ins_mode", "ins_wlen", "grat_wlen",
        "ins_slit1_name", "ins_slit1_wid", "ins_slit1_width", "slit_wid", "arm_name",
        "det_win1_binx", "det_win1_biny", "ob_id", "ob_name", "tpl_id", "tpl_expno",
        "tpl_nexp", "airmass", "seeing", "access_url", "datalink_url",
    ]
    selected = [x for x in preferred if x in columns]
    select_sql = ", ".join(selected)
    start, end = "2006-12-18", "2012-04-03"
    query = (
        f"SELECT TOP 2000 {select_sql} FROM ist.uves "
        f"WHERE exp_start BETWEEN '{start}' AND '{end}' "
        "AND (object LIKE '%IRIS%' OR object LIKE '%CERES%' OR object LIKE '%EROS%') "
        "ORDER BY exp_start"
    )
    result = tap.search(query, maxrec=2000).to_table()
    rows = []
    for row in result:
        item = {}
        for name in result.colnames:
            value = row[name]
            if hasattr(value, "iso"):
                value = value.iso
            elif hasattr(value, "item"):
                value = value.item()
            item[name] = None if str(value) in {"", "--", "masked"} else str(value)
        obj = (item.get("object") or "").upper()
        target = next((name for name in TARGETS if name in obj), "UNCLASSIFIED")
        item["matched_target"] = target
        item["published_date_window_candidate"] = target in TARGETS and any(
            lo <= (item.get("exp_start") or "")[:10] <= hi
            for lo, hi in TARGETS[target]
        )
        item["published_log_match_candidates"] = []
        try:
            obs_date = (item.get("exp_start") or "")[:10]
            obs_exptime = float(item.get("exptime") or "nan")
            obs_slit = float(item.get("slit_wid") or "nan")
            for ref in PUBLISHED_LOG:
                rt, rd, rexp, rslit, rres = ref
                if rt != target or rd != obs_date or abs(obs_exptime - rexp) > 1.5:
                    continue
                item["published_log_match_candidates"].append({
                    "target": rt, "date": rd, "exptime_s": rexp,
                    "slit_arcsec": rslit, "published_R": rres,
                    "archive_slit_arcsec": obs_slit if obs_slit == obs_slit else None,
                    "slit_match": bool(obs_slit == obs_slit and abs(obs_slit - rslit) <= 0.05)
                })
        except (TypeError, ValueError):
            pass
        rows.append(item)

    with (OUT / "eso_uves_asteroid_archive_candidates.csv").open(
        "w", newline="", encoding="utf-8"
    ) as stream:
        fields = list(dict.fromkeys(k for row in rows for k in row))
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)

    # Independently search ESO Phase-3 reduced spectra. This can reveal whether
    # pipeline-extracted products are available without reconstructing them from raw frames.
    obscore_columns = tap.search(
        "SELECT column_name FROM TAP_SCHEMA.columns "
        "WHERE table_name='ivoa.ObsCore' ORDER BY column_name"
    ).to_table()
    obscore_available = {str(x).lower() for x in obscore_columns["column_name"]}
    obscore_preferred = [
        "dp_id", "obs_publisher_did", "target_name", "instrument_name",
        "dataproduct_type", "obs_collection", "obs_id", "t_min", "t_max",
        "em_min", "em_max", "snr", "access_url"
    ]
    obscore_selected = [x for x in obscore_preferred if x in obscore_available]
    obscore_rows = []
    if {"target_name", "instrument_name"}.issubset(obscore_available):
        obs_query = (
            f"SELECT TOP 1000 {', '.join(obscore_selected)} FROM ivoa.ObsCore "
            "WHERE instrument_name='UVES' AND "
            "(target_name LIKE '%IRIS%' OR target_name LIKE '%CERES%' OR target_name LIKE '%EROS%')"
        )
        obs_table = tap.search(obs_query, maxrec=1000).to_table()
        for row in obs_table:
            record = {}
            for name in obs_table.colnames:
                value = row[name]
                if hasattr(value, "iso"):
                    value = value.iso
                elif hasattr(value, "item"):
                    value = value.item()
                record[name] = None if str(value) in {"", "--", "masked"} else str(value)
            obscore_rows.append(record)
    else:
        obs_query = None

    # Link Phase-3 reduced spectra to the raw science OBs by the shared ESO
    # observation-block identifier. This is stronger than object/date coincidence.
    raw_ob_by_id = {}
    for raw in rows:
        obid = str(raw.get("ob_id") or "")
        if obid:
            raw_ob_by_id.setdefault(obid, []).append(raw)
    obscore_joined = []
    for product in obscore_rows:
        obs_id = str(product.get("obs_id") or "")
        linked_raw = raw_ob_by_id.get(obs_id, [])
        if linked_raw:
            obscore_joined.append({
                "phase3_dp_id": product.get("dp_id"),
                "phase3_target": product.get("target_name"),
                "phase3_obs_id": obs_id,
                "phase3_snr": product.get("snr"),
                "phase3_em_min_m": product.get("em_min"),
                "phase3_em_max_m": product.get("em_max"),
                "phase3_access_url": product.get("access_url"),
                "raw_dp_ids": [x.get("dp_id") for x in linked_raw],
                "raw_arms": [x.get("arm_name") for x in linked_raw],
                "raw_targets": sorted({x.get("object") for x in linked_raw}),
                "raw_programmes": sorted({x.get("prog_id") for x in linked_raw}),
                "raw_slit_widths": sorted({x.get("slit_wid") for x in linked_raw}),
                "raw_exposure_times_s": sorted({x.get("exptime") for x in linked_raw}),
            })

    summary = {
        "status": "archive_inventory_complete",
        "tap_service": TAP_URL,
        "table": "ist.uves",
        "query": query,
        "schema_columns": sorted(columns),
        "returned_rows": len(rows),
        "target_counts": {
            name: sum(x["matched_target"] == name for x in rows)
            for name in TARGETS
        },
        "published_reference_exposures": len(PUBLISHED_LOG),
        "date_window_candidates": sum(bool(x["published_date_window_candidate"]) for x in rows),
        "candidate_rows": rows,
        "published_log_match_candidate_rows": sum(bool(x["published_log_match_candidates"]) for x in rows),
        "published_log_match_candidate_counts_by_target": {name: sum(x["matched_target"] == name and bool(x["published_log_match_candidates"]) for x in rows) for name in TARGETS},
        "obscore_query": obs_query,
        "obscore_returned_rows": len(obscore_rows),
        "obscore_columns": sorted(obscore_available),
        "obscore_candidate_rows": obscore_rows,
        "obscore_raw_obid_join_count": len(obscore_joined),
        "obscore_raw_obid_joined_products": obscore_joined,
        "published_log": [
            {"target": t, "date": d, "exptime_s": e, "slit_arcsec": s,
             "published_R": r}
            for t, d, e, s, r in PUBLISHED_LOG
        ],
        "limitations": [
            "Object-name and date matches are archive candidates; the additional Phase-3 obs_id to raw ob_id join establishes observation-block identity, not necessarily an individual exposure identity when an OB contains multiple exposures.",
            "The archive query must be checked against exposure start times, exposure duration, slit, setting, and observing metadata.",
            "No spectra have been downloaded or reduced by this inventory step.",
            "Published-log matches based on date, object, exposure duration, and optional slit width remain candidate matches; they are not exact exposure identity matches without a published timestamp or OB identifier.",
            "Asteroid reflected sunlight is a dense solar-line reference, but asteroid rotational velocity, solar illumination geometry, tellurics, and intrinsic solar line profiles must be handled in the forward model.",
            "The published asteroid programme may have different slit illumination and seeing from the quasar data; this is an external cross-check, not an automatic transfer calibration.",
        ],
    }
    (OUT / "eso_uves_asteroid_archive_inventory.json").write_text(
        json.dumps(summary, indent=2, default=str), encoding="utf-8"
    )
    print(json.dumps({
        "status": summary["status"],
        "returned_rows": len(rows),
        "target_counts": summary["target_counts"],
        "date_window_candidates": summary["date_window_candidates"],
        "columns": selected,
    }, indent=2))


if __name__ == "__main__":
    main()
