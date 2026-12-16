#!/usr/bin/env python3
"""Match provenance-linked raw UVES arc timestamps to QC1 uves_wave MJD rows."""
from __future__ import annotations

import ast
import csv
import datetime as dt
import json
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path.cwd()
ASSOCIATIONS = ROOT / "uves_lsf_results" / "calibration_associations.csv"
QC1_FILES = [
    ROOT / "qc1_results" / "uves_qc1_date_matched_rows.csv",
    ROOT / "qc1_arc_results" / "uves_qc1_arc_date_matched_rows.csv",
]
OUT = ROOT / "qc1_arc_results"
OUT.mkdir(parents=True, exist_ok=True)
MJD_EPOCH = dt.datetime(1858, 11, 17, tzinfo=dt.timezone.utc)


def dp_time(dp_id: str) -> dt.datetime:
    value = dp_id.split("UVES.", 1)[1]
    return dt.datetime.fromisoformat(value).replace(tzinfo=dt.timezone.utc)


def mjd_time(value: float) -> dt.datetime:
    return MJD_EPOCH + dt.timedelta(days=value)


def decimal_places(value) -> int:
    raw = str(value).strip().lower()
    if "e" in raw:
        raw = f"{float(value):.12f}".rstrip("0").rstrip(".")
    return len(raw.partition(".")[2]) if "." in raw else 0


def main():
    arcs = {}
    with ASSOCIATIONS.open(newline="", encoding="utf-8") as handle:
        for association in csv.DictReader(handle):
            parent = association.get("raw_dp_id", "")
            items = ast.literal_eval(association.get("raw_arc_exposures") or "[]")
            for item in items:
                dp_id = item.get("dp_id")
                if not dp_id:
                    continue
                record = arcs.setdefault(dp_id, {
                    "dp_id": dp_id, "category": item.get("eso_category", ""), "parents": set()
                })
                record["parents"].add(parent)

    qc_rows, seen = [], set()
    for path in QC1_FILES:
        if not path.exists():
            continue
        with path.open(newline="", encoding="utf-8") as handle:
            for row in csv.DictReader(handle):
                try:
                    raw_mjd = str(row["mjd_obs"])
                    mjd = float(raw_mjd)
                    timestamp = mjd_time(mjd)
                except (KeyError, TypeError, ValueError, OverflowError):
                    continue
                # Do not use QC1 civil_date/source_date for time matching:
                # MJD UTC date is often one calendar day later.
                day = timestamp.date().isoformat()
                key = (raw_mjd, row.get("civil_date"), day, row.get("chip"),
                       row.get("ins_mode"), row.get("lambda_central"),
                       row.get("bin"), row.get("slit_width"))
                if key in seen:
                    continue
                seen.add(key)
                row["_mjd"] = mjd
                row["_time"] = timestamp
                row["_utc_day"] = day
                row["_precision_s"] = 86400.0 * (10.0 ** (-decimal_places(raw_mjd)))
                qc_rows.append(row)

    by_day_chip = defaultdict(list)
    for row in qc_rows:
        by_day_chip[(row["_utc_day"], row.get("chip", ""))].append(row)

    matched = []
    class_counts = Counter()
    category_counts = defaultdict(Counter)
    per_day = defaultdict(Counter)
    for dp_id, arc in sorted(arcs.items()):
        timestamp = dp_time(dp_id)
        day = timestamp.date().isoformat()
        category = arc["category"]
        expected_chips = ["B"] if "BLUE" in category.upper() else ["L", "U"]
        candidates = [
            row for chip in expected_chips
            for row in by_day_chip.get((day, chip), [])
        ]
        any_day = [
            row for (candidate_day, _chip), items in by_day_chip.items()
            if candidate_day == day for row in items
        ]
        candidates.sort(key=lambda row: abs((row["_time"] - timestamp).total_seconds()))
        any_day.sort(key=lambda row: abs((row["_time"] - timestamp).total_seconds()))
        chosen = candidates[0] if candidates else None
        delta = abs((chosen["_time"] - timestamp).total_seconds()) if chosen else None
        precision_s = chosen["_precision_s"] if chosen else None
        high_precision = bool(chosen and precision_s <= 0.1 and delta <= 0.02)

        if high_precision:
            match_class = "timestamp_chip_coincident"
        elif chosen and precision_s <= 0.1 and delta <= 300.0:
            match_class = "precision_resolved_within_5_minutes_chip_compatible"
        elif chosen and precision_s > 0.1 and delta <= 60.0:
            match_class = "coarse_mjd_nominal_under_60_seconds_chip_compatible"
        elif chosen and precision_s > 0.1 and delta <= 300.0:
            match_class = "coarse_mjd_nominal_within_5_minutes_chip_compatible"
        elif chosen:
            match_class = "same_date_chip_compatible_only"
        elif any_day:
            match_class = "same_date_but_no_expected_chip"
        else:
            match_class = "no_qc1_row_on_arc_utc_date"

        nearest_any = chosen if chosen is not None else (any_day[0] if any_day else None)
        row = {
            "arc_dp_id": dp_id,
            "arc_category": category,
            "science_parent_count": len(arc["parents"]),
            "science_parent_dp_ids": ";".join(sorted(arc["parents"])),
            "arc_timestamp_utc": timestamp.isoformat(),
            "arc_date_utc": day,
            "expected_qc1_chip": ";".join(expected_chips),
            "match_class": match_class,
            "nearest_compatible_qc1_mjd": chosen.get("mjd_obs", "") if chosen else "",
            "nearest_compatible_qc1_utc": chosen["_time"].isoformat() if chosen else "",
            "absolute_timestamp_difference_seconds": round(delta, 6) if delta is not None else "",
            "qc1_mjd_quantization_seconds": round(precision_s, 6) if precision_s is not None else "",
            "qc1_civil_date_label": chosen.get("civil_date", "") if chosen else "",
            "qc1_source_query_date": chosen.get("source_date", "") if chosen else "",
            "qc1_chip": chosen.get("chip", "") if chosen else "",
            "qc1_mode": chosen.get("ins_mode", "") if chosen else "",
            "qc1_central_wavelength_A": chosen.get("lambda_central", "") if chosen else "",
            "qc1_binning": chosen.get("bin", "") if chosen else "",
            "qc1_slit_width_arcsec": chosen.get("slit_width", "") if chosen else "",
            "qc1_resolving_power": chosen.get("resol_med", "") if chosen else "",
            "qc1_resolving_power_rms": chosen.get("resol_rms", "") if chosen else "",
            "qc1_fwhm_pixels": chosen.get("fwhm_med", "") if chosen else "",
            "qc1_nlin_sol": chosen.get("nlin_sol", "") if chosen else "",
            "nearest_any_chip_qc1_mjd": nearest_any.get("mjd_obs", "") if nearest_any else "",
            "nearest_any_chip": nearest_any.get("chip", "") if nearest_any else "",
        }
        matched.append(row)
        class_counts[match_class] += 1
        category_counts[category][match_class] += 1
        per_day[day][match_class] += 1

    fields = list(matched[0].keys()) if matched else ["arc_dp_id", "match_class"]
    with (OUT / "arc_qc1_timestamp_matches.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(matched)

    report = {
        "title": "Timestamp- and chip-compatibility match of ESO UVES raw arcs to QC1 uves_wave rows",
        "unique_raw_arc_dp_ids": len(arcs),
        "unique_qc1_rows_used": len(qc_rows),
        "match_class_counts": dict(class_counts),
        "category_match_class_counts": {key: dict(value) for key, value in category_counts.items()},
        "per_arc_utc_date_match_class_counts": {
            key: dict(value) for key, value in sorted(per_day.items())
        },
        "criteria": {
            "blue_raw_arc_categories": "QC1 chip B",
            "red_raw_arc_categories": "QC1 chip L or U",
            "timestamp_chip_coincident": "absolute DP.ID timestamp–MJD difference <= 0.02 seconds and printed-MJD quantization step <= 0.1 seconds",
            "precision_resolved_within_5_minutes_chip_compatible": "0.02 < absolute time difference <= 300 seconds, with printed-MJD quantization step <= 0.1 seconds",
            "coarse_mjd_nominal_under_60_seconds_chip_compatible": "reported MJD central-value difference <= 60 seconds but printed-MJD quantization step > 0.1 seconds; this is not sub-minute-resolved",
            "coarse_mjd_nominal_within_5_minutes_chip_compatible": "reported MJD central-value difference <= 300 seconds but printed-MJD quantization step > 0.1 seconds; nominal proximity only",
            "same_date_chip_compatible_only": "same MJD-derived UTC date and expected chip, but reported timestamp difference > 300 seconds",
        },
        "interpretation": (
            "A high-precision timestamp/chip coincidence is strong evidence that the QC1 row describes "
            "the raw arc observation named by the archive DP.ID timestamp. It is not a direct DP.ID join: "
            "the selected QC1 fields do not expose the archive DP.ID. Broader time windows are proximity "
            "matches only. QC1 civil_date is retained as a label, but matching uses the UTC date derived from MJD."
        ),
        "limitations": [
            "Timestamp quantization is inferred from the number of decimal places in the exported MJD value; it is a reporting-resolution estimate, not a formal QC1 uncertainty.",
            "QC1 MJD values reported to three decimal places have an 86.4-second step and cannot establish sub-minute identity. Coarse nominal time differences are labeled separately.",
            "The category-to-chip mapping uses the raw exposure arm (blue to B; red to L/U); the association CSV does not expose the full raw arc setup.",
            "QC1 resolving power/FWHM are arc-lamp diagnostics, not the effective extracted/coadded SQUAD science LSF.",
            "A timestamp coincidence associates a QC1 measurement with an observation time; it does not establish that the arc was the only or exact calibration product used by the science reduction.",
        ],
    }
    (OUT / "arc_qc1_timestamp_match_summary.json").write_text(json.dumps(report, indent=2))
    print("UVES_ARC_QC1_TIMESTAMP_MATCH=" + json.dumps({
        "unique_raw_arc_dp_ids": report["unique_raw_arc_dp_ids"],
        "unique_qc1_rows_used": report["unique_qc1_rows_used"],
        "match_class_counts": report["match_class_counts"],
    }), flush=True)


if __name__ == "__main__":
    main()
