#!/usr/bin/env python3
"""Join provenance-linked raw UVES arcs to QC1 by arcfile, with MJD fallback."""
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


def normalize_arcfile(value) -> str:
    """Normalize QC1 arcfile and archive DP.ID values for exact comparison."""
    raw = str(value or "").strip().strip("'\\\"")
    if not raw or raw.upper() in {"NULL", "NONE", "NAN"}:
        return ""
    raw = raw.rsplit("/", 1)[-1]
    for suffix in (".fits.fz", ".fits"):
        if raw.lower().endswith(suffix):
            raw = raw[:-len(suffix)]
            break
    return raw.casefold()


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
                row["_arcfile"] = normalize_arcfile(row.get("arcfile", ""))
                key = (raw_mjd, row.get("civil_date"), day, row.get("arcfile"),
                       row.get("pipefile"), row.get("chip"), row.get("ins_mode"),
                       row.get("lambda_central"), row.get("bin"), row.get("slit_width"))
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

    # Prefer an exact QC1 arcfile -> raw archive DP.ID join where available.
    # Each red arc can yield two separate QC1 chip records (L and U).
    arc_lookup = defaultdict(list)
    for dp_id in arcs:
        normalized = normalize_arcfile(dp_id)
        if normalized:
            arc_lookup[normalized].append(dp_id)

    direct_rows_by_arc = defaultdict(list)
    all_arcfile_hits_by_arc = defaultdict(list)
    for qc_row in qc_rows:
        normalized = qc_row.get("_arcfile", "")
        if not normalized:
            continue
        for dp_id in arc_lookup.get(normalized, []):
            all_arcfile_hits_by_arc[dp_id].append(qc_row)
            expected = ["B"] if "BLUE" in arcs[dp_id]["category"].upper() else ["L", "U"]
            if str(qc_row.get("chip", "")).upper() in expected:
                direct_rows_by_arc[dp_id].append(qc_row)

    direct_arc_ids = set(direct_rows_by_arc)
    direct_match_rows = []
    direct_by_arc_rows = []
    direct_category_counts = defaultdict(Counter)
    for dp_id, arc in sorted(arcs.items()):
        expected = ["B"] if "BLUE" in arc["category"].upper() else ["L", "U"]
        hits = all_arcfile_hits_by_arc.get(dp_id, [])
        compatible = direct_rows_by_arc.get(dp_id, [])
        incompatible = [
            row for row in hits
            if str(row.get("chip", "")).upper() not in expected
        ]
        for row in compatible:
            offset = (row["_time"] - dp_time(dp_id)).total_seconds()
            direct_match_rows.append({
                "arc_dp_id": dp_id,
                "arc_category": arc["category"],
                "science_parent_count": len(arc["parents"]),
                "science_parent_dp_ids": ";".join(sorted(arc["parents"])),
                "qc1_arcfile": row.get("arcfile", ""),
                "qc1_pipefile": row.get("pipefile", ""),
                "qc1_chip": row.get("chip", ""),
                "qc1_mjd_obs": row.get("mjd_obs", ""),
                "qc1_utc_timestamp": row["_time"].isoformat(),
                "qc1_mjd_quantization_seconds": round(row["_precision_s"], 6),
                "qc1_timestamp_offset_seconds": round(offset, 6),
                "qc1_mode": row.get("ins_mode", ""),
                "qc1_central_wavelength_A": row.get("lambda_central", ""),
                "qc1_binning": row.get("bin", ""),
                "qc1_slit_width_arcsec": row.get("slit_width", ""),
                "qc1_resolving_power": row.get("resol_med", ""),
                "qc1_resolving_power_rms": row.get("resol_rms", ""),
                "qc1_fwhm_pixels": row.get("fwhm_med", ""),
                "qc1_nlin_sol": row.get("nlin_sol", ""),
                "match_basis": "exact normalized QC1 arcfile == raw archive DP.ID",
            })
        signatures = sorted({
            "|".join(str(row.get(k, "")) for k in (
                "ins_mode", "lambda_central", "bin", "slit_width", "chip"
            ))
            for row in compatible
        })
        if compatible:
            status = "exact_arcfile_and_expected_chip"
        elif hits:
            status = "exact_arcfile_but_no_expected_chip"
        else:
            status = "no_non_null_arcfile_match"
        direct_by_arc_rows.append({
            "arc_dp_id": dp_id,
            "arc_category": arc["category"],
            "science_parent_count": len(arc["parents"]),
            "expected_qc1_chips": ";".join(expected),
            "qc1_arcfile_rows": len(hits),
            "compatible_qc1_chip_rows": len(compatible),
            "incompatible_qc1_chip_rows": len(incompatible),
            "matched_qc1_chips": ";".join(sorted({
                str(row.get("chip", "")) for row in compatible
            })),
            "qc1_setup_signatures": ";".join(signatures),
            "direct_match_status": status,
        })
        direct_category_counts[arc["category"]]["raw_arc_ids"] += 1
        direct_category_counts[arc["category"]]["direct_arc_ids"] += int(bool(compatible))
        direct_category_counts[arc["category"]]["direct_qc1_chip_rows"] += len(compatible)

    def write_rows(filename, rows, fallback_fields):
        fields = list(rows[0].keys()) if rows else fallback_fields
        with (OUT / filename).open("w", newline="", encoding="utf-8") as handle:
            writer = csv.DictWriter(handle, fieldnames=fields)
            writer.writeheader()
            writer.writerows(rows)

    write_rows(
        "arc_qc1_direct_arcfile_matches.csv",
        direct_match_rows,
        ["arc_dp_id", "arc_category", "qc1_arcfile", "qc1_chip", "match_basis"],
    )
    write_rows(
        "arc_qc1_direct_arcfile_by_arc.csv",
        direct_by_arc_rows,
        ["arc_dp_id", "arc_category", "direct_match_status"],
    )

    fallback_arc_ids = set(arcs) - direct_arc_ids
    direct_summary = {
        "title": "Direct QC1 arcfile join for provenance-linked ESO UVES raw arcs",
        "unique_raw_arc_dp_ids": len(arcs),
        "qc1_rows_with_non_null_arcfile": sum(bool(row.get("_arcfile")) for row in qc_rows),
        "unique_non_null_qc1_arcfile_ids": len({
            row["_arcfile"] for row in qc_rows if row.get("_arcfile")
        }),
        "arcs_with_exact_arcfile_and_expected_chip": len(direct_arc_ids),
        "arcs_with_arcfile_but_no_expected_chip": sum(
            bool(all_arcfile_hits_by_arc.get(dp_id)) and not bool(direct_rows_by_arc.get(dp_id))
            for dp_id in arcs
        ),
        "arcs_requiring_timestamp_fallback": len(fallback_arc_ids),
        "direct_qc1_arcfile_chip_rows": len(direct_match_rows),
        "direct_matches_by_arc_category": {
            key: dict(value) for key, value in direct_category_counts.items()
        },
        "interpretation": (
            "Populated QC1 arcfile identifiers are normalized and joined directly to raw archive DP.IDs. "
            "Red arcs may have separate L and U chip rows. Only arcs without a direct arcfile plus expected-chip "
            "match are sent to timestamp-and-chip fallback. This does not prove which arc was ultimately used "
            "in the SQUAD science reduction."
        ),
        "limitations": [
            "Some early QC1 uves_wave records return NULL for arcfile and pipefile; those cannot be directly joined.",
            "The direct identifier establishes the QC1 row's raw arc identity, not that the arc was the only calibration used by the science pipeline.",
            "QC1 setup values are retained per chip and should be checked against raw arc headers before constructing an LSF model.",
            "QC1 resolving power and FWHM remain arc-lamp diagnostics, not the effective extracted/coadded SQUAD science LSF.",
        ],
    }
    (OUT / "arc_qc1_direct_arcfile_summary.json").write_text(
        json.dumps(direct_summary, indent=2)
    )

    matched = []
    class_counts = Counter()
    category_counts = defaultdict(Counter)
    per_day = defaultdict(Counter)
    for dp_id in sorted(fallback_arc_ids):
        arc = arcs[dp_id]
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
            "qc1_arcfile": chosen.get("arcfile", "") if chosen else "",
            "qc1_pipefile": chosen.get("pipefile", "") if chosen else "",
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
        "title": "Timestamp- and chip-compatibility fallback for ESO UVES raw arcs with no direct QC1 arcfile join",
        "unique_raw_arc_dp_ids": len(arcs),
        "unique_fallback_arc_dp_ids": len(fallback_arc_ids),
        "unique_qc1_rows_used": len(qc_rows),
        "direct_arcfile_summary": direct_summary,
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
            "This file is a fallback analysis only for arcs without a direct QC1 arcfile and expected-chip join. "
            "A high-precision timestamp/chip coincidence is strong temporal evidence; broader time windows are "
            "proximity matches only. Matching uses UTC reconstructed from MJD, not the QC1 civil_date label. "
            "Use arc_qc1_direct_arcfile_matches.csv as the primary identity evidence where arcfile is populated."
        ),
        "limitations": [
            "Timestamp quantization is inferred from the number of decimal places in the exported MJD value; it is a reporting-resolution estimate, not a formal QC1 uncertainty.",
            "QC1 MJD values reported to three decimal places have an 86.4-second step and cannot establish sub-minute identity. Coarse nominal time differences are labeled separately.",
            "The category-to-chip mapping uses the raw exposure arm (blue to B; red to L/U); the association CSV does not expose the full raw arc setup.",
            "Timestamp fallback does not establish a direct archive identifier join and should not be counted as exact identity evidence.",
            "QC1 resolving power/FWHM are arc-lamp diagnostics, not the effective extracted/coadded SQUAD science LSF.",
            "A timestamp coincidence associates a QC1 measurement with an observation time; it does not establish that the arc was the only or exact calibration product used by the science reduction.",
        ],
    }
    (OUT / "arc_qc1_timestamp_match_summary.json").write_text(json.dumps(report, indent=2))
    print("UVES_ARC_QC1_DIRECT_ARCFILE=" + json.dumps({
        "unique_raw_arc_dp_ids": direct_summary["unique_raw_arc_dp_ids"],
        "arcs_with_exact_arcfile_and_expected_chip": direct_summary["arcs_with_exact_arcfile_and_expected_chip"],
        "arcs_with_arcfile_but_no_expected_chip": direct_summary["arcs_with_arcfile_but_no_expected_chip"],
        "arcs_requiring_timestamp_fallback": direct_summary["arcs_requiring_timestamp_fallback"],
        "direct_qc1_arcfile_chip_rows": direct_summary["direct_qc1_arcfile_chip_rows"],
    }), flush=True)
    print("UVES_ARC_QC1_TIMESTAMP_FALLBACK=" + json.dumps({
        "unique_raw_arc_dp_ids": report["unique_fallback_arc_dp_ids"],
        "unique_qc1_rows_used": report["unique_qc1_rows_used"],
        "match_class_counts": report["match_class_counts"],
    }), flush=True)


if __name__ == "__main__":
    main()
