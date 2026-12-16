#!/usr/bin/env python3
"""Analyse original per-exposure SQUAD UVES LINE_TABLE products.

The SQUAD DR1 reduction archive preserves the CPL line tables and the
WCALIB_SCIENCE -> LINE_TABLE pairing. Measurements are kept by exposure,
arm/chip, extraction window and instrument setup; unlike configurations are
never pooled. WIN2 is treated as the optimum-extraction window.
"""
from __future__ import annotations

import csv
import json
import re
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import numpy as np
from astropy.io import fits

ROOT = Path.cwd()
REDUCTION_SEARCH_ROOTS = [
    ROOT / "reduction_extract",  # actions/download-artifact strips the uploaded root folder
    ROOT / "squad_archive_probe/reduction_extract",  # direct/local execution layout
]
OUT = ROOT / "squad_archive_probe/lsf_analysis"
TARGET_DP_ID = "UVES.2011-11-04T00:36:20.079"
TARGET_RAW_NAME = "q0027m1836_sci_564_06.fits"
TARGET_DATE = "2011-11-04T00:36:20.079"
FWHM_FACTOR = 2.354820045
BIN_WIDTH_A = 50.0
# WIN2 is the UVES optimum-extraction window. The original 84 WPol files were
# audited: WIN1/WIN2/WIN3 arrays were identical, so keep WIN2 once only.
LINE_HDU_TO_WINDOW = {4: 2}


def header_value(header: fits.Header, *keys: str) -> str:
    for key in keys:
        value = header.get(key)
        if value not in (None, ""):
            return str(value).strip()
    return ""


def category(header: fits.Header) -> str:
    return header_value(header, "HIERARCH ESO PRO CATG", "PRO.CATG", "ESO PRO CATG").upper()


def raw_name(header: fits.Header) -> str:
    value = header_value(
        header,
        "HIERARCH ESO PRO REC1 RAW1 NAME",
        "ESO PRO REC1 RAW1 NAME",
        "PRO REC1 RAW1 NAME",
    )
    return Path(value).name if value else ""


def chip_for_category(value: str) -> str:
    for suffix, chip in (("REDL", "L"), ("REDU", "U"), ("BLUE", "B")):
        if value.endswith(suffix):
            return chip
    return ""


def columns_for(hdu: fits.hdu.base.ExtensionHDU) -> dict[str, str]:
    data = hdu.data
    names = list(getattr(data, "names", []) or [])
    if not names and getattr(data, "dtype", None) is not None:
        names = list(data.dtype.names or [])
    return {str(name).lower(): str(name) for name in names}


def numeric(data: Any, name: str | None, n: int) -> np.ndarray:
    if not name:
        return np.full(n, np.nan, dtype=float)
    try:
        return np.asarray(data[name], dtype=float).reshape(n)
    except (TypeError, ValueError, KeyError):
        return np.full(n, np.nan, dtype=float)


def load_science_arc_links(reduction_roots: list[Path]) -> dict[tuple[str, str], dict[str, str]]:
    """Pair each archive LINE_TABLE arc with its WCALIB_SCIENCE raw input."""
    links: dict[tuple[str, str], dict[str, str]] = {}
    for reduction_root in reduction_roots:
        for path in sorted(reduction_root.rglob("thar_*.fits")):
            try:
                with fits.open(path, memmap=False, ignore_missing_end=True) as hdul:
                    arc: dict[str, str] = {}
                    science: dict[str, str] = {}
                    for hdu in hdul:
                        hdr = hdu.header
                        cat = category(hdr)
                        name = raw_name(hdr)
                        if not cat or not name:
                            continue
                        row = {
                            "raw_name": name,
                            "date_obs": header_value(hdr, "DATE-OBS"),
                            "mjd_obs": header_value(hdr, "MJD-OBS"),
                            "mode": header_value(hdr, "HIERARCH ESO INS MODE"),
                            "grating1_encoder": header_value(hdr, "HIERARCH ESO INS GRAT1 ENC"),
                            "grating2_encoder": header_value(hdr, "HIERARCH ESO INS GRAT2 ENC"),
                            "slit": header_value(hdr, "HIERARCH ESO INS SLIT1 NAME"),
                            "binx": header_value(hdr, "HIERARCH ESO DET WIN1 BINX"),
                            "biny": header_value(hdr, "HIERARCH ESO DET WIN1 BINY"),
                            "category": cat,
                        }
                        if cat.startswith("LINE_TABLE_"):
                            arc = row
                        elif cat.startswith("WCALIB_SCIENCE_"):
                            science = row
                    if arc and science:
                        chip = chip_for_category(arc["category"])
                        links[(science["raw_name"].lower(), chip)] = {
                            "science_raw_name": science["raw_name"],
                            "science_date_obs": science["date_obs"],
                            "science_mjd_obs": science["mjd_obs"],
                            "science_category": science["category"],
                            "arc_raw_name": arc["raw_name"],
                            "arc_date_obs": arc["date_obs"],
                            "arc_mjd_obs": arc["mjd_obs"],
                            "line_table_category": arc["category"],
                            "mode": arc["mode"] or science["mode"],
                            "grating1_encoder": arc["grating1_encoder"] or science["grating1_encoder"],
                            "grating2_encoder": arc["grating2_encoder"] or science["grating2_encoder"],
                            "slit": arc["slit"] or science["slit"],
                            "binx": arc["binx"] or science["binx"],
                            "biny": arc["biny"] or science["biny"],
                            "association_product": str(path.relative_to(ROOT)),
                        }
            except Exception as exc:
                print(f"WARNING: could not parse association FITS {path}: {exc}", flush=True)
    return links


def science_name_and_chip(path: Path) -> tuple[str, str]:
    match = re.match(r"^wpol_(.+)_([blu])$", path.stem, flags=re.IGNORECASE)
    if not match:
        return "", ""
    chip = {"b": "B", "l": "L", "u": "U"}[match.group(2).lower()]
    return match.group(1) + ".fits", chip


def load_inventory_index() -> tuple[set[str], dict[str, str]]:
    """Return the SQUAD provenance DP.IDs and associated target labels."""
    path = ROOT / "uves_lsf_results/uves_lsf_inventory.json"
    if not path.exists():
        return set(), {}
    inventory = json.loads(path.read_text(encoding="utf-8"))
    raw_ids: set[str] = set()
    target_by_id: dict[str, str] = {}
    for sample in inventory.get("samples", []):
        target = str(sample.get("target", ""))
        for dp_id in sample.get("raw_dp_ids", []):
            raw_ids.add(str(dp_id))
            target_by_id[str(dp_id)] = target
    return raw_ids, target_by_id


def resolve_science_dp_id(date_obs: str, raw_ids: set[str]) -> str:
    """Match DATE-OBS to a known provenance DP.ID; do not invent unmatched IDs."""
    if not date_obs:
        return ""
    exact = "UVES." + date_obs.strip()
    if exact in raw_ids:
        return exact
    try:
        dt = datetime.fromisoformat(date_obs.replace("Z", "+00:00"))
        if dt.tzinfo is None:
            dt = dt.replace(tzinfo=timezone.utc)
    except ValueError:
        return ""
    nearest: list[tuple[float, str]] = []
    for candidate in raw_ids:
        try:
            stamp = datetime.fromisoformat(candidate.removeprefix("UVES.").replace("Z", "+00:00"))
            if stamp.tzinfo is None:
                stamp = stamp.replace(tzinfo=timezone.utc)
            nearest.append((abs((stamp - dt).total_seconds()), candidate))
        except ValueError:
            continue
    nearest.sort()
    return nearest[0][1] if nearest and nearest[0][0] <= 0.25 else ""


def normalize_archive_dp_id(value: str) -> str:
    """Normalize a science ARCFILE basename to its ESO DP.ID."""
    name = Path((value or "").strip()).name
    name = re.sub(r"\\.fits(?:\\.fz)?$", "", name, flags=re.IGNORECASE)
    return name if name.startswith("UVES.") else ""


def load_wfxb_science_metadata(
    wpol_path: Path,
    raw_ids: set[str],
    target_by_dpid: dict[str, str],
) -> dict[str, str]:
    """Read the matching WFXB science header and directly join ARCFILE to provenance."""
    wfxb_path = wpol_path.with_name(wpol_path.name.replace("wpol_", "wfxb_", 1))
    if not wfxb_path.exists():
        return {}
    try:
        with fits.open(wfxb_path, memmap=False, ignore_missing_end=True) as hdul:
            for hdu in hdul:
                hdr = hdu.header
                cat = category(hdr)
                if not cat.startswith("WCALIB_SCIENCE_"):
                    continue
                date_obs = header_value(hdr, "DATE-OBS")
                mjd_obs = header_value(hdr, "MJD-OBS")
                arcfile = header_value(hdr, "ARCFILE")
                dp_id = normalize_archive_dp_id(arcfile)
                if dp_id in raw_ids:
                    basis = "exact WFXB ARCFILE-to-SQUAD provenance DP.ID join"
                else:
                    dp_id = resolve_science_dp_id(date_obs, raw_ids)
                    basis = (
                        "WFXB DATE-OBS matched to SQUAD provenance DP.ID within 0.25 s"
                        if dp_id else
                        "WFXB WCALIB_SCIENCE header; no provenance DP.ID match"
                    )
                return {
                    "science_dp_id": dp_id,
                    "science_target": target_by_dpid.get(dp_id, ""),
                    "science_date_obs": date_obs,
                    "science_mjd_obs": mjd_obs,
                    "science_arcfile": arcfile,
                    "science_wfxb_file": str(wfxb_path.relative_to(ROOT)),
                    "science_link_basis": basis,
                    "mode": header_value(hdr, "HIERARCH ESO INS MODE"),
                    "grating1_encoder": header_value(hdr, "HIERARCH ESO INS GRAT1 ENC"),
                    "grating2_encoder": header_value(hdr, "HIERARCH ESO INS GRAT2 ENC"),
                    "binx": header_value(hdr, "HIERARCH ESO DET WIN1 BINX"),
                    "biny": header_value(hdr, "HIERARCH ESO DET WIN1 BINY"),
                    "slit": header_value(hdr, "HIERARCH ESO INS SLIT1 NAME"),
                    "category": cat,
                }
    except Exception as exc:
        print(f"WARNING: could not parse WFXB science header {wfxb_path}: {exc}", flush=True)
    return {}


def write_csv(path: Path, rows: list[dict[str, Any]], fallback_fields: list[str]) -> None:
    fields = list(rows[0]) if rows else fallback_fields
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def main() -> int:
    expected_targets = ["J000149-015939", "J003023-181956", "J010516-184642"]
    reduction_roots: list[Path] = []
    for target_name in expected_targets:
        candidates = []
        for base in REDUCTION_SEARCH_ROOTS:
            candidates.extend([
                base / target_name,
                base / target_name / target_name,
                base / "reduction" / target_name,
            ])
        # The original single-target probe used a top-level "reduction" directory.
        candidates.append(ROOT / "reduction_extract" / "reduction" / target_name)
        for candidate in candidates:
            if candidate.is_dir() and any(candidate.rglob("wpol_*.fits")):
                reduction_roots.append(candidate)
                break
    if not reduction_roots:
        # Last-resort discovery: find a target folder containing WPol files.
        for base in REDUCTION_SEARCH_ROOTS:
            for wpol in base.rglob("wpol_*.fits"):
                candidate = wpol.parents[2]
                if candidate.is_dir() and candidate not in reduction_roots:
                    reduction_roots.append(candidate)
    if not reduction_roots:
        checked = ", ".join(str(p) for p in REDUCTION_SEARCH_ROOTS)
        raise FileNotFoundError(
            f"Could not locate extracted SQUAD WPol tables beneath: {checked}"
        )
    OUT.mkdir(parents=True, exist_ok=True)

    links = load_science_arc_links(reduction_roots)
    science_identity_by_name: dict[str, dict[str, str]] = {}
    for (name, _chip), record in links.items():
        if record.get("science_date_obs"):
            science_identity_by_name.setdefault(name, record)
    raw_ids, target_by_dpid = load_inventory_index()
    wpol_files = sorted({
        path for root in reduction_roots for path in root.rglob("wpol_*.fits")
    })
    measurements: list[dict[str, Any]] = []
    summaries: list[dict[str, Any]] = []
    bins_out: list[dict[str, Any]] = []

    for path in wpol_files:
        science, chip = science_name_and_chip(path)
        if not science:
            continue
        chip_link = links.get((science.lower(), chip), {})
        identity_link = chip_link or science_identity_by_name.get(science.lower(), {})
        wfxb_link = load_wfxb_science_metadata(path, raw_ids, target_by_dpid)
        science_date = (
            wfxb_link.get("science_date_obs")
            or identity_link.get("science_date_obs", "")
        )
        science_dp_id = (
            wfxb_link.get("science_dp_id")
            or resolve_science_dp_id(science_date, raw_ids)
        )
        science_target = (
            wfxb_link.get("science_target")
            or target_by_dpid.get(science_dp_id, "")
        )
        science_link_basis = (
            wfxb_link.get("science_link_basis")
            or (
                "same-chip WCALIB_SCIENCE/LINE_TABLE header pair"
                if chip_link else
                "counterpart-chip WCALIB_SCIENCE header plus WPol science filename"
                if identity_link else
                "WPol science filename only; no WCALIB_SCIENCE header link recovered"
            )
        )
        arc_link_basis = (
            "same-chip LINE_TABLE raw-input header"
            if chip_link and chip_link.get("arc_raw_name") else
            "not recovered for this chip"
        )
        try:
            with fits.open(path, memmap=False, ignore_missing_end=True) as hdul:
                cat = next(
                    (category(h.header) for h in hdul if category(h.header).startswith("LINE_TABLE_")),
                    "",
                )
                table_header = hdul[0].header if len(hdul) else fits.Header()
                line_table_raw1_name = raw_name(table_header)
                line_table_date_obs = header_value(table_header, "DATE-OBS")
                for hdu_index, hdu in enumerate(hdul):
                    window = LINE_HDU_TO_WINDOW.get(hdu_index)
                    if window is None:
                        continue
                    cols = columns_for(hdu)
                    if not {"wavec", "xwidth", "pixel"}.issubset(cols):
                        continue
                    data = hdu.data
                    n = len(data)
                    if n == 0:
                        continue
                    wave = numeric(data, cols.get("wavec"), n)
                    sigma = numeric(data, cols.get("xwidth"), n)
                    disp = numeric(data, cols.get("pixel"), n)
                    nlinsol = numeric(data, cols.get("nlinsol"), n)
                    select = numeric(data, cols.get("select"), n)
                    direct_r = numeric(data, cols.get("resol"), n)
                    valid = (
                        np.isfinite(wave) & np.isfinite(sigma) & np.isfinite(disp)
                        & (wave > 0) & (sigma > 0) & (np.abs(disp) > 0)
                    )
                    if "nlinsol" in cols:
                        accepted = valid & (nlinsol == 1)
                        selection = "NLinSol=1"
                    elif "select" in cols:
                        accepted = valid & (select == 1)
                        selection = "Select=1 fallback; NLinSol absent"
                    else:
                        accepted = valid
                        selection = "finite positive-width rows; no selection field"
                    fwhm = FWHM_FACTOR * sigma * np.abs(disp)
                    resolving_power = wave / fwhm
                    accepted &= (
                        np.isfinite(fwhm) & np.isfinite(resolving_power)
                        & (fwhm > 0) & (resolving_power > 0)
                    )
                    chosen = np.flatnonzero(accepted)
                    file_path = str(path.relative_to(ROOT))

                    for idx in chosen:
                        measurements.append({
                            "science_dp_id": science_dp_id,
                            "science_target": science_target,
                            "science_raw_name": identity_link.get("science_raw_name", science),
                            "science_date_obs": science_date,
                            "science_link_basis": science_link_basis,
                            "science_arcfile": wfxb_link.get("science_arcfile", ""),
                            "science_mjd_obs": wfxb_link.get("science_mjd_obs", ""),
                            "science_wfxb_file": wfxb_link.get("science_wfxb_file", ""),
                            "arc_raw_name": chip_link.get("arc_raw_name", ""),
                            "arc_date_obs": chip_link.get("arc_date_obs", ""),
                            "arc_mjd_obs": chip_link.get("arc_mjd_obs", ""),
                            "arc_link_basis": arc_link_basis,
                            "line_table_header_raw1_name": line_table_raw1_name,
                            "line_table_header_date_obs": line_table_date_obs,
                            "chip": chip,
                            "window": f"WIN{window}",
                            "line_table_category": cat,
                            "line_table_file": file_path,
                            "hdu_index": hdu_index,
                            "row_index": int(idx),
                            "order": float(data[cols["order"]][idx]) if "order" in cols else None,
                            "abs_order": float(data[cols["absorder"]][idx]) if "absorder" in cols else None,
                            "wavec_A": float(wave[idx]),
                            "xwidth_sigma_pixels": float(sigma[idx]),
                            "local_dispersion_A_per_pixel": float(abs(disp[idx])),
                            "fwhm_A": float(fwhm[idx]),
                            "resolving_power_R": float(resolving_power[idx]),
                            "nlinsol": float(nlinsol[idx]) if np.isfinite(nlinsol[idx]) else None,
                            "select": float(select[idx]) if np.isfinite(select[idx]) else None,
                            "pipeline_resol": float(direct_r[idx]) if np.isfinite(direct_r[idx]) else None,
                            "mode": wfxb_link.get("mode") or chip_link.get("mode", identity_link.get("mode", "")),
                            "grating1_encoder": wfxb_link.get("grating1_encoder") or chip_link.get("grating1_encoder", identity_link.get("grating1_encoder", "")),
                            "grating2_encoder": wfxb_link.get("grating2_encoder") or chip_link.get("grating2_encoder", identity_link.get("grating2_encoder", "")),
                            "binx": wfxb_link.get("binx") or chip_link.get("binx", identity_link.get("binx", "")),
                            "biny": wfxb_link.get("biny") or chip_link.get("biny", identity_link.get("biny", "")),
                            "slit": wfxb_link.get("slit") or chip_link.get("slit", identity_link.get("slit", "")),
                        })

                    r = resolving_power[accepted]
                    f = fwhm[accepted]
                    w = wave[accepted]
                    summaries.append({
                        "science_dp_id": science_dp_id,
                        "science_target": science_target,
                        "science_raw_name": identity_link.get("science_raw_name", science),
                        "science_date_obs": science_date,
                        "science_link_basis": science_link_basis,
                        "science_arcfile": wfxb_link.get("science_arcfile", ""),
                        "science_mjd_obs": wfxb_link.get("science_mjd_obs", ""),
                        "science_wfxb_file": wfxb_link.get("science_wfxb_file", ""),
                        "arc_raw_name": chip_link.get("arc_raw_name", ""),
                        "arc_date_obs": chip_link.get("arc_date_obs", ""),
                        "arc_link_basis": arc_link_basis,
                        "chip": chip,
                        "window": f"WIN{window}",
                        "line_table_category": cat,
                        "line_table_file": file_path,
                        "hdu_index": hdu_index,
                        "total_rows": int(n),
                        "accepted_rows": int(np.count_nonzero(accepted)),
                        "identified_rows_select_1": int(np.count_nonzero(valid & (select == 1))),
                        "selection_rule": selection,
                        "wavelength_min_A": float(np.min(w)) if w.size else None,
                        "wavelength_max_A": float(np.max(w)) if w.size else None,
                        "median_R": float(np.median(r)) if r.size else None,
                        "p16_R": float(np.percentile(r, 16)) if r.size else None,
                        "p84_R": float(np.percentile(r, 84)) if r.size else None,
                        "median_FWHM_A": float(np.median(f)) if f.size else None,
                        "median_pipeline_resol": float(np.nanmedian(direct_r[accepted])) if np.any(accepted & np.isfinite(direct_r)) else None,
                    })
                    if r.size:
                        wave_bin = np.floor(w / BIN_WIDTH_A).astype(int)
                        for b in sorted(set(wave_bin.tolist())):
                            in_bin = wave_bin == b
                            bins_out.append({
                                "science_dp_id": science_dp_id,
                                "science_target": science_target,
                                "science_raw_name": identity_link.get("science_raw_name", science),
                                "science_date_obs": science_date,
                                "science_link_basis": science_link_basis,
                                "science_arcfile": wfxb_link.get("science_arcfile", ""),
                                "science_mjd_obs": wfxb_link.get("science_mjd_obs", ""),
                                "science_wfxb_file": wfxb_link.get("science_wfxb_file", ""),
                                "arc_raw_name": chip_link.get("arc_raw_name", ""),
                                "arc_link_basis": arc_link_basis,
                                "chip": chip,
                                "window": f"WIN{window}",
                                "line_table_file": file_path,
                                "wavelength_min_A": float(b * BIN_WIDTH_A),
                                "wavelength_max_A": float((b + 1) * BIN_WIDTH_A),
                                "n_lines": int(np.count_nonzero(in_bin)),
                                "median_R": float(np.median(r[in_bin])),
                                "median_FWHM_A": float(np.median(f[in_bin])),
                            })
        except Exception as exc:
            summaries.append({
                "science_raw_name": science,
                "chip": chip,
                "line_table_file": str(path.relative_to(ROOT)),
                "error": repr(exc),
            })

    # Summarize each provenance-identified science exposure and chip separately.
    by_exposure_chip: dict[tuple[str, str], list[dict[str, Any]]] = {}
    for row in measurements:
        if row.get("science_dp_id"):
            by_exposure_chip.setdefault((row["science_dp_id"], row["chip"]), []).append(row)
    all_exposure_chip_summary = []
    for (science_dp_id, chip), rows in sorted(by_exposure_chip.items()):
        r_values = np.asarray([x["resolving_power_R"] for x in rows], dtype=float)
        f_values = np.asarray([x["fwhm_A"] for x in rows], dtype=float)
        w_values = np.asarray([x["wavec_A"] for x in rows], dtype=float)
        first = rows[0]
        all_exposure_chip_summary.append({
            "science_dp_id": science_dp_id,
            "science_target": first.get("science_target", ""),
            "science_raw_name": first.get("science_raw_name", ""),
            "science_date_obs": first.get("science_date_obs", ""),
            "chip": chip,
            "canonical_window": "WIN2",
            "accepted_line_count": len(rows),
            "wavelength_min_A": float(np.min(w_values)),
            "wavelength_max_A": float(np.max(w_values)),
            "median_R": float(np.median(r_values)),
            "p16_R": float(np.percentile(r_values, 16)),
            "p84_R": float(np.percentile(r_values, 84)),
            "median_FWHM_A": float(np.median(f_values)),
            "science_link_basis": first.get("science_link_basis", ""),
            "arc_raw_name": first.get("arc_raw_name", ""),
            "arc_date_obs": first.get("arc_date_obs", ""),
            "arc_link_basis": first.get("arc_link_basis", ""),
            "mode": first.get("mode", ""),
            "grating1_encoder": first.get("grating1_encoder", ""),
            "grating2_encoder": first.get("grating2_encoder", ""),
            "binx": first.get("binx", ""),
            "biny": first.get("biny", ""),
            "slit": first.get("slit", ""),
        })

    measurement_csv = OUT / "archived_line_width_measurements.csv"
    summary_csv = OUT / "archived_line_table_summary.csv"
    bins_csv = OUT / "wavelength_binned_R_50A.csv"
    exposure_csv = OUT / "all_science_exposure_chip_lsf_summary.csv"
    write_csv(measurement_csv, measurements, ["science_raw_name", "chip", "window", "wavec_A", "fwhm_A", "resolving_power_R"])
    write_csv(summary_csv, summaries, ["science_raw_name", "chip", "window", "median_R", "accepted_rows"])
    write_csv(bins_csv, bins_out, ["science_raw_name", "chip", "window", "wavelength_min_A", "wavelength_max_A", "n_lines", "median_R"])
    write_csv(exposure_csv, all_exposure_chip_summary, ["science_dp_id", "science_target", "science_raw_name", "chip", "canonical_window", "accepted_line_count", "median_R"])

    target_summary = [
        row for row in summaries
        if row.get("science_dp_id") == TARGET_DP_ID
        and row.get("window") == "WIN2"
        and row.get("median_R") is not None
    ]
    target_bins = [
        row for row in bins_out
        if row.get("science_dp_id") == TARGET_DP_ID
        and row.get("window") == "WIN2"
    ]
    target = {
        "status": "complete",
        "source": "SQUAD DR1 original ESO ASSON2 Reduction ancillary archive; all three DR1 Phase-3 target bundles",
        "science_dp_id": TARGET_DP_ID,
        "science_raw_name": TARGET_RAW_NAME,
        "science_date_obs": TARGET_DATE,
        "optimum_extraction_window": "WIN2",
        "target_WIN2_line_table_summaries": target_summary,
        "target_WIN2_wavelength_binned_R_50A": target_bins,
        "target_science_linkage_note": (
            "Same-chip line tables are directly paired where a WCALIB_SCIENCE/LINE_TABLE "
            "header pair exists. A counterpart-chip WCALIB_SCIENCE header can identify the "
            "same science exposure, but it does not substitute for a missing chip-specific "
            "arc-input link. A filename-only association is weaker and must be labelled."
        ),
        "all_science_exposure_chip_summary": all_exposure_chip_summary,
        "total_reduction_roots": len(reduction_roots),
        "reduction_targets": [p.name for p in reduction_roots],
        "total_wpol_files": len(wpol_files),
        "canonical_line_table_window": "WIN2",
        "line_table_products_analysed": len(wpol_files),
        "line_table_windows_analysed": len(summaries),
        "accepted_line_measurements": len(measurements),
        "science_dp_ids_resolved": len({m["science_dp_id"] for m in measurements if m.get("science_dp_id")}),
        "science_targets_covered": sorted({m["science_target"] for m in measurements if m.get("science_target")}),
        "outputs": {
            "line_measurements_csv": str(measurement_csv.relative_to(ROOT)),
            "file_summary_csv": str(summary_csv.relative_to(ROOT)),
            "wavelength_binned_R_csv": str(bins_csv.relative_to(ROOT)),
            "all_science_exposure_chip_summary_csv": str(exposure_csv.relative_to(ROOT)),
        },
        "scientific_limits": [
            "Science DP.IDs are first resolved from the same-stem WFXB WCALIB_SCIENCE ARCFILE header, which is directly matched to the SQUAD provenance list; DATE-OBS is used only as a labelled fallback.",
            "The WFXB ARCFILE is the raw science identifier, not the ThAr calibration identifier. ThAr links are retained separately only where a same-chip WCALIB_SCIENCE/LINE_TABLE header pair exists.",
            "A filename-only WPol association is never silently promoted to an exact science DP.ID join.",
            "WIN1/WIN2/WIN3 arrays were found to be identical in the original 84-file archive probe; this analysis retains optimum-extraction WIN2 once per line-table file.",
            "FWHM and R are Gaussian-equivalent arc-line diagnostics from the original per-exposure reduction, not the full non-Gaussian LSF kernel.",
            "The final multi-exposure coadd response still requires treatment of extraction, resampling, coaddition weights and independent validation.",
        ],
    }
    (OUT / "target_exposure_original_lsf_summary.json").write_text(
        json.dumps(target, indent=2, allow_nan=False), encoding="utf-8"
    )
    print("SQUAD_ORIGINAL_LINE_TABLE_ANALYSIS=" + json.dumps({
        "status": "complete",
        "target_science_dp_id": TARGET_DP_ID,
        "reduction_targets": [p.name for p in reduction_roots],
        "total_wpol_files": len(wpol_files),
        "canonical_window": "WIN2",
        "line_table_products_analysed": len(wpol_files),
        "accepted_line_measurements": len(measurements),
        "science_dp_ids_resolved": len({m["science_dp_id"] for m in measurements if m.get("science_dp_id")}),
        "science_targets_covered": sorted({m["science_target"] for m in measurements if m.get("science_target")}),
        "exposure_chip_summary_rows": len(all_exposure_chip_summary),
        "target_WIN2_summaries": target_summary,
        "target_WIN2_50A_bins": target_bins,
    }, allow_nan=False), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
