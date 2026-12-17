#!/usr/bin/env python3
"""Analyse the SQUAD DR1 final coadd's own resolution and exposure metadata.

This reads the released final-spectrum FITS and its UVES_popler UPL file,
then cross-checks the per-exposure WavcalArcFWHM values against original
per-exposure LINE_TABLE summaries. It deliberately does not label the
coarse CombinedSpecInfo ArcResolPower statistic as a full coadd LSF kernel.
"""
from __future__ import annotations

import csv
import json
import math
import re
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import numpy as np
from astropy.io import fits

ROOT = Path.cwd()
OUT = ROOT / "squad_archive_probe" / "coadd_lsf_analysis"
TARGET = "J003023-181956"
TARGET_SCIENCE_IDS = {
    "UVES.2011-11-04T00:36:20.079",
    "UVES.2011-11-04T02:33:19.646",
}
C_C_K = 299792.458  # km/s


def find_one(pattern: str, roots: list[Path]) -> Path:
    matches = sorted({p for root in roots if root.exists() for p in root.rglob(pattern)})
    if not matches:
        raise FileNotFoundError(f"Could not find {pattern!r} beneath {[str(x) for x in roots]}")
    # Prefer the explicitly named final-spectrum archive extraction.
    matches.sort(key=lambda p: ("final-spectrum" not in str(p).lower(), len(str(p))))
    return matches[0]


def text_value(value: Any) -> str:
    if value is None:
        return ""
    if isinstance(value, bytes):
        return value.decode("ascii", "replace").strip()
    try:
        if np.ma.is_masked(value):
            return ""
    except Exception:
        pass
    return str(value).strip()


def float_value(value: Any) -> float | None:
    try:
        if value is None or np.ma.is_masked(value):
            return None
        number = float(value)
        return number if math.isfinite(number) else None
    except (TypeError, ValueError):
        return None


def dp_datetime(value: str) -> datetime | None:
    raw = Path(text_value(value)).name
    raw = re.sub(r"\.fits(?:\.fz)?$", "", raw, flags=re.IGNORECASE)
    if raw.startswith("UVES."):
        raw = raw[5:]
    try:
        dt = datetime.fromisoformat(raw.replace("Z", "+00:00"))
        return dt.replace(tzinfo=timezone.utc) if dt.tzinfo is None else dt.astimezone(timezone.utc)
    except ValueError:
        return None


def parse_upl(path: Path) -> dict[str, str]:
    """Parse general UVES_popler UPL settings before the numbered input list."""
    values: dict[str, str] = {}
    for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        stripped = line.strip()
        if stripped.startswith("UVES_popler"):
            match = re.search(r"UVES_popler\s*:\s*Version\s*([0-9.]+)", stripped)
            if match:
                values["Version"] = match.group(1)
        match = re.match(r"^([A-Za-z][A-Za-z0-9_]*)\s*=\s*(.*?)\s*$", stripped)
        if match:
            values[match.group(1)] = match.group(2)
        if stripped.startswith("001_PATH"):
            break
    return values


def table_records(hdu: fits.BinTableHDU) -> list[dict[str, Any]]:
    records = []
    names = list(hdu.columns.names or [])
    for item in hdu.data:
        records.append({name: item[name] for name in names})
    return records


def csv_write(path: Path, rows: list[dict[str, Any]], fallback: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fields = list(rows[0].keys()) if rows else fallback
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def load_line_summaries(roots: list[Path]) -> list[dict[str, str]]:
    paths = sorted({p for root in roots if root.exists() for p in root.rglob("archived_line_table_summary.csv")})
    if not paths:
        raise FileNotFoundError("archived_line_table_summary.csv is required from the original LINE_TABLE analysis artifact")
    # The first artifact path is the original line-table analysis output.
    with paths[0].open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def main() -> int:
    extraction_roots = [
        ROOT / "reduction_extract",
        ROOT / "squad_archive_probe" / "reduction_extract",
    ]
    final_fits = find_one(f"{TARGET}.fits", [
        ROOT / "reduction_extract" / f"{TARGET}-final-spectrum",
        *extraction_roots,
    ])
    upl = final_fits.with_suffix(".upl")
    if not upl.exists():
        upl = find_one(f"{TARGET}.upl", [final_fits.parent, *extraction_roots])

    with fits.open(final_fits, memmap=False, ignore_missing_end=True) as hdul:
        named = {str(h.header.get("EXTNAME", h.name)): h for h in hdul}
        required = {"CombinedSpecInfo", "WavelengthCoverage", "ExposureInfo"}
        missing = required - set(named)
        if missing:
            raise RuntimeError(f"Final spectrum is missing expected UVES_popler HDUs: {sorted(missing)}")

        primary = hdul[0].header.copy()
        combined = table_records(named["CombinedSpecInfo"])
        coverage = table_records(named["WavelengthCoverage"])
        exposures = table_records(named["ExposureInfo"])

    # Preserve every released coarse-bin measurement.
    combined_rows = []
    for row in combined:
        item = {key: float_value(row.get(key)) for key in (
            "Wavelength", "SNRmax", "SNRmed", "CNRmax", "CNRmed",
            "NomResolPower", "ArcResolPower",
        )}
        if item["Wavelength"] is not None:
            item["coarse_bin_width_km_s"] = 1000.0
            combined_rows.append(item)

    # Read and cross-match the actual per-exposure wavelength-calibration metadata.
    line_rows = load_line_summaries([ROOT / "squad_archive_probe" / "lsf_analysis", ROOT])
    parsed_line_rows = []
    for row in line_rows:
        stamp = dp_datetime(row.get("science_dp_id", ""))
        if stamp is None:
            continue
        parsed_line_rows.append((stamp, row))

    exposure_rows = []
    crosscheck_rows = []
    for raw in exposures:
        flux_name = text_value(raw.get("FluxFileName"))
        science_archive = text_value(raw.get("ArchiveFileName"))
        wavecal_archive = text_value(raw.get("WavcalArchiveFileNa"))
        # The FITS TTYPE card for this column is 20-character truncated in this release.
        if not wavecal_archive:
            wavecal_archive = text_value(raw.get("WavcalArchiveFileName"))
        chip_match = re.search(r"_([blu])\.fits$", flux_name, flags=re.IGNORECASE)
        chip = {"b": "B", "l": "L", "u": "U"}.get(chip_match.group(1).lower(), "") if chip_match else ""
        sci_dt = dp_datetime(science_archive)
        wav_dt = dp_datetime(wavecal_archive)
        arc_fwhm = float_value(raw.get("WavcalArcFWHM"))
        arc_r = C_C_K / arc_fwhm if arc_fwhm and arc_fwhm > 0 else None

        base = {
            "flux_file": flux_name,
            "science_archive_file": science_archive,
            "science_archive_timestamp_utc": sci_dt.isoformat() if sci_dt else "",
            "chip": chip,
            "arm": text_value(raw.get("INS-PATH")),
            "central_wavelength_nm": float_value(raw.get("CenWav")),
            "instrument_mode": text_value(raw.get("INS-MODE")),
            "binning": text_value(raw.get("Binning")),
            "slit_width_arcsec": float_value(raw.get("SlitWidth")),
            "science_grating_encoder": text_value(raw.get("Encoder")),
            "seeing_extract_arcsec": float_value(raw.get("SeeingExtract")),
            "exposure_time_s": float_value(raw.get("ExpTime")),
            "wavcal_archive_file": wavecal_archive,
            "wavcal_timestamp_utc": wav_dt.isoformat() if wav_dt else "",
            "wavcal_slit_width_arcsec": float_value(raw.get("WavcalSlitWidth")),
            "wavcal_grating_encoder": text_value(raw.get("WavcalEncoder")),
            "wavcal_arc_lines": float_value(raw.get("WavcalArcLines")),
            "wavcal_rms_m_s": float_value(raw.get("WavcalRMS")),
            "wavcal_arc_fwhm_km_s": arc_fwhm,
            "wavcal_arc_resolving_power_R": arc_r,
        }
        exposure_rows.append(base)

        # Match the coadd exposure table's raw-science timestamp to the independent
        # archive LINE_TABLE analysis by time (the archive timestamp can differ by 1 ms).
        candidates = []
        if sci_dt is not None and chip:
            for line_dt, line in parsed_line_rows:
                if str(line.get("science_target", "")) != TARGET:
                    continue
                if str(line.get("chip", "")).upper() != chip:
                    continue
                delta = abs((line_dt - sci_dt).total_seconds())
                if delta <= 0.25:
                    candidates.append((delta, line_dt, line))
        if not candidates:
            continue
        delta, line_dt, line = min(candidates, key=lambda item: item[0])
        line_arc_dt = dp_datetime(line.get("arc_date_obs", ""))
        arc_delta = (
            abs((line_arc_dt - wav_dt).total_seconds())
            if line_arc_dt is not None and wav_dt is not None else None
        )
        line_r = float_value(line.get("median_R"))
        r_delta_ppm = (
            (arc_r / line_r - 1.0) * 1e6
            if arc_r is not None and line_r is not None and line_r > 0 else None
        )
        crosscheck_rows.append({
            **base,
            "matched_science_dp_id": line.get("science_dp_id", ""),
            "science_timestamp_match_seconds": round(delta, 6),
            "line_table_file": line.get("line_table_file", ""),
            "line_table_category": line.get("line_table_category", ""),
            "line_table_accepted_rows": line.get("accepted_rows", ""),
            "line_table_wavelength_min_A": line.get("wavelength_min_A", ""),
            "line_table_wavelength_max_A": line.get("wavelength_max_A", ""),
            "line_table_median_R": line_r,
            "line_table_arc_date_obs": line.get("arc_date_obs", ""),
            "line_table_arc_time_difference_seconds": round(arc_delta, 6) if arc_delta is not None else "",
            "arc_resolving_power_delta_ppm_vs_line_table": r_delta_ppm,
        })

    def segment_stats(lo: float, hi: float) -> dict[str, Any]:
        selected = [
            row for row in combined_rows
            if lo <= (row["Wavelength"] or -1.0) <= hi
        ]
        output: dict[str, Any] = {
            "wavelength_min_A": lo, "wavelength_max_A": hi,
            "coarse_bins": len(selected),
        }
        for column in ("NomResolPower", "ArcResolPower"):
            values = np.asarray([
                row[column] for row in selected
                if row[column] is not None and row[column] > 0
            ], dtype=float)
            output[column] = {
                "n_nonzero_bins": int(values.size),
                "median": float(np.median(values)) if values.size else None,
                "p16": float(np.percentile(values, 16)) if values.size else None,
                "p84": float(np.percentile(values, 84)) if values.size else None,
                "min": float(np.min(values)) if values.size else None,
                "max": float(np.max(values)) if values.size else None,
            }
        return output

    upl_values = parse_upl(upl)
    wave = np.asarray([
        r["Wavelength"] for r in combined_rows
        if r["Wavelength"] is not None and r["Wavelength"] > 0
    ], dtype=float)
    nom = np.asarray([r["NomResolPower"] or 0 for r in combined_rows], dtype=float)
    arc = np.asarray([r["ArcResolPower"] or 0 for r in combined_rows], dtype=float)
    line_crosschecks_target = [
        row for row in crosscheck_rows
        if row.get("matched_science_dp_id") in TARGET_SCIENCE_IDS
        and row.get("chip") in {"L", "U"}
        and str(row.get("FluxFileName", row.get("flux_file", ""))).endswith(("_l.fits", "_u.fits"))
    ]

    coverage_rows = [
        {
            "lambda_start_A": float_value(row.get("LambdaStart")),
            "lambda_end_A": float_value(row.get("LambdaEnd")),
        }
        for row in coverage
    ]

    OUT.mkdir(parents=True, exist_ok=True)
    combined_csv = OUT / "coadd_combined_spec_info.csv"
    exposure_csv = OUT / "coadd_exposure_arc_resolution.csv"
    crosscheck_csv = OUT / "coadd_vs_original_line_table_crosscheck.csv"
    coverage_csv = OUT / "coadd_wavelength_coverage.csv"
    csv_write(combined_csv, combined_rows, ["Wavelength", "NomResolPower", "ArcResolPower"])
    csv_write(exposure_csv, exposure_rows, [
        "flux_file", "science_archive_file", "chip", "wavcal_archive_file",
        "wavcal_arc_fwhm_km_s", "wavcal_arc_resolving_power_R",
    ])
    csv_write(crosscheck_csv, crosscheck_rows, [
        "matched_science_dp_id", "chip", "wavcal_archive_file",
        "wavcal_arc_resolving_power_R", "line_table_median_R",
    ])
    csv_write(coverage_csv, coverage_rows, ["lambda_start_A", "lambda_end_A"])

    target_checks = [
        row for row in crosscheck_rows
        if row.get("matched_science_dp_id") in TARGET_SCIENCE_IDS
        and row.get("chip") in {"L", "U"}
    ]
    target_checks.sort(key=lambda r: (r.get("matched_science_dp_id", ""), r.get("chip", "")))
    report = {
        "status": "complete",
        "target": TARGET,
        "source_final_spectrum": str(final_fits.relative_to(ROOT)),
        "source_upl": str(upl.relative_to(ROOT)),
        "final_spectrum_header": {
            key: primary.get(key)
            for key in ("OBJECT", "UP_NEXP", "UP_TEXP", "UP_WLSRT", "UP_WLEND", "UP_DISP", "UP_ZEM")
        },
        "upl_settings": {
            key: upl_values.get(key)
            for key in ("Version", "combmeth", "disp", "zem", "clipsig", "scalmeth", "scalclip", "nscalclip", "Number_of_spectra")
        },
        "fits_tables": {
            "combined_spec_info_bins": len(combined_rows),
            "combined_spec_info_nonzero_nominal_R_bins": int(np.count_nonzero(nom > 0)),
            "combined_spec_info_nonzero_arc_R_bins": int(np.count_nonzero(arc > 0)),
            "exposure_info_rows": len(exposure_rows),
            "unique_science_archive_files": len({r["science_archive_file"] for r in exposure_rows if r["science_archive_file"]}),
            "unique_wavcal_archive_files": len({r["wavcal_archive_file"] for r in exposure_rows if r["wavcal_archive_file"]}),
            "wavelength_coverage_regions": coverage_rows,
            "coarse_grid_definition": {
                "bin_velocity_width_km_s": 1000.0,
                "source_constants": "UVES_popler.h: WAVGRIDSIZE=1000 km/s, WAVGRIDSTART=3000 A, WAVGRIDEND=11000 A",
            },
        },
        "combined_resolution_ranges": {
            "all_nonzero_bins": segment_stats(float(np.min(wave)), float(np.max(wave))),
            "target_red_L_LINE_TABLE_range": segment_stats(4624.3154, 5597.4756),
            "target_red_U_LINE_TABLE_range": segment_stats(5673.8365, 6605.4174),
        },
        "original_line_table_crosscheck": {
            "matched_exposure_chip_pairs": len(crosscheck_rows),
            "target_2011_nov_04_pairs": target_checks,
            "interpretation": (
                "For matched exposure/chip rows, C_C_K / ExposureInfo.WavcalArcFWHM "
                "reproduces the median R in the archived original WIN2 LINE_TABLE. "
                "Science and arc timestamps are matched within 0.25 s, and all recorded "
                "time differences are retained explicitly."
            ),
        },
        "scientific_interpretation": [
            "WavcalArcFWHM is the per-exposure median ThAr-line FWHM in km/s; C_C_K divided by it is the corresponding exposure-level arc resolving-power diagnostic.",
            "The original UVES_popler implementation computes CombinedSpecInfo.ArcResolPower as the median of C_C_K / arcfwhm across input spectra whose first-to-last used-order coverage contains the coarse-bin centre. It is not an exposure-weighted or pixel-weighted effective coadd LSF.",
            "CombinedSpecInfo.NomResolPower is the median nominal slit-width/arm/binning polynomial estimate, not a measured per-exposure arc width.",
            "The archived LINE_TABLE cross-check validates the original per-exposure Gaussian-equivalent arc-line R values; it does not reconstruct non-Gaussian wings or the full effective LSF after extraction, resampling and coaddition.",
            "The UVES_popler UPL confirms the input spectra and coaddition/clipping settings but does not itself expose the per-input, per-wavelength coadd kernel weights required to reconstruct the exact mixture LSF from these summary tables.",
        ],
        "reproduction_sources": {
            "uves_popler_cspec_stats": "https://github.com/MTMurphy77/UVES_popler/blob/master/UVES_cspec_stats.c",
            "uves_popler_fits_writer": "https://github.com/MTMurphy77/UVES_popler/blob/master/UVES_wFITSfile.c",
            "uves_popler_constants": "https://github.com/MTMurphy77/UVES_popler/blob/master/UVES_popler.h",
        },
        "outputs": {
            "coadd_combined_spec_info_csv": str(combined_csv.relative_to(ROOT)),
            "coadd_exposure_arc_resolution_csv": str(exposure_csv.relative_to(ROOT)),
            "coadd_vs_original_line_table_crosscheck_csv": str(crosscheck_csv.relative_to(ROOT)),
            "coadd_wavelength_coverage_csv": str(coverage_csv.relative_to(ROOT)),
        },
    }
    (OUT / "coadd_lsf_analysis_summary.json").write_text(
        json.dumps(report, indent=2, allow_nan=False), encoding="utf-8"
    )
    print("SQUAD_COADD_LSF_ANALYSIS=" + json.dumps({
        "status": report["status"],
        "fits_tables": report["fits_tables"],
        "combined_resolution_ranges": report["combined_resolution_ranges"],
        "target_2011_nov_04_pairs": target_checks,
        "outputs": report["outputs"],
    }, allow_nan=False), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
