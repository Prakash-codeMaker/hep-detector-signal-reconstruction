#!/usr/bin/env python3
"""Rebuild one provenance-linked UVES RED calibration chain and audit LINE_TABLE.

This is a controlled proof-of-concept, not a claim that the reconstructed
calibration is byte-identical to the ESO calibration applied to the SQUAD coadd.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import os
import statistics
import subprocess
import sys
import time
import urllib.request
from pathlib import Path

from astropy.io import fits

ROOT = Path.cwd()
WORK = ROOT / "uves_poc"
INPUT = WORK / "inputs"
SOF_DIR = WORK / "sof"
PRODUCTS = WORK / "products"
LOGS = WORK / "logs"
REPORTS = WORK / "reports"

SCIENCE_PARENT = "UVES.2011-11-04T00:36:20.079"
OBS_DATE = "2011-11-04"
RAW_CATEGORIES = [
    "BIAS_RED", "FLAT_RED", "ORDER_FLAT_RED", "ARC_LAMP_FORM_RED", "ARC_LAMP_RED"
]
STATIC_CATEGORIES = ["LINE_REFER_TABLE", "LINE_INTMON_TABLE"]
EXPECTED_COUNTS = {
    "BIAS_RED": 5,
    "FLAT_RED": 5,
    "ORDER_FLAT_RED": 1,
    "ARC_LAMP_FORM_RED": 1,
    "ARC_LAMP_RED": 1,
    "LINE_REFER_TABLE": 1,
    "LINE_INTMON_TABLE": 1,
}


def emit(message: str) -> None:
    print(message, flush=True)


def load_inventory(path: Path) -> dict:
    if not path.exists():
        raise FileNotFoundError(f"Missing LSF inventory artifact: {path}")
    return json.loads(path.read_text(encoding="utf-8"))


def choose_records(inventory: dict) -> tuple[dict, list[dict]]:
    parent = next(
        (a for a in inventory.get("calibration_associations", [])
         if a.get("raw_dp_id") == SCIENCE_PARENT),
        None,
    )
    if parent is None:
        raise RuntimeError(f"Science parent not present in inventory: {SCIENCE_PARENT}")
    if not (parent.get("reported_complete") and parent.get("reported_certified")):
        raise RuntimeError("Chosen CalSelector association is not both complete and certified")

    selected = []
    for category in RAW_CATEGORIES:
        candidates = [
            r for r in parent.get("calibration_records", [])
            if r.get("eso_category") == category
            and str(r.get("dp_id", "")).startswith("UVES." + OBS_DATE)
        ]
        candidates.sort(key=lambda r: r.get("dp_id", ""))
        if len(candidates) != EXPECTED_COUNTS[category]:
            raise RuntimeError(
                f"{category}: expected {EXPECTED_COUNTS[category]} same-night rows; "
                f"found {len(candidates)}: {[r.get('dp_id') for r in candidates]}"
            )
        selected.extend(candidates)

    for category in STATIC_CATEGORIES:
        candidates = [
            r for r in parent.get("calibration_records", [])
            if r.get("eso_category") == category
        ]
        if len(candidates) != EXPECTED_COUNTS[category]:
            raise RuntimeError(f"{category}: expected one static reference; found {len(candidates)}")
        selected.extend(candidates)

    return parent, selected


def download_one(record: dict, destination: Path, retries: int = 4) -> Path:
    dp_id = record["dp_id"]
    url = record.get("access_url") or (
        "https://dataportal.eso.org/dataPortal/file/" + dp_id
    )
    safe_name = dp_id.replace("/", "_") + ".fits"
    path = destination / safe_name
    if path.exists() and path.stat().st_size > 2880:
        return path

    last_error = None
    for attempt in range(retries):
        try:
            request = urllib.request.Request(
                url,
                headers={"User-Agent": "ESO-UVES-wavecal-reconstruction-POC/1.0"},
            )
            with urllib.request.urlopen(request, timeout=120) as response:
                body = response.read()
                if len(body) < 2880:
                    raise RuntimeError(f"Short archive response ({len(body)} bytes)")
                if body[:8] not in (b"SIMPLE  ", b"\x1f\x8b\x08"):
                    raise RuntimeError(
                        f"Response does not look like FITS/gzip FITS; "
                        f"content-type={response.headers.get('Content-Type')}, "
                        f"prefix={body[:24]!r}"
                    )
                path.write_bytes(body)
                return path
        except Exception as exc:
            last_error = exc
            if path.exists():
                path.unlink()
            time.sleep(2.0 * (attempt + 1))
    raise RuntimeError(f"Failed downloading {dp_id} from {url}: {last_error}")


def header_snapshot(path: Path) -> dict:
    result = {
        "file": str(path.relative_to(ROOT)),
        "size_bytes": path.stat().st_size,
        "hdus": [],
    }
    with fits.open(path, memmap=False, ignore_missing_end=True) as hdul:
        for index, hdu in enumerate(hdul):
            hdr = hdu.header
            keys = {}
            for key in hdr.keys():
                norm = str(key).upper()
                if (
                    norm.startswith("HIERARCH ESO DPR")
                    or norm.startswith("HIERARCH ESO INS")
                    or norm.startswith("HIERARCH ESO DET")
                    or norm.startswith("HIERARCH ESO PRO")
                    or norm in {
                        "DATE-OBS", "MJD-OBS", "EXPTIME", "INSTRUME",
                        "OBJECT", "ORIGIN", "ARCFILE", "ORIGFILE",
                    }
                ):
                    try:
                        value = hdr.get(key)
                        if value is not None:
                            keys[str(key)] = str(value)
                    except Exception:
                        pass
            result["hdus"].append({
                "index": index,
                "extname": str(hdr.get("EXTNAME", "")),
                "naxis": int(hdr.get("NAXIS", 0) or 0),
                "keys": keys,
            })
    return result


def write_sof(name: str, entries: list[tuple[Path, str]]) -> Path:
    SOF_DIR.mkdir(parents=True, exist_ok=True)
    path = SOF_DIR / f"{name}.sof"
    lines = [f"{p.resolve()} {tag}" for p, tag in entries]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path


def recipe_products(directory: Path) -> list[dict]:
    found = []
    for path in sorted(directory.rglob("*.fits")):
        try:
            with fits.open(path, memmap=False, ignore_missing_end=True) as hdul:
                category = ""
                for hdu in hdul:
                    category = (
                        hdu.header.get("HIERARCH ESO PRO CATG")
                        or hdu.header.get("PRO.CATG")
                        or ""
                    )
                    if category:
                        break
            if category:
                found.append({"path": path, "category": str(category)})
        except Exception as exc:
            emit(f"WARNING: cannot inspect output FITS {path}: {exc}")
    return found


def product_entries(products: list[dict], prefix: str) -> list[tuple[Path, str]]:
    return [
        (p["path"], p["category"])
        for p in products
        if p["category"].upper().startswith(prefix.upper())
    ]


def run_recipe(
    esorex: str,
    name: str,
    entries: list[tuple[Path, str]],
    *,
    recipe_args: list[str] | None = None,
    output_label: str | None = None,
    debug: bool = False,
) -> list[dict]:
    if not entries:
        raise RuntimeError(f"{name}: no input SOF entries were available")
    label = output_label or name
    out_dir = PRODUCTS / label
    out_dir.mkdir(parents=True, exist_ok=True)
    sof = write_sof(label, entries)
    log = LOGS / f"{label}.log"
    command = [esorex, f"--output-dir={out_dir}", name]
    if debug:
        command.append("--debug")
    if recipe_args:
        command.extend(recipe_args)
    command.append(str(sof))
    emit(f"RUN {name} ({label}): {len(entries)} SOF entries")
    emit("SOF " + str(sof))
    completed = subprocess.run(
        command,
        cwd=WORK,
        text=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        env=os.environ.copy(),
    )
    log.write_text(completed.stdout, encoding="utf-8", errors="replace")
    emit(f"{name} exit={completed.returncode}; log={log}")
    tail = completed.stdout.splitlines()[-35:]
    for line in tail:
        emit(line)
    if completed.returncode:
        raise RuntimeError(f"{name} failed with exit status {completed.returncode}; see {log}")
    products = recipe_products(out_dir)
    if not products:
        raise RuntimeError(f"{name} completed but no FITS products with PRO.CATG were found")
    for product in products:
        emit(f"PRODUCT {product['category']} {product['path']}")
    return products


def read_qc1(path: Path, arc_dp_id: str) -> dict | None:
    """Prefer exact QC1 arcfile identity, retaining both red-chip rows."""
    direct_path = path.parent / "arc_qc1_direct_arcfile_matches.csv"
    direct_rows = []
    if direct_path.exists():
        with direct_path.open(newline="", encoding="utf-8") as handle:
            direct_rows = [
                row for row in csv.DictReader(handle)
                if row.get("arc_dp_id") == arc_dp_id
            ]
    if direct_rows:
        # Use chip L for the scalar comparison; preserve both chip rows below.
        direct_rows.sort(key=lambda row: (row.get("qc1_chip") != "L", row.get("qc1_chip", "")))
        chosen = dict(direct_rows[0])
        chosen["match_class"] = "exact_arcfile_and_expected_chip"
        chosen["absolute_timestamp_difference_seconds"] = str(
            abs(float(chosen.get("qc1_timestamp_offset_seconds") or "nan"))
        )
        chosen["_direct_chip_rows"] = [
            {
                "chip": row.get("qc1_chip"),
                "arcfile": row.get("qc1_arcfile"),
                "pipefile": row.get("qc1_pipefile"),
                "timestamp_offset_seconds": row.get("qc1_timestamp_offset_seconds"),
                "resolving_power": row.get("qc1_resolving_power"),
                "resolving_power_rms": row.get("qc1_resolving_power_rms"),
                "fwhm_pixels": row.get("qc1_fwhm_pixels"),
                "nlin_sol": row.get("qc1_nlin_sol"),
                "mode": row.get("qc1_mode"),
                "central_wavelength_A": row.get("qc1_central_wavelength_A"),
                "binning": row.get("qc1_binning"),
                "slit_width_arcsec": row.get("qc1_slit_width_arcsec"),
            }
            for row in direct_rows
        ]
        return chosen

    # Explicitly labeled fallback for historical QC1 rows with NULL arcfile.
    if not path.exists():
        return None
    with path.open(newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            if row.get("arc_dp_id") == arc_dp_id:
                row["match_class"] = row.get("match_class") or "timestamp_fallback"
                return row
    return None


def extract_line_metrics(
    products: list[dict],
    arc_dp_id: str,
    qc1: dict | None,
    output_name: str = "reconstructed_line_widths",
) -> dict:
    rows = []
    summaries = []
    for product in products:
        if not product["category"].upper().startswith("LINE_TABLE_"):
            continue
        path = product["path"]
        with fits.open(path, memmap=False) as hdul:
            for hdu_index, hdu in enumerate(hdul):
                data = hdu.data
                names = list(getattr(data, "names", []) or [])
                lower_map = {str(n).lower(): n for n in names}
                required = {"wavec", "xwidth", "pixel"}
                if not required.issubset(lower_map):
                    continue

                # Pipeline 6.6.1 stores three line-table/window groups in one
                # product; extension headers/history label the windows.
                ext_header = hdu.header
                win = str(ext_header.get("EXTNAME", "")).upper()
                history_text = " ".join(str(x) for x in ext_header.get("HISTORY", []))
                if not win:
                    import re
                    match = re.search(r"WINDOW\s+([123])", history_text.upper())
                    win = f"WIN{match.group(1)}" if match else f"EXT{hdu_index}"
                select_col = lower_map.get("nlin sol") or lower_map.get("nlinsol")
                if select_col is None:
                    select_col = lower_map.get("select")

                for row_index, record in enumerate(data):
                    try:
                        wave = float(record[lower_map["wavec"]])
                        sigma = float(record[lower_map["xwidth"]])
                        dispersion = abs(float(record[lower_map["pixel"]]))
                        if not (math.isfinite(wave) and math.isfinite(sigma)
                                and math.isfinite(dispersion) and sigma > 0
                                and dispersion > 0):
                            continue
                        accepted_value = 1
                        if select_col is not None:
                            accepted_value = int(record[select_col])
                        if accepted_value != 1:
                            continue
                        fwhm_a = 2.354820045 * sigma * dispersion
                        resolving_power = wave / fwhm_a
                        rows.append({
                            "arc_dp_id": arc_dp_id,
                            "line_table_product": str(path.relative_to(ROOT)),
                            "product_category": product["category"],
                            "extension_index": hdu_index,
                            "window": win,
                            "row_index": row_index,
                            "wavec_A": wave,
                            "xwidth_sigma_pixels": sigma,
                            "local_dispersion_A_per_pixel": dispersion,
                            "fwhm_A": fwhm_a,
                            "resolving_power_R": resolving_power,
                            "accepted_flag": accepted_value,
                        })
                    except (TypeError, ValueError, OverflowError, KeyError):
                        continue

    if rows:
        line_csv = REPORTS / f"{output_name}.csv"
        with line_csv.open("w", newline="", encoding="utf-8") as handle:
            writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)

        by_window: dict[str, list[dict]] = {}
        for row in rows:
            by_window.setdefault(row["window"], []).append(row)
        for window, items in sorted(by_window.items()):
            summaries.append({
                "window": window,
                "accepted_line_count": len(items),
                "median_R": statistics.median(x["resolving_power_R"] for x in items),
                "median_FWHM_A": statistics.median(x["fwhm_A"] for x in items),
                "wavelength_min_A": min(x["wavec_A"] for x in items),
                "wavelength_max_A": max(x["wavec_A"] for x in items),
            })

    qc1_comparison = None
    if qc1:
        try:
            qc1_comparison = {
                "qc1_arc_dp_id": arc_dp_id,
                "qc1_match_class": qc1.get("match_class"),
                "qc1_match_basis": qc1.get("match_basis", "timestamp-and-chip fallback"),
                "qc1_time_difference_seconds": float(qc1.get("absolute_timestamp_difference_seconds") or "nan"),
                "qc1_timestamp_offset_seconds": float(
                    qc1.get("qc1_timestamp_offset_seconds")
                    or qc1.get("absolute_timestamp_difference_seconds")
                    or "nan"
                ),
                "qc1_arcfile": qc1.get("qc1_arcfile"),
                "qc1_pipefile": qc1.get("qc1_pipefile"),
                "qc1_chip": qc1.get("qc1_chip"),
                "qc1_direct_chip_rows": qc1.get("_direct_chip_rows", []),
                "qc1_mode": qc1.get("qc1_mode"),
                "qc1_central_wavelength_A": qc1.get("qc1_central_wavelength_A"),
                "qc1_binning": qc1.get("qc1_binning"),
                "qc1_slit_width_arcsec": qc1.get("qc1_slit_width_arcsec"),
                "qc1_resolving_power": float(qc1.get("qc1_resolving_power") or "nan"),
                "qc1_fwhm_pixels": float(qc1.get("qc1_fwhm_pixels") or "nan"),
            }
        except (TypeError, ValueError):
            qc1_comparison = {"qc1_row": qc1}

    return {
        "accepted_line_measurements": len(rows),
        "line_width_csv": str((REPORTS / "reconstructed_line_widths.csv").relative_to(ROOT))
            if rows else None,
        "window_summaries": summaries,
        "qc1_arc_cross_check": qc1_comparison,
        "formula": "FWHM_A = 2.354820045 * XWidth_pixels * abs(Pixel_A_per_pixel); R = WaveC_A / FWHM_A",
        "note": "These are reconstructed arc-line measurements, not the final effective LSF of the extracted/coadded SQUAD science spectrum.",
    }


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--esorex", default="esorex")
    parser.add_argument("--inventory", default="uves_lsf_results/uves_lsf_inventory.json")
    parser.add_argument("--qc1-matches", default="qc1_arc_results/arc_qc1_timestamp_matches.csv")
    args = parser.parse_args()

    for directory in (INPUT, SOF_DIR, PRODUCTS, LOGS, REPORTS):
        directory.mkdir(parents=True, exist_ok=True)

    inventory = load_inventory(ROOT / args.inventory)
    parent, selected = choose_records(inventory)
    selected_all = [{
        "dp_id": SCIENCE_PARENT,
        "eso_category": "SCIENCE_RED",
        "access_url": f"https://dataportal.eso.org/dataPortal/file/{SCIENCE_PARENT}",
    }] + selected

    manifest = {
        "science_parent": SCIENCE_PARENT,
        "science_target_context": "J003023-181956 provenance sample",
        "observation_date": OBS_DATE,
        "reported_calselector_mode": parent.get("reported_mode"),
        "reported_complete": parent.get("reported_complete"),
        "reported_certified": parent.get("reported_certified"),
        "selected_products": selected_all,
        "expected_counts": EXPECTED_COUNTS,
    }
    (REPORTS / "selected_calibration_manifest.json").write_text(
        json.dumps(manifest, indent=2), encoding="utf-8"
    )

    downloaded = {}
    header_audit = []
    for record in selected_all:
        path = download_one(record, INPUT)
        category = record["eso_category"]
        downloaded.setdefault(category, []).append(path)
        emit(f"DOWNLOADED {category} {record['dp_id']} {path.stat().st_size} bytes")
        header_audit.append({
            "dp_id": record["dp_id"],
            "eso_association_category": category,
            **header_snapshot(path),
        })

    (REPORTS / "fits_header_audit.json").write_text(
        json.dumps(header_audit, indent=2), encoding="utf-8"
    )

    # Preserve the installation and recipe registration context in the artifact.
    esorex = str(Path(args.esorex).expanduser())
    version = subprocess.run([esorex, "--version"], text=True, stdout=subprocess.PIPE,
                             stderr=subprocess.STDOUT, env=os.environ.copy())
    recipes = subprocess.run([esorex, "--recipes"], text=True, stdout=subprocess.PIPE,
                             stderr=subprocess.STDOUT, env=os.environ.copy())
    (REPORTS / "esorex_version.txt").write_text(version.stdout, encoding="utf-8")
    (REPORTS / "esorex_recipes.txt").write_text(recipes.stdout, encoding="utf-8")
    available = recipes.stdout.lower()
    required_recipes = [
        "uves_cal_mbias", "uves_cal_predict", "uves_cal_orderpos",
        "uves_cal_mflat", "uves_cal_wavecal",
    ]
    missing = [name for name in required_recipes if name not in available]
    if missing:
        raise RuntimeError(
            "UVES recipe plugins are not registered with EsoRex; "
            f"missing={missing}. Inspect reports/esorex_recipes.txt and install logs."
        )

    raw = {
        "SCIENCE_RED": downloaded["SCIENCE_RED"],
        "BIAS_RED": downloaded["BIAS_RED"],
        "FLAT_RED": downloaded["FLAT_RED"],
        "ORDER_FLAT_RED": downloaded["ORDER_FLAT_RED"],
        "ARC_LAMP_FORM_RED": downloaded["ARC_LAMP_FORM_RED"],
        "ARC_LAMP_RED": downloaded["ARC_LAMP_RED"],
        "LINE_REFER_TABLE": downloaded["LINE_REFER_TABLE"],
        "LINE_INTMON_TABLE": downloaded["LINE_INTMON_TABLE"],
    }

    # 1. Master bias from five same-night raw biases.
    mbias = run_recipe(
        esorex, "uves_cal_mbias",
        [(path, "BIAS_RED") for path in raw["BIAS_RED"]],
    )
    bias_products = product_entries(mbias, "MASTER_BIAS_")
    if not bias_products:
        raise RuntimeError("uves_cal_mbias did not emit MASTER_BIAS products")

    # 2. Physical-model prediction from the same-night red format-check arc.
    predict_entries = [
        (raw["ARC_LAMP_FORM_RED"][0], "ARC_LAMP_FORM_RED"),
        (raw["LINE_REFER_TABLE"][0], "LINE_REFER_TABLE"),
    ] + bias_products
    predict = run_recipe(esorex, "uves_cal_predict", predict_entries)
    # UVES pipeline 6.6.1 manual (10.3.2) lists the exact PRO.CATG
    # values produced by uves_cal_predict: LINE_GUESS_TAB_* and ORDER_GUESS_TAB_*.
    line_guess = product_entries(predict, "LINE_GUESS_TAB_")
    order_guess = product_entries(predict, "ORDER_GUESS_TAB_")
    if not line_guess or not order_guess:
        raise RuntimeError("uves_cal_predict did not emit both line- and order-guess tables")

    # 3. Trace the order positions using the same-night order-definition flat.
    orderpos = run_recipe(
        esorex, "uves_cal_orderpos",
        [(raw["ORDER_FLAT_RED"][0], "ORDER_FLAT_RED")] + order_guess + bias_products,
    )
    order_tables = product_entries(orderpos, "ORDER_TABLE_")
    if not order_tables:
        raise RuntimeError("uves_cal_orderpos did not emit ORDER_TABLE products")

    # 4. Create the master flat from same-night flat frames and traced orders.
    mflat = run_recipe(
        esorex, "uves_cal_mflat",
        [(path, "FLAT_RED") for path in raw["FLAT_RED"]]
        + bias_products + order_tables,
    )
    flat_products = product_entries(mflat, "MASTER_FLAT_")
    if not flat_products:
        raise RuntimeError("uves_cal_mflat did not emit MASTER_FLAT products")

    # 5. Reconstruct the wavelength solution from the associated same-night arc.
    wavecal_entries = (
        [(raw["ARC_LAMP_RED"][0], "ARC_LAMP_RED")]
        + order_tables + line_guess
        + [(raw["LINE_REFER_TABLE"][0], "LINE_REFER_TABLE"),
           (raw["LINE_INTMON_TABLE"][0], "LINE_INTMON_TABLE")]
        + bias_products + flat_products
    )
    bootstrap_wavecal = run_recipe(
        esorex,
        "uves_cal_wavecal",
        wavecal_entries,
        output_label="uves_cal_wavecal_bootstrap",
    )
    bootstrap_line_tables = product_entries(bootstrap_wavecal, "LINE_TABLE_")
    if not bootstrap_line_tables:
        raise RuntimeError("Bootstrap uves_cal_wavecal completed without LINE_TABLE products")

    qc1 = read_qc1(ROOT / args.qc1_matches, "UVES.2011-11-04T12:33:55.276")
    bootstrap_line_metrics = extract_line_metrics(
        bootstrap_line_tables,
        "UVES.2011-11-04T12:33:55.276",
        qc1,
        output_name="bootstrap_reconstructed_line_widths",
    )

    # ESO UVES manual 6.6.1, section 10.8.5: use a bootstrap line table to
    # reduce the science frame in debug mode and obtain the object-extraction
    # weight maps. These maps are then supplied to a second wavecal pass.
    science_reduce_entries = (
        [(raw["SCIENCE_RED"][0], "SCIENCE_RED")]
        + order_tables + bootstrap_line_tables
        + bias_products + flat_products
    )
    science_products = run_recipe(
        esorex,
        "uves_obs_scired",
        science_reduce_entries,
        debug=True,
        output_label="uves_obs_scired_bootstrap",
    )

    weight_paths = sorted({
        path for path in WORK.rglob("weights_*.fits")
        if path.is_file() and path.stat().st_size > 2880
    })
    if not weight_paths:
        raise RuntimeError(
            "uves_obs_scired --debug produced no weights_<chipid>.fits maps; "
            "inspect logs/uves_obs_scired_bootstrap.log and the uploaded debug products"
        )
    weight_entries = []
    for weight_path in weight_paths:
        chip_id = weight_path.stem.removeprefix("weights_").upper()
        if not chip_id or not chip_id.replace("_", "").isalnum():
            raise RuntimeError(f"Cannot infer UVES chip ID from weight map: {weight_path.name}")
        weight_entries.append((weight_path, f"WEIGHTS_{chip_id}"))
        emit(f"SCIENCE_WEIGHT_MAP WEIGHTS_{chip_id} {weight_path}")

    weighted_wavecal_entries = wavecal_entries + weight_entries
    weighted_wavecal = run_recipe(
        esorex,
        "uves_cal_wavecal",
        weighted_wavecal_entries,
        recipe_args=["--uves_cal_wavecal.extract.method=weighted"],
        output_label="uves_cal_wavecal_weighted",
    )
    weighted_line_tables = product_entries(weighted_wavecal, "LINE_TABLE_")
    if not weighted_line_tables:
        raise RuntimeError("Weighted uves_cal_wavecal completed without LINE_TABLE products")
    weighted_line_metrics = extract_line_metrics(
        weighted_line_tables,
        "UVES.2011-11-04T12:33:55.276",
        qc1,
        output_name="weighted_reconstructed_line_widths",
    )

    report = {
        "status": "success",
        "pipeline": "ESO UVES pipeline 6.6.1",
        "science_parent": SCIENCE_PARENT,
        "science_frame_category": "SCIENCE_RED",
        "arc_used": "UVES.2011-11-04T12:33:55.276",
        "format_check_arc_used": "UVES.2011-11-04T12:23:36.173",
        "same_night_calibrations": {
            key: len(value) for key, value in raw.items()
        },
        "products": {
            "master_bias": [{"category": tag, "path": str(path.relative_to(ROOT))}
                            for path, tag in bias_products],
            "line_guess": [{"category": tag, "path": str(path.relative_to(ROOT))}
                           for path, tag in line_guess],
            "order_guess": [{"category": tag, "path": str(path.relative_to(ROOT))}
                            for path, tag in order_guess],
            "order_table": [{"category": tag, "path": str(path.relative_to(ROOT))}
                            for path, tag in order_tables],
            "master_flat": [{"category": tag, "path": str(path.relative_to(ROOT))}
                            for path, tag in flat_products],
            "bootstrap_line_table": [{"category": tag, "path": str(path.relative_to(ROOT))}
                                     for path, tag in bootstrap_line_tables],
            "science_reduction": [{"category": p["category"], "path": str(p["path"].relative_to(ROOT))}
                                  for p in science_products],
            "science_weight_maps": [{"category": tag, "path": str(path.relative_to(ROOT))}
                                    for path, tag in weight_entries],
            "weighted_line_table": [{"category": tag, "path": str(path.relative_to(ROOT))}
                                    for path, tag in weighted_line_tables],
        },
        "bootstrap_line_metrics": bootstrap_line_metrics,
        "weighted_line_metrics": weighted_line_metrics,
        "line_metrics": weighted_line_metrics,
        "limits": [
            "This reconstructs one raw red-arm calibration chain from provenance-associated frames; it does not reproduce the entire historical ESO reduction environment.",
            "The wavelength-calibration arc is joined to QC1 by exact normalized arcfile and expected chip; the format-check frame is retained through the provenance association.",
            "The first LINE_TABLE is a bootstrap table. The reported weighted LINE_TABLE uses pixel weights generated from one contributing raw science exposure, following the ESO UVES 6.6.1 object-weighted procedure.",
            "This single-exposure reconstruction does not reproduce the complete historical reduction environment or prove byte identity with the processed calibration applied to the SQUAD Phase-3 product.",
            "The final effective SQUAD coadd LSF may still differ because of multiple-exposure combination, slit illumination, seeing, extraction, wavelength resampling and coaddition history.",
        ],
    }
    (REPORTS / "wavecal_reconstruction_summary.json").write_text(
        json.dumps(report, indent=2), encoding="utf-8"
    )
    emit("UVES_WAVECAL_POC_SUMMARY=" + json.dumps({
        "status": report["status"],
        "bootstrap_line_table_products": len(bootstrap_line_tables),
        "bootstrap_accepted_line_measurements": bootstrap_line_metrics["accepted_line_measurements"],
        "science_weight_map_count": len(weight_entries),
        "weighted_line_table_products": len(weighted_line_tables),
        "weighted_accepted_line_measurements": weighted_line_metrics["accepted_line_measurements"],
        "weighted_window_summaries": weighted_line_metrics["window_summaries"],
        "qc1_cross_check": weighted_line_metrics["qc1_arc_cross_check"],
    }))
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except Exception as exc:
        REPORTS.mkdir(parents=True, exist_ok=True)
        failure = {
            "status": "failed",
            "error_type": type(exc).__name__,
            "error": str(exc),
        }
        (REPORTS / "wavecal_reconstruction_summary.json").write_text(
            json.dumps(failure, indent=2), encoding="utf-8"
        )
        emit("UVES_WAVECAL_POC_FAILURE=" + json.dumps(failure))
        raise
