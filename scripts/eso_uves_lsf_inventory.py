#!/usr/bin/env python3
"""Trace SQUAD provenance to UVES LINE_TABLE calibrations and inspect LSF diagnostics."""
from __future__ import annotations

import csv
import json
import re
import time
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np
from astropy.io import fits

ROOT = Path.cwd()
DATA = ROOT / "uves_lsf_data"
OUT = ROOT / "uves_lsf_results"
DATA.mkdir(exist_ok=True)
OUT.mkdir(exist_ok=True)

SAMPLES = [
    ("J000149-015939", "ADP.2019-03-12T05:26:43.817"),
    ("J003023-181956", "ADP.2019-03-12T05:26:43.868"),
    ("J010516-184642", "ADP.2019-03-12T05:26:43.955"),
]
ESO_FILE_URL = "https://dataportal.eso.org/dataPortal/file/{dp_id}"
DATALINK_URL = "https://archive.eso.org/datalink/links"
HEADERS = {"User-Agent": "SQUAD-UVES-LSF-research/1.0 (reproducibility workflow)"}


def fetch(url: str, destination: Path | None = None, retries: int = 4) -> bytes:
    last = None
    for attempt in range(retries):
        try:
            req = urllib.request.Request(url, headers=HEADERS)
            with urllib.request.urlopen(req, timeout=180) as response:
                payload = response.read()
            if destination is not None:
                destination.write_bytes(payload)
            return payload
        except Exception as exc:
            last = exc
            time.sleep(2.0 * (attempt + 1))
    raise RuntimeError(f"Download failed after {retries} attempts: {url}: {last}")


def decode_value(value):
    if isinstance(value, bytes):
        return value.decode("utf-8", errors="replace").strip()
    if isinstance(value, np.bytes_):
        return bytes(value).decode("utf-8", errors="replace").strip()
    return str(value).strip()


def provenance_from_product(path: Path):
    header_values = []
    prov = []
    with fits.open(path, memmap=True) as hdus:
        for hdu_index, hdu in enumerate(hdus):
            for key in hdu.header.keys():
                value = hdu.header.get(key)
                if value is None:
                    continue
                key_upper = str(key).upper()
                if ("PROV" in key_upper or key_upper in {"ARCFILE", "ORIGFILE", "PROVXTN"} or
                        "OBID" in key_upper or "OBS.ID" in key_upper):
                    header_values.append({
                        "hdu": hdu_index, "key": str(key), "value": decode_value(value)
                    })
                    if re.fullmatch(r"PROV\d+", key_upper):
                        prov.append(decode_value(value))

            if str(hdu.header.get("EXTNAME", "")).upper() == "PHASE3PROVENANCE":
                data = hdu.data
                if data is not None and getattr(data, "names", None):
                    names = {name.upper(): name for name in data.names}
                    if "PROV" in names:
                        for value in data[names["PROV"]]:
                            prov.append(decode_value(value))

        primary = hdus[0].header
        has_prov_extension = bool(primary.get("PROVXTN", False))
        primary_keys = list(primary.keys())

    # Keep only actual ESO archive-like provenance identifiers; preserve all
    # original values in the JSON inventory for auditability.
    raw_ids = []
    for value in prov:
        value = value.strip().strip("'\"")
        value = re.sub(r"\.fits(\.fz)?$", "", value, flags=re.I)
        if re.match(r"^UVES\.\d{4}-\d\d-\d\dT", value, re.I):
            raw_ids.append(value)
    raw_ids = sorted(set(raw_ids))
    return {
        "provxtn": has_prov_extension,
        "raw_dp_ids": raw_ids,
        "provenance_value_count": len(prov),
        "header_provenance_and_observation_keys": header_values,
        "primary_header_keyword_count": len(primary_keys),
    }


def parse_votable(xml_bytes: bytes):
    root = ET.fromstring(xml_bytes)
    ns = {"v": "http://www.ivoa.net/xml/VOTable/v1.3"}
    fields = root.findall(".//v:FIELD", ns)
    names = [f.attrib.get("name", f"col{i}") for i, f in enumerate(fields)]
    rows = []
    for tr in root.findall(".//v:TR", ns):
        values = [td.text or "" for td in tr.findall("v:TD", ns)]
        rows.append(dict(zip(names, values)))
    return rows


def parse_description_flags(description: str):
    """Parse key="value" flags embedded in ESO DataLink descriptions."""
    return {
        key: value
        for key, value in re.findall(r'([A-Za-z_][A-Za-z0-9_]*)="([^"]*)"', description or "")
    }


def archive_id_from_ivo(identifier: str):
    """Convert ivo://eso.org/ID?DP.ID to its ESO DP.ID identifier."""
    value = str(identifier or "")
    return value.split("?", 1)[1] if "?" in value else value


def archive_dp_id_from_access_url(access_url: str):
    """Read the actual calibration DP.ID from the DataLink file download URL.

    In ESO DataLink rows, the ID field identifies the parent science dataset;
    the calibration dataset identifier is the basename in access_url.
    """
    path = urllib.parse.urlparse(str(access_url or "")).path
    value = path.rsplit("/", 1)[-1]
    return re.sub(r"\.fits(?:\.fz|\.Z)?$", "", value, flags=re.I)


def calibration_associations(raw_dp_id: str):
    identifier = f"ivo://eso.org/ID?{raw_dp_id}"
    url = DATALINK_URL + "?" + urllib.parse.urlencode({
        "ID": identifier,
        "eso_download": "calSelector_raw2master",
    })
    xml = fetch(url)
    rows = parse_votable(xml)
    main = next((r for r in rows if r.get("semantics") == "#this"), {})
    calibration_rows = [r for r in rows if r.get("semantics") == "#calibration"]
    line_tables = [
        r for r in calibration_rows
        if "LINE_TABLE" in str(r.get("eso_category", "")).upper()
    ]
    raw_arc_rows = [
        r for r in calibration_rows
        if str(r.get("eso_category", "")).upper().startswith("ARC_LAMP")
    ]
    main_description = main.get("description", "")
    return {
        "url": url,
        "rows": rows,
        "main_description": main_description,
        "main_flags": parse_description_flags(main_description),
        "line_tables": line_tables,
        "all_calibrations": calibration_rows,
        "raw_arc_exposures": [
            {
                "dp_id": archive_dp_id_from_access_url(r.get("access_url", "")),
                "ivo_id": r.get("ID", ""),
                "eso_category": r.get("eso_category", ""),
                "access_url": r.get("access_url", ""),
                "description": r.get("description", ""),
            }
            for r in raw_arc_rows
        ],
        "row_count": len(rows),
    }


def header_qc_values(hdu):
    out = {}
    for key in hdu.header.keys():
        upper = str(key).upper()
        if any(token in upper for token in ("QC", "RESOL", "FWHM", "SLIT", "WLEN", "SPEC_RES")):
            value = hdu.header.get(key)
            if value is not None:
                out[str(key)] = decode_value(value)
    return out


def to_float_array(values):
    try:
        arr = np.asarray(values, dtype=float).squeeze()
        if arr.ndim == 1 and arr.size:
            return arr
    except Exception:
        return None
    return None


def inspect_line_table(path: Path, raw_dp_id: str, row: dict):
    item = {
        "raw_dp_id": raw_dp_id,
        "calibration_dp_id": row.get("ID", ""),
        "eso_category": row.get("eso_category", ""),
        "description": row.get("description", ""),
        "downloaded_file": path.name,
        "hdus": [],
        "derived_resolution_points": [],
    }
    with fits.open(path, memmap=True) as hdus:
        for i, hdu in enumerate(hdus):
            hdu_info = {
                "index": i, "extname": str(hdu.header.get("EXTNAME", hdu.name)),
                "rows": int(len(hdu.data)) if getattr(hdu, "data", None) is not None and
                        hasattr(hdu.data, "__len__") else None,
                "columns": [], "qc_header": header_qc_values(hdu),
                "history_cards": [str(v) for v in hdu.header.get("HISTORY", [])],
                "extraction_window": (
                    int(match.group(1))
                    if (match := re.search(r"WIN([123])", str(hdu.header.get("EXTNAME", hdu.name)).upper()))
                    else None
                ),
            }
            data = hdu.data
            if getattr(data, "names", None):
                names = list(data.names)
                hdu_info["columns"] = names
                upper = {n.upper(): n for n in names}
                arrays = {n.upper(): to_float_array(data[n]) for n in names}
                nrow = len(data)

                # Identify likely wavelength, resolving-power, width, pixel and order columns.
                def pick(patterns):
                    for pat in patterns:
                        for key in upper:
                            if re.fullmatch(pat, key):
                                return key
                    return None

                wave_key = pick([r"WAVEC", r"WAVE", r"WAVELENGTH", r"LAMBDA", r"WLEN", r"LINE_WAVE"])
                resol_key = pick([r"RESOL", r"RESOLUTION", r"RES_POWER", r"RPOWER", r"R"])
                fwhm_a_key = pick([r"FWHM_A", r"FWHMANG", r"FWHM_ANG", r"FWHM_WAVE", r"FWHM[AÅ]"])
                fwhm_pix_key = pick([r"FWHM", r"FWHM_PIX", r"WIDTH", r"LINE_FWHM"])
                sigma_pix_key = pick([r"XWIDTH", r"LINE_SIGMA", r"SIGMA_PIX"])
                local_dispersion_key = pick([r"PIXEL", r"DISP", r"DLAMBDA_DPIX"])
                # Select marks catalogue-identified lines; NLinSol marks those
                # actually accepted for the polynomial wavelength solution.
                # Prefer the latter when constructing the fit-resolution sample.
                selected_key = pick([r"NLINSOL", r"SELECT"])
                # Pixel in the current UVES line-table schema is local dispersion
                # [A/pixel], not a detector coordinate.
                x_key = pick([r"X", r"XPOS", r"XPIXEL", r"PIXELPOS", r"LINE_X"])
                order_key = pick([r"ORDER", r"EORDER", r"ECHELLE_ORDER", r"ORD"])

                wave = arrays.get(wave_key) if wave_key else None
                resol = arrays.get(resol_key) if resol_key else None
                fwhm_a = arrays.get(fwhm_a_key) if fwhm_a_key else None
                fwhm_pix = arrays.get(fwhm_pix_key) if fwhm_pix_key else None
                x = arrays.get(x_key) if x_key else None
                order = arrays.get(order_key) if order_key else None
                sigma_pix = arrays.get(sigma_pix_key) if sigma_pix_key else None
                local_dispersion = arrays.get(local_dispersion_key) if local_dispersion_key else None
                selected = arrays.get(selected_key) if selected_key else None

                def record_points(w, r, source):
                    if w is None or r is None:
                        return
                    n = min(len(w), len(r))
                    good = np.isfinite(w[:n]) & np.isfinite(r[:n]) & (w[:n] > 0) & (r[:n] > 0)
                    for wi, ri in zip(w[:n][good], r[:n][good]):
                        item["derived_resolution_points"].append({
                            "raw_dp_id": raw_dp_id,
                            "calibration_dp_id": row.get("ID", ""),
                            "extension": hdu_info["extname"],
                            "wavelength_A": float(wi),
                            "resolving_power": float(ri),
                            "method": source,
                        })

                if wave is not None and resol is not None:
                    record_points(wave, resol, "direct line-table resolution column")
                if wave is not None and fwhm_a is not None:
                    n = min(len(wave), len(fwhm_a))
                    with np.errstate(divide="ignore", invalid="ignore"):
                        rr = wave[:n] / fwhm_a[:n]
                    record_points(wave[:n], rr, "wavelength divided by tabulated FWHM_A")

                # Current UVES LINE_TABLE schema documents XWidth as a Gaussian
                # sigma in detector pixels, WaveC as wavelength [A], and Pixel
                # as local dispersion [A/pixel]. Thus FWHM_A = 2.354820045 *
                # XWidth * abs(Pixel), and resolving power R = WaveC/FWHM_A.
                if wave is not None and sigma_pix is not None and local_dispersion is not None:
                    n = min(len(wave), len(sigma_pix), len(local_dispersion))
                    good = (np.isfinite(wave[:n]) & np.isfinite(sigma_pix[:n]) &
                            np.isfinite(local_dispersion[:n]) & (wave[:n] > 0) &
                            (sigma_pix[:n] > 0) & (np.abs(local_dispersion[:n]) > 0))
                    if selected is not None:
                        n = min(n, len(selected))
                        good = good[:n] & (selected[:n] == 1)
                    if order is not None:
                        n = min(n, len(order))
                        good = good[:n]
                    fwhm_pix = 2.354820045 * sigma_pix[:n]
                    fwhm_ang = fwhm_pix * np.abs(local_dispersion[:n])
                    with np.errstate(divide="ignore", invalid="ignore"):
                        rr = wave[:n] / fwhm_ang
                    good &= np.isfinite(rr) & (rr > 0)
                    window_match = re.search(
                        r"WIN([123])", str(hdu.header.get("EXTNAME", hdu.name)).upper()
                    )
                    window_number = int(window_match.group(1)) if window_match else None
                    for k in np.flatnonzero(good):
                        item["derived_resolution_points"].append({
                            "raw_dp_id": raw_dp_id,
                            "calibration_dp_id": row.get("ID", ""),
                            "extension": hdu_info["extname"],
                            "extension_index": i,
                            "extraction_window": window_number,
                            "echelle_order": int(order[k]) if order is not None and k < len(order) else None,
                            "wavelength_A": float(wave[k]),
                            "sigma_pixels": float(sigma_pix[k]),
                            "fwhm_pixels": float(fwhm_pix[k]),
                            "local_dispersion_A_per_pixel": float(local_dispersion[k]),
                            "fwhm_A": float(fwhm_ang[k]),
                            "resolving_power": float(rr[k]),
                            "selection_column": selected_key,
                            "method": "Gaussian FWHM=2.354820045*XWidth*Pixel; R=WaveC/FWHM_A",
                        })

                # If FWHM is in detector pixels, derive d(lambda)/d(pixel) within echelle order.
                # This only gives valid R if the table supplies measured pixel centroids plus wavelengths.
                if (wave is not None and fwhm_pix is not None and x is not None
                        and x_key != local_dispersion_key):
                    n = min(len(wave), len(fwhm_pix), len(x))
                    if order is not None:
                        n = min(n, len(order))
                        groups = np.unique(order[:n][np.isfinite(order[:n])])
                    else:
                        groups = np.array([0])
                    for grp in groups:
                        mask = np.ones(n, dtype=bool) if order is None else order[:n] == grp
                        mask &= np.isfinite(wave[:n]) & np.isfinite(fwhm_pix[:n]) & np.isfinite(x[:n])
                        if mask.sum() < 4:
                            continue
                        idx = np.flatnonzero(mask)
                        idx = idx[np.argsort(x[idx])]
                        disp = np.gradient(wave[idx], x[idx])
                        with np.errstate(divide="ignore", invalid="ignore"):
                            fwhm_ang = np.abs(fwhm_pix[idx] * disp)
                            rr = wave[idx] / fwhm_ang
                        record_points(wave[idx], rr, "FWHM_pix times local d(lambda)/d(pixel)")

                hdu_info["column_roles_detected"] = {
                    "wavelength": wave_key,
                    "resolving_power": resol_key,
                    "fwhm_angstrom": fwhm_a_key,
                    "fwhm_pixels": fwhm_pix_key,
                    "gaussian_sigma_pixels": sigma_pix_key,
                    "local_dispersion_A_per_pixel": local_dispersion_key,
                    "line_selection": selected_key,
                    "pixel_centroid": x_key,
                    "echelle_order": order_key,
                }
            item["hdus"].append(hdu_info)

    return item


def main():
    report = {
        "title": "ESO UVES SQUAD provenance-linked calibration and LSF inventory",
        "samples": [],
        "calibration_associations": [],
        "line_table_products": [],
        "limitations": [
            "A Phase-3 SQUAD coadd may combine multiple raw science exposures; all provenance identifiers are enumerated where provided.",
            "ESO CalSelector associations are reported with their completeness/certification descriptions; they are not assumed valid just because a URL exists.",
            "The UVES LINE_TABLE calibration is the intended source of wavelength-dependent arc-line resolution/FWHM diagnostics.",
            "Arc-line widths are instrumental diagnostics, but may not exactly equal the effective LSF of a resampled/coadded SQUAD 1D spectrum.",
            "If a calibration table exposes only aggregate QC values and not line-by-line widths, no invented wavelength-resolved LSF curve is produced.",
            "A physically accurate final LSF should account for slit illumination, extraction, detector sampling, wavelength resampling and the coaddition history."
        ]
    }
    all_raw_ids = set()

    for target, dp_id in SAMPLES:
        print(f"Inspecting Phase-3 product {target} {dp_id}", flush=True)
        phase_path = DATA / f"{target}.fits"
        if not phase_path.exists() or phase_path.stat().st_size < 100_000:
            fetch(ESO_FILE_URL.format(dp_id=dp_id), phase_path)
        provenance = provenance_from_product(phase_path)
        all_raw_ids.update(provenance["raw_dp_ids"])
        report["samples"].append({
            "target": target, "phase3_dp_id": dp_id,
            "downloaded_bytes": phase_path.stat().st_size,
            **provenance,
        })
        print(f"  {len(provenance['raw_dp_ids'])} raw science provenance IDs", flush=True)

    for idx, raw_id in enumerate(sorted(all_raw_ids), start=1):
        print(f"CalSelector {idx}/{len(all_raw_ids)}: {raw_id}", flush=True)
        try:
            assoc = calibration_associations(raw_id)
            main_desc = assoc["main_description"]
            compact = {
                "raw_dp_id": raw_id,
                "requested_mode": "Raw2Master",
                "reported_mode": assoc["main_flags"].get("mode", ""),
                "reported_certified": assoc["main_flags"].get("certified", ""),
                "reported_complete": assoc["main_flags"].get("complete", ""),
                "reported_messages": assoc["main_flags"].get("messages", ""),
                "row_count": assoc["row_count"],
                "main_description": main_desc,
                "line_table_count": len(assoc["line_tables"]),
                "raw_arc_exposure_count": len(assoc["raw_arc_exposures"]),
                "raw_arc_exposures": assoc["raw_arc_exposures"],
                "calibration_records": [
                    {
                        "dp_id": archive_dp_id_from_access_url(r.get("access_url", "")),
                        "ivo_id": r.get("ID", ""),
                        "eso_category": r.get("eso_category", ""),
                        "access_url": r.get("access_url", ""),
                        "description": r.get("description", ""),
                    }
                    for r in assoc["all_calibrations"]
                ],
                "all_calibration_categories": sorted(set(
                    str(r.get("eso_category", "")) for r in assoc["all_calibrations"]
                )),
            }
            report["calibration_associations"].append(compact)

            for j, line_row in enumerate(assoc["line_tables"]):
                access_url = line_row.get("access_url", "")
                if not access_url:
                    continue
                cal_id = line_row.get("ID") or f"{raw_id}_line_table_{j}"
                safe_id = re.sub(r"[^A-Za-z0-9_.-]+", "_", cal_id)
                cal_path = DATA / f"{safe_id}.fits"
                if not cal_path.exists() or cal_path.stat().st_size < 1000:
                    try:
                        fetch(access_url, cal_path)
                    except Exception as exc:
                        report["line_table_products"].append({
                            "raw_dp_id": raw_id, "calibration_dp_id": cal_id,
                            "eso_category": line_row.get("eso_category", ""),
                            "download_error": str(exc), "access_url": access_url,
                        })
                        continue
                try:
                    inspected = inspect_line_table(cal_path, raw_id, line_row)
                    report["line_table_products"].append(inspected)
                    print(f"  downloaded and inspected {cal_id}: {len(inspected['derived_resolution_points'])} derived R points", flush=True)
                except Exception as exc:
                    report["line_table_products"].append({
                        "raw_dp_id": raw_id, "calibration_dp_id": cal_id,
                        "eso_category": line_row.get("eso_category", ""),
                        "inspection_error": str(exc), "file": cal_path.name,
                    })
        except Exception as exc:
            report["calibration_associations"].append({
                "raw_dp_id": raw_id, "association_error": str(exc)
            })
            print(f"  CalSelector error: {exc}", flush=True)

    resolution_points = []
    for product in report["line_table_products"]:
        resolution_points.extend(product.get("derived_resolution_points", []))

    report["aggregate"] = {
        "phase3_products": len(report["samples"]),
        "unique_raw_science_exposures": len(all_raw_ids),
        "calselector_associations": len(report["calibration_associations"]),
        "associations_reported_as_raw2raw_fallback": sum(
            str(r.get("reported_mode", "")).lower() == "raw2raw"
            for r in report["calibration_associations"]
        ),
        "associations_with_line_table": sum(
            int(r.get("line_table_count", 0)) > 0 for r in report["calibration_associations"]
        ),
        "unique_raw_arc_exposures": len({
            arc.get("dp_id")
            for assoc in report["calibration_associations"]
            for arc in assoc.get("raw_arc_exposures", [])
            if arc.get("dp_id")
        }),
        "line_table_products_inspected": sum(
            "hdus" in r for r in report["line_table_products"]
        ),
        "wavelength_resolved_R_points": len(resolution_points),
        "wavelength_range_A": (
            [float(min(r["wavelength_A"] for r in resolution_points)),
             float(max(r["wavelength_A"] for r in resolution_points))]
            if resolution_points else None
        ),
    }
    (OUT / "uves_lsf_inventory.json").write_text(json.dumps(report, indent=2, allow_nan=False))
    with (OUT / "calibration_associations.csv").open("w", newline="") as f:
        fields = ["raw_dp_id", "requested_mode", "reported_mode", "reported_certified",
                  "reported_complete", "reported_messages", "row_count", "main_description",
                  "line_table_count", "raw_arc_exposure_count", "raw_arc_exposures",
                  "all_calibration_categories", "association_error"]
        writer = csv.DictWriter(f, fieldnames=fields)
        writer.writeheader()
        for row in report["calibration_associations"]:
            writer.writerow({k: row.get(k, "") for k in fields})
    with (OUT / "wavelength_resolved_R_points.csv").open("w", newline="") as f:
        fields = ["raw_dp_id", "calibration_dp_id", "extension", "extension_index",
                  "extraction_window", "echelle_order", "wavelength_A", "sigma_pixels",
                  "fwhm_pixels", "local_dispersion_A_per_pixel", "fwhm_A",
                  "resolving_power", "selection_column", "method"]
        writer = csv.DictWriter(f, fieldnames=fields)
        writer.writeheader()
        writer.writerows(resolution_points)
    print("UVES_LSF_AGGREGATE=" + json.dumps(report["aggregate"]), flush=True)


if __name__ == "__main__":
    main()
