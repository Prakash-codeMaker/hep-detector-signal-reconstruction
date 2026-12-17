#!/usr/bin/env python3
"""Download and inspect matched ESO Phase-3 asteroid spectra; use IAG solar flux atlas as a high-resolution reference.

Selection is deliberately restricted to single-night 2010 Ceres and 2012
IRIS/EROS OBs that match the published asteroid log and whose raw OB IDs join
to Phase-3 ObsCore products. The 2011 Ceres multi-night OB and 2006 IRIS
slit-metadata discrepancy are excluded from this first clean sample.
"""
from __future__ import annotations

import csv
import json
import hashlib
import math
import ssl
import urllib.request
import zipfile
from pathlib import Path

import numpy as np
from astropy.io import fits
from astroquery.eso import Eso

ROOT = Path.cwd()
INVENTORY = ROOT / "asteroid_lsf_results" / "eso_uves_asteroid_archive_inventory.json"
OUT = ROOT / "asteroid_spectra_probe"
DATA = OUT / "phase3_spectra"

# Distinct single-night observing blocks selected from the published Table 2.
SELECTED_OBS_IDS = {
    "200208308", "200208466", "200208564",
    "200226811", "200226861", "200226890", "200226911",
    "200226952", "200227511", "200227576", "200227619",
}
MIN_SNR = 30.0


def scalar(value):
    if value is None:
        return None
    try:
        if hasattr(value, "item"):
            value = value.item()
    except Exception:
        pass
    if isinstance(value, bytes):
        return value.decode("utf-8", errors="replace").strip()
    return value


def inspect_fits(path: Path, dp_id: str, meta: dict) -> dict:
    item = {
        "dp_id": dp_id,
        "local_file": str(path.relative_to(ROOT)),
        "file_size_bytes": path.stat().st_size,
        "target_name": meta.get("target_name"),
        "obs_id": meta.get("obs_id"),
        "snr_obscore": meta.get("snr"),
        "em_min_m": meta.get("em_min"),
        "em_max_m": meta.get("em_max"),
        "hdus": [],
        "spectrum_arrays": [],
    }
    with fits.open(path, memmap=False) as hdul:
        for index, hdu in enumerate(hdul):
            hdr = hdu.header
            data = hdu.data
            names = list(getattr(data, "names", []) or [])
            info = {
                "index": index,
                "extname": str(hdr.get("EXTNAME", hdu.name)),
                "data_shape": list(data.shape) if getattr(data, "shape", None) else None,
                "columns": names,
                "column_metadata": [
                    {"name": col.name, "format": col.format, "unit": col.unit, "dim": col.dim}
                    for col in getattr(hdu, "columns", [])
                ],
                "header": {
                    key: scalar(hdr.get(key))
                    for key in (
                        "INSTRUME", "OBJECT", "DATE-OBS", "MJD-OBS", "EXPTIME",
                        "ARM", "HIERARCH ESO INS MODE", "HIERARCH ESO INS GRAT1 WLEN",
                        "HIERARCH ESO INS GRAT2 WLEN", "HIERARCH ESO INS SLIT1 WID",
                        "HIERARCH ESO QC RESOL", "CRVAL1", "CDELT1", "CRPIX1",
                        "CTYPE1", "BUNIT", "EXTNAME"
                    ) if hdr.get(key) is not None
                },
            }
            item["hdus"].append(info)
            if data is None:
                continue
            if names:
                upper = {name.upper(): name for name in names}
                wave_key = next((upper[x] for x in ("WAVE", "WAVELENGTH", "LAMBDA") if x in upper), None)
                flux_key = next((upper[x] for x in ("FLUX", "SPEC", "SCI") if x in upper), None)
                err_key = next((upper[x] for x in ("ERR", "ERROR", "SIGMA") if x in upper), None)
                if wave_key or flux_key:
                    detail = {
                        "hdu": index, "extname": info["extname"],
                        "wave_column": wave_key, "flux_column": flux_key,
                        "error_column": err_key, "row_count": len(data),
                    }
                    if wave_key:
                        wave = np.asarray(data[wave_key][0], dtype=float).ravel()
                        detail.update({
                            "wave_points": int(wave.size),
                            "wave_min": float(np.nanmin(wave)),
                            "wave_max": float(np.nanmax(wave)),
                            "wave_median_step": float(np.nanmedian(np.diff(wave))) if wave.size > 1 else None,
                        })
                    if flux_key:
                        flux = np.asarray(data[flux_key][0], dtype=float).ravel()
                        detail.update({
                            "flux_points": int(flux.size),
                            "flux_median": float(np.nanmedian(flux)),
                            "flux_p01": float(np.nanpercentile(flux, 1)),
                            "flux_p99": float(np.nanpercentile(flux, 99)),
                        })
                    if err_key:
                        err = np.asarray(data[err_key][0], dtype=float).ravel()
                        detail["error_median"] = float(np.nanmedian(err))
                    item["spectrum_arrays"].append(detail)
            elif getattr(data, "ndim", 0) >= 1:
                item["spectrum_arrays"].append({
                    "hdu": index, "extname": info["extname"],
                    "array_shape": list(data.shape),
                    "numeric_dtype": str(getattr(data, "dtype", "")),
                })
    return item


def main() -> None:
    OUT.mkdir(exist_ok=True)
    DATA.mkdir(parents=True, exist_ok=True)
    inventory = json.loads(INVENTORY.read_text(encoding="utf-8"))
    selected = []
    for product in inventory.get("obscore_candidate_rows", []):
        obs_id = str(product.get("obs_id") or "")
        try:
            snr = float(product.get("snr") or "nan")
        except (TypeError, ValueError):
            snr = float("nan")
        if obs_id not in SELECTED_OBS_IDS or not math.isfinite(snr) or snr < MIN_SNR:
            continue
        selected.append(product)

    # Keep one row per Phase-3 DP.ID and preserve the two arms as separate products.
    by_id = {str(x["dp_id"]): x for x in selected if x.get("dp_id")}
    selected = sorted(by_id.values(), key=lambda x: (str(x.get("obs_id")), str(x.get("dp_id"))))
    if not selected:
        raise RuntimeError("No Phase-3 spectra passed the provenance and SNR selection")

    eso = Eso()
    download_results = []
    for product in selected:
        dp_id = str(product["dp_id"])
        try:
            returned = eso.retrieve_data(dp_id, destination=str(DATA))
            paths = [Path(x) for x in (returned if isinstance(returned, (list, tuple)) else [returned]) if x]
            # Astroquery may return a path string, a list of paths, or None.
            existing = [p for p in paths if p.exists()]
            if not existing:
                candidates = list(DATA.glob(f"*{dp_id}*"))
                existing = candidates
            download_results.append({
                "dp_id": dp_id, "obs_id": str(product.get("obs_id")),
                "status": "downloaded" if existing else "no_local_file_returned",
                "paths": [str(p.relative_to(ROOT)) for p in existing],
            })
        except Exception as exc:
            download_results.append({
                "dp_id": dp_id, "obs_id": str(product.get("obs_id")),
                "status": "download_error", "error": repr(exc),
            })

    # GitHub artifact downloads must be portable to Windows/NTFS: ESO DP.ID
    # filenames contain colons, so normalize only the local copy names.
    for result in download_results:
        safe_paths = []
        for rel in result.get("paths", []):
            original = ROOT / rel
            safe_name = original.name.replace(":", "-")
            safe_path = original.with_name(safe_name)
            if original.exists() and original != safe_path:
                original.rename(safe_path)
            safe_paths.append(str(safe_path.relative_to(ROOT)))
        result["paths"] = safe_paths

    inspected = []
    for result in download_results:
        for rel in result.get("paths", []):
            path = ROOT / rel
            if path.is_file():
                meta = by_id.get(result["dp_id"], {})
                try:
                    inspected.append(inspect_fits(path, result["dp_id"], meta))
                except Exception as exc:
                    inspected.append({
                        "dp_id": result["dp_id"], "local_file": rel,
                        "inspection_error": repr(exc),
                    })

    # Kurucz et al. (2005) telluric-corrected solar flux atlas used in the
    # published asteroid/solar comparison. Keep the original bytes and record
    # parse diagnostics; no LSF fit is performed in this probe.
    solar_dir = OUT / "solar_reference"
    solar_dir.mkdir(exist_ok=True)
    solar_url = (
        "https://www.astro.physik.uni-goettingen.de/research/flux_atlas/"
        "solar_atlas_V1_405-1065"
    )
    solar_path = solar_dir / "iag_solar_flux_atlas_405-1065.txt"
    solar_meta = {
        "status": "not_attempted",
        "source": "IAG Solar Flux Atlas",
        "reference": "Reiners et al. (2016), A&A",
        "url": solar_url,
        "readme_url": "https://www.astro.physik.uni-goettingen.de/research/flux_atlas/ReadMe",
        "column_definition": [
            "wavenumber_cm-1", "normalized_flux", "measured_flux"
        ],
    }
    try:
        request = urllib.request.Request(
            solar_url, headers={"User-Agent": "UVES-asteroid-LSF-validation/1.0"}
        )
        with urllib.request.urlopen(request, timeout=240) as response:
            payload = response.read()
            solar_path.write_bytes(payload)
            solar_meta.update({
                "status": "downloaded",
                "http_status": response.status,
                "final_url": response.geturl(),
                "content_type": response.headers.get("Content-Type"),
                "size_bytes": len(payload),
                "sha256": hashlib.sha256(payload).hexdigest(),
            })
        atlas = np.loadtxt(solar_path, comments=("#", "!", ";"), ndmin=2)
        if atlas.shape[1] < 3:
            raise RuntimeError(f"Expected 3 solar atlas columns, got {atlas.shape}")
        wn = atlas[:, 0]
        valid = np.isfinite(wn) & (wn > 0) & np.isfinite(atlas[:, 1])
        wavelength = 1.0e8 / wn[valid]
        order = np.argsort(wavelength)
        wavelength = wavelength[order]
        normalized_flux = atlas[valid, 1][order]
        solar_meta["numeric_parse"] = {
            "status": "success",
            "shape": list(atlas.shape),
            "wavelength_min_A": float(wavelength.min()),
            "wavelength_max_A": float(wavelength.max()),
            "median_wavelength_step_A": float(np.median(np.diff(wavelength))),
            "normalized_flux_min": float(np.nanmin(normalized_flux)),
            "normalized_flux_max": float(np.nanmax(normalized_flux)),
            "first_rows": atlas[:3].tolist(),
            "last_rows": atlas[-3:].tolist(),
        }
    except Exception as exc:
        solar_meta.update({"status": "download_or_parse_error", "error": repr(exc)})

    # Download the telluric-corrected IAG atlas for the red arm. Its FITS
    # flags identify less reliable regions and will be used to mask them.
    telfree_meta = {
        "source": "Baker et al. 2020, telluric-corrected IAG Solar Flux Atlas",
        "doi": "10.5281/zenodo.3598136",
        "status": "not_attempted",
    }
    try:
        zenodo_url = "https://zenodo.org/api/records/3598136"
        with urllib.request.urlopen(
            urllib.request.Request(zenodo_url, headers={"User-Agent": "UVES-asteroid-LSF-validation/1.0"}),
            timeout=180
        ) as response:
            record = json.loads(response.read().decode("utf-8"))
        file_info = next(
            x for x in record.get("files", [])
            if x.get("key") == "iag_telfree_solaratlas.fits"
        )
        download_url = file_info.get("links", {}).get("self")
        if not download_url:
            download_url = "https://zenodo.org/records/3598136/files/iag_telfree_solaratlas.fits?download=1"
        telfree_path = solar_dir / "iag_telfree_solaratlas.fits"
        with urllib.request.urlopen(
            urllib.request.Request(download_url, headers={"User-Agent": "UVES-asteroid-LSF-validation/1.0"}),
            timeout=240
        ) as response:
            telfree_bytes = response.read()
            telfree_path.write_bytes(telfree_bytes)
        telfree_meta.update({
            "status": "downloaded",
            "filename": file_info.get("key"),
            "size_bytes": len(telfree_bytes),
            "md5_expected": file_info.get("checksum"),
            "download_url": download_url,
        })
        with fits.open(telfree_path, memmap=False) as hdul:
            hdu_info = []
            for hdu in hdul:
                data = hdu.data
                names = list(getattr(data, "names", []) or [])
                hdu_info.append({
                    "extname": str(hdu.header.get("EXTNAME", hdu.name)),
                    "shape": list(data.shape) if getattr(data, "shape", None) else None,
                    "columns": names,
                })
                if names:
                    upper = {name.upper(): name for name in names}
                    if {"V", "S", "ERR", "FLAGS"}.issubset(upper):
                        v = np.asarray(data[upper["V"]][0], dtype=float).ravel()
                        s = np.asarray(data[upper["S"]][0], dtype=float).ravel()
                        flags = np.asarray(data[upper["FLAGS"]][0]).ravel()
                        telfree_meta["array_summary"] = {
                            "points": int(v.size),
                            "wavelength_min_A": float(np.min(1.0e8 / v)),
                            "wavelength_max_A": float(np.max(1.0e8 / v)),
                            "flag_values": {
                                str(k): int(n) for k, n in zip(*np.unique(flags, return_counts=True))
                            },
                            "flux_min": float(np.nanmin(s)),
                            "flux_max": float(np.nanmax(s)),
                        }
            telfree_meta["hdus"] = hdu_info
    except Exception as exc:
        telfree_meta.update({"status": "download_or_inspection_error", "error": repr(exc)})

    summary = {
        "status": "download_and_fits_inspection_complete" if inspected else "download_attempt_complete_no_inspectable_files",
        "selection": {
            "obs_ids": sorted(SELECTED_OBS_IDS),
            "min_obscore_snr": MIN_SNR,
            "phase3_products_selected": len(selected),
            "selection_rule": "Published-log-matched raw OB IDs; exclude 2011 multi-night Ceres OB and 2006 IRIS slit mismatch; keep products with SNR >= 30.",
        },
        "download_summary": {
            "requested": len(selected),
            "downloaded_with_local_file": sum(x["status"] == "downloaded" for x in download_results),
            "failed_or_missing": sum(x["status"] != "downloaded" for x in download_results),
        },
        "downloads": download_results,
        "inspected_files": inspected,
        "solar_reference": solar_meta,
        "telluric_corrected_solar_reference": telfree_meta,
        "scientific_limits": [
            "Phase-3 spectra are pipeline products, not the original unmerged per-exposure orders used in the paper.",
            "A Phase-3 obs_id to raw ob_id match establishes observation-block provenance; it does not guarantee a one-to-one raw exposure mapping if an OB contains multiple frames.",
            "The first clean subset omits the 2011 Ceres multi-night OB and the 2006 IRIS slit-metadata discrepancy.",
            "The spectrum inspection stage does not yet estimate an LSF; solar-reference matching and telluric/asteroid velocity treatment remain required.",
        ],
    }
    (OUT / "asteroid_phase3_download_summary.json").write_text(
        json.dumps(summary, indent=2, default=str), encoding="utf-8"
    )
    with (OUT / "asteroid_phase3_downloads.csv").open("w", newline="", encoding="utf-8") as stream:
        fields = ["dp_id", "obs_id", "status", "paths", "error"]
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        for row in download_results:
            writer.writerow({k: ";".join(row.get(k, [])) if k == "paths" else row.get(k, "") for k in fields})
    print(json.dumps({
        "status": summary["status"],
        "selected_products": len(selected),
        "downloaded": summary["download_summary"]["downloaded_with_local_file"],
        "inspected_files": len(inspected),
        "spectrum_arrays": sum(len(x.get("spectrum_arrays", [])) for x in inspected),
    }, indent=2))


if __name__ == "__main__":
    main()
