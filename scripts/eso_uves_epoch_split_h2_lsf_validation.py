#!/usr/bin/env python3
"""Disjoint-epoch H2/LSF cross-validation from accepted UVES_popler contributors.

The old (2003-2004) and recent (2010-2012) science contributions are rebuilt
separately from the final accepted order-level redispersed fluxes/weights. Each
epoch is tested with the H2 intrinsic-width constraint reported from the other
epoch. Native-pixel LSF kernels are independently reconstructed for each
epoch by filtering the exact UVES_redispers overlap records and empirical
per-input/order ThAr kernels. Empirical-versus-Gaussian shape fits hold the
subset's own forward-propagated LSF scale fixed at 1.0 to avoid the severe
intrinsic-width/instrumental-scale degeneracy found in free-scale fits.

Important limitation: the subset spectra inherit per-order scaling and final
large-error/sigma-clipping decisions from the full 84-input UVES_popler run.
This is a disjoint-exposure cross-validation, not a fully independent rerun of
UVES_popler with epoch-specific continuum scaling and clipping.
"""
from __future__ import annotations

import csv
import json
import math
import re
from collections import defaultdict
from pathlib import Path
from typing import Any

import numpy as np
from astropy.io import fits

import eso_uves_validate_h2_lsf as h2

ROOT = Path.cwd()
FITS_PATH = ROOT / "weighted_coadd_run" / "reproduced.fits"
WEIGHTS_PATH = ROOT / "weighted_coadd_results" / "coadd_order_contribution_weights.csv"
OVERLAP_PATH = ROOT / "weighted_coadd_results" / "native_pixel_redispersion_overlap.csv"
KERNEL_ROOT = ROOT / "empirical-kernels"
OUT = ROOT / "epoch_split_h2_validation"
C_KMS = 299792.458
WAVE_BIN_A = 100.0
MIN_ORDER_KERNELS = 5
MIN_COVERAGE = 0.90

OLD_PROGRAMMES = {"072.A-0442", "073.A-0071", "074.A-0201"}
NEW_PROGRAMME = "185.A-0745"
COHORTS = {
    "archive_2003_2004": {
        "programmes": OLD_PROGRAMMES,
        "cross_epoch_prior_name": "Rahmani et al. (2013), from 2010-2012 exposures",
        "prior_b_km_s": 3.34,
        "prior_error_km_s": 0.14,
    },
    "recent_2010_2012": {
        "programmes": {NEW_PROGRAMME},
        "cross_epoch_prior_name": "Noterdaeme et al. (2007), from 2003-2004/2003 archive exposures",
        "prior_b_km_s": 3.77,
        "prior_error_km_s": 0.07,
    },
}


def decode(value: Any) -> str:
    if isinstance(value, bytes):
        return value.decode("ascii", "replace").strip()
    if hasattr(value, "item"):
        try:
            value = value.item()
        except Exception:
            pass
    if isinstance(value, bytes):
        return value.decode("ascii", "replace").strip()
    return str(value).strip()


def programme_root(value: str) -> str:
    return re.sub(r"\s*\([^)]*\)\s*$", "", value).strip()


def load_flux_programme_map(path: Path) -> tuple[dict[str, dict[str, str]], dict[str, Any]]:
    if not path.exists():
        raise FileNotFoundError(path)
    with fits.open(path, memmap=False) as hdul:
        hdu = next((h for h in hdul if h.name.upper() == "EXPOSUREINFO"), None)
        if hdu is None or hdu.data is None:
            raise RuntimeError("No ExposureInfo table in reproduced FITS")
        lookup = {name.upper(): name for name in (hdu.data.dtype.names or [])}

        def get(row, *names, default=""):
            for name in names:
                actual = lookup.get(name.upper())
                if actual is not None:
                    return row[actual]
            return default

        mapping: dict[str, dict[str, str]] = {}
        raw_rows = 0
        for row in hdu.data:
            raw_rows += 1
            flux = Path(decode(get(row, "FluxFileName", "FluxFilename", "FluxFile"))).name
            if not flux:
                continue
            program = decode(get(row, "ProgramID", "ProgrammeID"))
            archive = Path(decode(get(row, "ArchiveFileName", "ScienceArchiveFileName"))).name
            obid = decode(get(row, "OBID", "OBId"))
            rec = {
                "flux_file": flux,
                "program_id": program,
                "programme_root": programme_root(program),
                "archive_file": archive,
                "obid": obid,
            }
            key = flux.lower()
            if key in mapping and mapping[key]["programme_root"] != rec["programme_root"]:
                raise RuntimeError(f"Flux file has conflicting programme IDs: {flux}")
            mapping[key] = rec

    counts = defaultdict(lambda: {"flux_files": set(), "archive_dps": set(), "obids": set()})
    for rec in mapping.values():
        group = rec["programme_root"]
        counts[group]["flux_files"].add(rec["flux_file"])
        if rec["archive_file"]:
            counts[group]["archive_dps"].add(rec["archive_file"])
        if rec["obid"]:
            counts[group]["obids"].add(rec["obid"])
    meta = {
        "exposure_info_rows": raw_rows,
        "unique_flux_files": len(mapping),
        "programme_counts": {
            name: {
                "flux_files": len(vals["flux_files"]),
                "archive_dps": len(vals["archive_dps"]),
                "obids": len(vals["obids"]),
            }
            for name, vals in sorted(counts.items())
        },
    }
    return mapping, meta


def cohort_for_program(programme: str) -> str | None:
    if programme in OLD_PROGRAMMES:
        return "archive_2003_2004"
    if programme == NEW_PROGRAMME:
        return "recent_2010_2012"
    return None


def load_order_kernels(path: Path) -> dict[tuple[str, str, int, int], dict[str, np.ndarray]]:
    kernels: dict[tuple[str, str, int, int], dict[str, list[float]]] = {}
    if not path.exists():
        raise FileNotFoundError(f"Missing empirical kernels: {path}")
    with path.open(newline="", encoding="utf-8") as stream:
        for row in csv.DictReader(stream):
            if row.get("kernel_type") != "order":
                continue
            filename = Path(row["input_file"]).name.lower()
            chip = row["chip"].upper()
            order = int(row["order_index_zero_based"])
            wbin = int(float(row["wavelength_bin_min_A"]))
            key = (filename, chip, order, wbin)
            obj = kernels.setdefault(key, {"velocity": [], "density": []})
            obj["velocity"].append(float(row["velocity_offset_km_s"]))
            obj["density"].append(float(row["median_kernel_density_per_km_s"]))

    out = {}
    for key, obj in kernels.items():
        velocity = np.asarray(obj["velocity"], dtype=float)
        density = np.asarray(obj["density"], dtype=float)
        if velocity.size < 3 or density.size != velocity.size:
            continue
        order = np.argsort(velocity)
        velocity = velocity[order]
        density = density[order]
        area = float(np.trapz(density, velocity))
        if not math.isfinite(area) or area <= 0:
            continue
        out[key] = {"velocity": velocity, "density": density / area}
    return out


def requested_samples() -> dict[float, list[dict[str, Any]]]:
    result: dict[float, list[dict[str, Any]]] = defaultdict(list)
    for line in h2.H2_LINES:
        center = float(line["rest_A"]) * (1.0 + float(line["z_literature"]))
        sample = math.floor(center / 25.0) * 25.0 + 12.5
        result[sample].append({**line, "center_wave_A": center})
    return dict(result)


def fwhm_from_profile(velocity: np.ndarray, density: np.ndarray) -> float | None:
    """Measure FWHM by linear interpolation on a strictly increasing grid."""
    if velocity.size < 3 or density.size != velocity.size:
        return None
    if not (np.all(np.isfinite(velocity)) and np.all(np.isfinite(density))):
        return None
    if np.any(np.diff(velocity) <= 0):
        return None
    peak_index = int(np.argmax(density))
    peak = float(density[peak_index])
    if peak <= 0:
        return None
    half = peak / 2.0
    left = None
    right = None
    for i in range(peak_index - 1, -1, -1):
        if density[i] < half <= density[i + 1]:
            delta = density[i + 1] - density[i]
            frac = (half - density[i]) / delta if delta else 0.5
            left = float(velocity[i] + frac * (velocity[i + 1] - velocity[i]))
            break
    for i in range(peak_index, density.size - 1):
        if density[i] >= half > density[i + 1]:
            delta = density[i + 1] - density[i]
            frac = (half - density[i]) / delta if delta else 0.5
            right = float(velocity[i] + frac * (velocity[i + 1] - velocity[i]))
            break
    return (right - left) if left is not None and right is not None and right > left else None


def profile_statistics(velocity: np.ndarray, density: np.ndarray) -> dict[str, float | None]:
    if velocity.size < 3 or density.size != velocity.size:
        return {"centroid_km_s": None, "sigma_km_s": None, "fwhm_km_s": None, "wing_fraction": None}
    area = float(np.trapz(density, velocity))
    if not math.isfinite(area) or area <= 0:
        return {"centroid_km_s": None, "sigma_km_s": None, "fwhm_km_s": None, "wing_fraction": None}
    density = density / area
    centroid = float(np.trapz(velocity * density, velocity))
    variance = float(np.trapz(((velocity - centroid) ** 2) * density, velocity))
    sigma = math.sqrt(max(variance, 0.0))
    fwhm = fwhm_from_profile(velocity, density)
    blue = velocity <= centroid - 10.0
    red = velocity >= centroid + 10.0
    wing = 0.0
    if np.count_nonzero(blue) >= 2:
        wing += float(np.trapz(density[blue], velocity[blue]))
    if np.count_nonzero(red) >= 2:
        wing += float(np.trapz(density[red], velocity[red]))
    return {"centroid_km_s": centroid, "sigma_km_s": sigma, "fwhm_km_s": fwhm, "wing_fraction": wing}


def build_epoch_products(
    cohort: str,
    flux_map: dict[str, dict[str, str]],
    kernels: dict[tuple[str, str, int, int], dict[str, np.ndarray]],
    wave: np.ndarray,
    continuum: np.ndarray,
) -> dict[str, Any]:
    sample_lines = requested_samples()
    sample_set = set(sample_lines)
    npix = wave.size
    flux_sum = np.zeros(npix, dtype=np.float64)
    weight_sum = np.zeros(npix, dtype=np.float64)
    pixel_groups: dict[tuple[float, int], list[tuple[str, str, int, float]]] = defaultdict(list)
    pixel_total_weight: dict[tuple[float, int], float] = defaultdict(float)
    pixel_wavelength: dict[tuple[float, int], float] = {}
    weight_rows_seen = 0
    weight_rows_used = 0
    unknown_flux_weights = defaultdict(int)
    group_flux_files = set()

    with WEIGHTS_PATH.open(newline="", encoding="utf-8") as stream:
        for row in csv.DictReader(stream):
            weight_rows_seen += 1
            filename = Path(row["flux_file"]).name
            maprec = flux_map.get(filename.lower())
            if maprec is None:
                unknown_flux_weights[filename] += 1
                continue
            if cohort_for_program(maprec["programme_root"]) != cohort:
                continue
            p = int(row["coadd_pixel_index"])
            if p < 0 or p >= npix:
                continue
            ivar = float(row["inverse_variance_weight"])
            redispersed_flux = float(row["redispersed_flux"])
            if not (math.isfinite(ivar) and ivar > 0 and math.isfinite(redispersed_flux)):
                continue
            weight_rows_used += 1
            weight_sum[p] += ivar
            flux_sum[p] += ivar * redispersed_flux
            group_flux_files.add(filename)

            output_wave = float(row["wavelength_A"])
            if output_wave <= 0:
                continue
            sample_step = 25.0 if 3300.0 <= output_wave < 3800.0 else 100.0
            sample_wave = math.floor(output_wave / sample_step) * sample_step + sample_step / 2.0
            if sample_wave not in sample_set:
                continue
            velocity = C_KMS * math.log(output_wave / sample_wave)
            if abs(velocity) > 50.0:
                continue
            chip = filename.rsplit("_", 1)[-1].split(".", 1)[0].upper()
            order = int(row["order_index_zero_based"])
            key = (sample_wave, p)
            pixel_groups[key].append((filename.lower(), chip, order, ivar))
            pixel_total_weight[key] += ivar
            pixel_wavelength[key] = output_wave

    if unknown_flux_weights:
        # Missing lookups are fatal if the unmapped records are a material
        # fraction of the accepted weights. Report names for quick diagnosis.
        unknown_count = sum(unknown_flux_weights.values())
        if unknown_count > max(100, int(weight_rows_seen * 0.001)):
            names = sorted(unknown_flux_weights.items(), key=lambda x: -x[1])[:20]
            raise RuntimeError(f"{unknown_count} weight rows reference unmapped flux files; examples: {names}")
    if weight_rows_used < 1000 or not group_flux_files:
        raise RuntimeError(f"No usable weights mapped for cohort {cohort}")

    split_flux = np.full(npix, np.nan, dtype=np.float64)
    split_error = np.full(npix, np.nan, dtype=np.float64)
    split_valid = weight_sum > 0
    split_flux[split_valid] = flux_sum[split_valid] / weight_sum[split_valid]
    split_error[split_valid] = np.sqrt(1.0 / weight_sum[split_valid])
    # UVES_popler's FITS primary array stores normalized flux/error, whereas
    # the per-order rdfl/rder exporter records pre-continuum-combination values.
    # Normalize both epoch subsets using the released coadd continuum array
    # (primary-array row 4 / zero-based index 3) before fitting absorption lines.
    continuum = np.asarray(continuum, dtype=float)
    if continuum.shape != split_flux.shape:
        raise RuntimeError("Continuum array shape does not match the coadd pixel grid")
    norm_valid = split_valid & np.isfinite(continuum) & (continuum > 0)
    split_valid &= norm_valid
    split_flux[split_valid] /= continuum[split_valid]
    split_error[split_valid] /= continuum[split_valid]
    split_flux[~split_valid] = np.nan
    split_error[~split_valid] = np.nan

    # Accumulate native-pixel overlap x inverse-variance response per
    # (sample, output pixel, input flux, order) contributor.
    group_num: dict[tuple[float, int, str, int], float] = defaultdict(float)
    group_den: dict[tuple[float, int, str, int], float] = defaultdict(float)
    allowed_groups = set()
    for (sample, pixel), contributors in pixel_groups.items():
        for filename, chip, order, _ in contributors:
            allowed_groups.add((sample, pixel, filename, order))

    overlap_rows_seen = 0
    overlap_rows_used = 0
    with OVERLAP_PATH.open(newline="", encoding="utf-8") as stream:
        for row in csv.DictReader(stream):
            overlap_rows_seen += 1
            sample_wave = float(row["sample_wavelength_A"])
            if sample_wave not in sample_set:
                continue
            p = int(row["coadd_pixel_index"])
            filename = Path(row["flux_file"]).name.lower()
            order = int(row["order_index_zero_based"])
            key = (sample_wave, p, filename, order)
            if key not in allowed_groups:
                continue
            raw_error = float(row["raw_pixel_error"])
            fraction = float(row["overlap_fraction"])
            raw_wave = float(row["raw_pixel_center_wavelength_A"])
            if not (raw_error > 0 and fraction > 0 and raw_wave > 0):
                continue
            chip = filename.rsplit("_", 1)[-1].split(".", 1)[0].upper()
            wbin = int(math.floor(sample_wave / WAVE_BIN_A) * WAVE_BIN_A)
            kernel = kernels.get((filename, chip, order, wbin))
            if kernel is None:
                continue
            raw_velocity = C_KMS * math.log(raw_wave / sample_wave)
            native_density = float(np.interp(
                raw_velocity, kernel["velocity"], kernel["density"], left=0.0, right=0.0
            ))
            alpha = fraction / (raw_error * raw_error)
            if not (math.isfinite(alpha) and alpha > 0 and math.isfinite(native_density)):
                continue
            group_num[key] += alpha * native_density
            group_den[key] += alpha
            overlap_rows_used += 1

    order_response = {
        key: group_num[key] / denom
        for key, denom in group_den.items() if denom > 0
    }

    summary_rows = []
    profile_rows = []
    for sample_wave in sorted(sample_lines):
        entries = []
        coverage_values = []
        represented_orders = set()
        for (swave, p), contributors in pixel_groups.items():
            if swave != sample_wave:
                continue
            total = pixel_total_weight[(swave, p)]
            out_num = 0.0
            represented = 0.0
            for filename, chip, order, ivar in contributors:
                response = order_response.get((swave, p, filename, order))
                if response is None or total <= 0:
                    continue
                frac = ivar / total
                out_num += frac * response
                represented += frac
                represented_orders.add((filename, chip, order))
            coverage_values.append(represented)
            if represented > 0:
                output_wave = pixel_wavelength[(swave, p)]
                velocity = C_KMS * math.log(output_wave / sample_wave)
                entries.append((velocity, out_num / represented, represented))

        entries.sort(key=lambda x: x[0])
        velocities = np.asarray([x[0] for x in entries], dtype=float)
        density = np.asarray([x[1] for x in entries], dtype=float)
        point_coverage = np.asarray([x[2] for x in entries], dtype=float)
        n_pixels = int(velocities.size)
        coverage_mean = float(np.mean(coverage_values)) if coverage_values else 0.0
        coverage_p10 = float(np.percentile(coverage_values, 10)) if coverage_values else 0.0
        coverage_min = float(np.min(coverage_values)) if coverage_values else 0.0
        steps = np.diff(velocities)
        median_step = float(np.median(steps)) if steps.size else None
        gap_ratio = float(np.max(steps) / median_step) if steps.size and median_step and median_step > 0 else None

        stats = profile_statistics(velocities, density)
        status = "insufficient_native_pixel_profile_coverage"
        if (
            n_pixels >= 30 and len(represented_orders) >= MIN_ORDER_KERNELS
            and coverage_mean >= MIN_COVERAGE and coverage_p10 >= MIN_COVERAGE
            and gap_ratio is not None and gap_ratio <= 2.0
            and stats["fwhm_km_s"] is not None
        ):
            status = "forward_modelled_native_pixel_coadd_kernel"
            area = float(np.trapz(density, velocities))
            density = density / area
            for vel, value, coverage in zip(velocities, density, point_coverage):
                profile_rows.append({
                    "sample_wavelength_A": sample_wave,
                    "velocity_offset_km_s": float(vel),
                    "kernel_density_per_km_s": float(value),
                })

        summary_rows.append({
            "sample_wavelength_A": sample_wave,
            "n_output_pixels": n_pixels,
            "n_order_kernel_contributors": len(represented_orders),
            "mean_native_profile_weight_coverage": coverage_mean,
            "p10_output_pixel_weight_coverage": coverage_p10,
            "min_output_pixel_weight_coverage": coverage_min,
            "centroid_km_s": stats["centroid_km_s"] if stats["centroid_km_s"] is not None else "",
            "sigma_km_s": stats["sigma_km_s"] if stats["sigma_km_s"] is not None else "",
            "fwhm_km_s": stats["fwhm_km_s"] if stats["fwhm_km_s"] is not None else "",
            "wing_fraction_abs_v_ge_10_km_s": stats["wing_fraction"] if stats["wing_fraction"] is not None else "",
            "max_output_pixel_gap_over_median_step": gap_ratio if gap_ratio is not None else "",
            "status": status,
        })

    prefix = OUT / cohort
    prefix.mkdir(parents=True, exist_ok=True)
    def write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
        if not rows:
            raise RuntimeError(f"Refusing to write empty table {path}")
        with path.open("w", newline="", encoding="utf-8") as stream:
            writer = csv.DictWriter(stream, fieldnames=list(rows[0].keys()))
            writer.writeheader()
            writer.writerows(rows)
    write_csv(prefix / "native_pixel_lsf_summary.csv", summary_rows)
    if profile_rows:
        write_csv(prefix / "native_pixel_lsf_profiles.csv", profile_rows)
    else:
        (prefix / "native_pixel_lsf_profiles.csv").write_text(
            "sample_wavelength_A,velocity_offset_km_s,kernel_density_per_km_s\\n",
            encoding="utf-8",
        )

    return {
        "cohort": cohort,
        "weight_rows_seen": weight_rows_seen,
        "accepted_weight_rows_used": weight_rows_used,
        "flux_files_used": len(group_flux_files),
        "output_pixels_with_flux": int(np.count_nonzero(split_valid)),
        "output_pixels_with_h2_lsf_samples": len(pixel_groups),
        "native_overlap_rows_seen": overlap_rows_seen,
        "native_overlap_rows_used": overlap_rows_used,
        "valid_lsf_samples": sum(r["status"] == "forward_modelled_native_pixel_coadd_kernel" for r in summary_rows),
        "lsf_summary_path": str((prefix / "native_pixel_lsf_summary.csv").relative_to(ROOT)),
        "lsf_profiles_path": str((prefix / "native_pixel_lsf_profiles.csv").relative_to(ROOT)) if profile_rows else None,
        "split_flux": split_flux,
        "split_error": split_error,
        "split_valid": split_valid,
        "summary_rows": summary_rows,
    }


def normalize_local_continuum(data: dict[str, Any]) -> dict[str, Any]:
    """Normalize one split-epoch absorption window using robust blue/red sidebands.

    The exported order-level redispersed fluxes are pre-continuum-normalization
    and are in counts/flux-density units, unlike the final UVES_popler FITS.
    Estimate a local linear continuum from |v| >= 18 km/s, divide both flux
    and error by it, and retain the fit nuisance continuum close to unity.
    """
    velocity = np.asarray(data["v"], dtype=float)
    flux = np.asarray(data["flux"], dtype=float)
    error = np.asarray(data["error"], dtype=float)
    blue = velocity <= -18.0
    red = velocity >= 18.0
    if np.count_nonzero(blue) < 4 or np.count_nonzero(red) < 4:
        raise RuntimeError("Insufficient blue/red continuum sideband pixels")
    blue_level = float(np.median(flux[blue]))
    red_level = float(np.median(flux[red]))
    blue_v = float(np.median(velocity[blue]))
    red_v = float(np.median(velocity[red]))
    if not (math.isfinite(blue_level) and math.isfinite(red_level)
            and blue_level > 0 and red_level > 0 and red_v > blue_v):
        raise RuntimeError("Invalid local continuum sideband estimate")
    continuum = blue_level + (red_level - blue_level) * (
        (velocity - blue_v) / (red_v - blue_v)
    )
    if not np.all(np.isfinite(continuum)) or np.any(continuum <= 0):
        raise RuntimeError("Local linear continuum is non-positive or non-finite")
    normalized = dict(data)
    normalized["raw_flux"] = flux.tolist()
    normalized["raw_error"] = error.tolist()
    normalized["continuum_blue_sideband"] = blue_level
    normalized["continuum_red_sideband"] = red_level
    normalized["continuum_slope_fraction_across_window"] = (
        (red_level - blue_level) / (0.5 * (red_level + blue_level))
    )
    normalized["flux"] = flux / continuum
    normalized["error"] = error / continuum
    normalized["continuum_normalized"] = True
    return normalized


def fit_cross_epoch_h2(cohort: str, products: dict[str, Any]) -> dict[str, Any]:
    cohort_cfg = COHORTS[cohort]
    summary_path = ROOT / products["lsf_summary_path"]
    profile_path = ROOT / products["lsf_profiles_path"]
    summary, profiles = h2.read_lsf_products(summary_path, profile_path)

    # Relax the minimum order count to five for the smaller historical subset;
    # retain the same >=90% mean and p10 coverage criteria as the main analysis.
    def fine_kernel_epoch(sample, summary_map, profiles_map, model, scale):
        if sample not in profiles_map or sample not in summary_map:
            raise KeyError(f"No split-epoch LSF at {sample} A")
        info = summary_map[sample]
        if info["status"] != "forward_modelled_native_pixel_coadd_kernel":
            raise RuntimeError(f"Split LSF sample invalid at {sample} A")
        if info["n_order_kernel_contributors"] < MIN_ORDER_KERNELS:
            raise RuntimeError(f"Fewer than {MIN_ORDER_KERNELS} order kernels at {sample} A")
        if info["mean_native_profile_weight_coverage"] < MIN_COVERAGE:
            raise RuntimeError(f"Low mean profile coverage at {sample} A")
        if info["p10_output_pixel_weight_coverage"] < MIN_COVERAGE:
            raise RuntimeError(f"Low output-pixel profile coverage at {sample} A")
        if model == "empirical":
            velocity = profiles_map[sample]["v"]
            density = profiles_map[sample]["p"]
            kernel = np.interp(h2.FINE_V / scale, velocity, density, left=0.0, right=0.0) / scale
        elif model == "gaussian":
            fwhm = info["fwhm_km_s"]
            sigma = max(fwhm * scale / 2.354820045, 0.1)
            kernel = np.exp(-0.5 * (h2.FINE_V / sigma) ** 2) / (math.sqrt(2.0 * math.pi) * sigma)
        else:
            raise ValueError(model)
        area = float(np.trapz(kernel, h2.FINE_V))
        if area <= 0 or not math.isfinite(area):
            raise RuntimeError(f"Invalid split kernel at {sample} A")
        return kernel / area

    old_fine_kernel = h2.fine_kernel
    h2.fine_kernel = fine_kernel_epoch
    try:
        lines = []
        rejected = []
        flux_diagnostics = []
        wave = h2_wave
        flux = products["split_flux"]
        error = products["split_error"]
        valid = products["split_valid"]
        for line in h2.H2_LINES:
            try:
                data = h2.make_line_data(wave, flux, error, valid, line)
                # Epoch subset fluxes are still in raw counts; normalize each
                # line locally before comparing with the unit-continuum H2 model.
                data = normalize_local_continuum(data)
                sample = data["sample_wavelength_A"]
                if sample not in summary or summary[sample]["status"] != "forward_modelled_native_pixel_coadd_kernel":
                    raise RuntimeError(f"No valid epoch LSF sample at {sample} A")
                if summary[sample]["n_order_kernel_contributors"] < MIN_ORDER_KERNELS:
                    raise RuntimeError(f"Only {summary[sample]['n_order_kernel_contributors']} order kernels")
                lines.append(data)
                outer = np.abs(data["v"]) >= 18.0
                flux_diagnostics.append({
                    "cohort": cohort,
                    "line_id": line["id"],
                    "n_pixels": int(data["n_pixels"]),
                    "sample_wavelength_A": sample,
                    "flux_min": float(np.min(data["flux"])),
                    "flux_p10": float(np.percentile(data["flux"], 10)),
                    "flux_median": float(np.median(data["flux"])),
                    "flux_p90": float(np.percentile(data["flux"], 90)),
                    "flux_max": float(np.max(data["flux"])),
                    "error_median": float(np.median(data["error"])),
                    "error_p10": float(np.percentile(data["error"], 10)),
                    "error_p90": float(np.percentile(data["error"], 90)),
                    "continuum_blue_sideband": data["continuum_blue_sideband"],
                    "continuum_red_sideband": data["continuum_red_sideband"],
                    "continuum_slope_fraction_across_window": data["continuum_slope_fraction_across_window"],
                    "continuum_normalized": data["continuum_normalized"],
                    "outer_flux_median_abs_v_ge_18": float(np.median(data["flux"][outer])) if np.any(outer) else "",
                    "outer_error_median_abs_v_ge_18": float(np.median(data["error"][outer])) if np.any(outer) else "",
                })
                with (OUT / f"{cohort}_h2_line_pixel_windows.csv").open("a", newline="", encoding="utf-8") as stream:
                    writer = csv.DictWriter(stream, fieldnames=["line_id", "velocity_km_s", "wavelength_A", "flux", "error"])
                    if stream.tell() == 0:
                        writer.writeheader()
                    for vvalue, fvalue, evalue in zip(data["v"], data["flux"], data["error"]):
                        writer.writerow({
                            "line_id": line["id"],
                            "velocity_km_s": float(vvalue),
                            "wavelength_A": float(data["center_wave_A"] * math.exp(vvalue / C_KMS)),
                            "flux": float(fvalue),
                            "error": float(evalue),
                        })
            except Exception as exc:
                rejected.append({"line_id": line["id"], "reason": str(exc)})
        if len(lines) < 3:
            return {
                "status": "insufficient_epoch_h2_coverage",
                "n_valid_h2_lines": len(lines),
                "rejected_lines": rejected,
                "cross_epoch_prior": cohort_cfg["cross_epoch_prior_name"],
            }
        diag_path = OUT / f"{cohort}_h2_flux_diagnostics.json"
        diag_path.write_text(json.dumps(flux_diagnostics, indent=2, allow_nan=False), encoding="utf-8")
        prior_b = cohort_cfg["prior_b_km_s"]
        prior_err = cohort_cfg["prior_error_km_s"]
        # The intrinsic-width prior comes from the opposite, programme-disjoint
        # epoch. Hold the subset's own forward-modelled instrumental scale at
        # 1.0 to compare kernel shape without a free LSF-scale degeneracy.
        empirical = h2.fit_model_fixed_native_scale(
            lines, summary, profiles, "empirical", prior_b, prior_err, use_prior=True
        )
        gaussian = h2.fit_model_fixed_native_scale(
            lines, summary, profiles, "gaussian", prior_b, prior_err, use_prior=True
        )
        loo = []
        for omitted in lines:
            remaining = [line for line in lines if line["id"] != omitted["id"]]
            if len(remaining) < 2:
                continue
            em = h2.fit_model_fixed_native_scale(
                remaining, summary, profiles, "empirical", prior_b, prior_err, use_prior=True
            )
            ga = h2.fit_model_fixed_native_scale(
                remaining, summary, profiles, "gaussian", prior_b, prior_err, use_prior=True
            )
            loo.append({
                "omitted_line": omitted["id"],
                "delta_bic_empirical_minus_gaussian": em["bic"] - ga["bic"],
                "empirical_b_km_s": em["b_km_s"],
                "gaussian_b_km_s": ga["b_km_s"],
            })

        # The literature analysis reports a marginal preference for a
        # two-component H2 velocity structure. Repeat the kernel-shape test
        # with that structure, without an intrinsic-width prior, while
        # retaining the cohort-specific native LSF scale at exactly one.
        empirical_two_component = h2.fit_two_component_native_scale(
            lines, summary, profiles, "empirical"
        )
        gaussian_two_component = h2.fit_two_component_native_scale(
            lines, summary, profiles, "gaussian"
        )
        two_component_loo = []
        for omitted in lines:
            remaining = [line for line in lines if line["id"] != omitted["id"]]
            if len(remaining) < 2:
                continue
            em2 = h2.fit_two_component_native_scale(
                remaining, summary, profiles, "empirical"
            )
            ga2 = h2.fit_two_component_native_scale(
                remaining, summary, profiles, "gaussian"
            )
            two_component_loo.append({
                "omitted_line": omitted["id"],
                "delta_bic_empirical_minus_gaussian": em2["bic"] - ga2["bic"],
                "empirical_b1_km_s": em2["intrinsic_b1_km_s"],
                "empirical_b2_km_s": em2["intrinsic_b2_km_s"],
                "empirical_separation_km_s": em2["component_separation_km_s"],
                "gaussian_b1_km_s": ga2["intrinsic_b1_km_s"],
                "gaussian_b2_km_s": ga2["intrinsic_b2_km_s"],
                "gaussian_separation_km_s": ga2["component_separation_km_s"],
            })
        return {
            "status": "complete",
            "cohort": cohort,
            "cross_epoch_prior": cohort_cfg["cross_epoch_prior_name"],
            "prior_b_km_s": prior_b,
            "prior_error_km_s": prior_err,
            "n_valid_h2_lines": len(lines),
            "rejected_lines": rejected,
            "per_line_pixel_counts": {line["id"]: line["n_pixels"] for line in lines},
            "fit_empirical_lsf": empirical,
            "fit_same_fwhm_gaussian": gaussian,
            "delta_bic_empirical_minus_gaussian": empirical["bic"] - gaussian["bic"],
            "leave_one_line_out": loo,
            "leave_one_line_out_delta_bic_range": [
                min(x["delta_bic_empirical_minus_gaussian"] for x in loo),
                max(x["delta_bic_empirical_minus_gaussian"] for x in loo),
            ] if loo else None,
            "two_component_fit_empirical_lsf": empirical_two_component,
            "two_component_fit_same_fwhm_gaussian": gaussian_two_component,
            "two_component_delta_bic_empirical_minus_gaussian": (
                empirical_two_component["bic"] - gaussian_two_component["bic"]
            ),
            "two_component_leave_one_line_out": two_component_loo,
            "two_component_leave_one_line_out_delta_bic_range": [
                min(x["delta_bic_empirical_minus_gaussian"] for x in two_component_loo),
                max(x["delta_bic_empirical_minus_gaussian"] for x in two_component_loo),
            ] if two_component_loo else None,
            "two_component_model_note": (
                "Two-component Doppler absorption sensitivity fits are unregularized; "
                "spectral BIC uses observed pixels only, and the LSF scale is fixed at 1.0."
            ),
            "instrumental_scale_fixed": 1.0,
            "spectral_bic_excludes_prior_penalty": True,
            "interpretation": "Each epoch subset's raw redispersed flux is locally continuum-normalized from the blue/red sidebands before fitting. The H2 data pixels and literature intrinsic-width prior are from non-overlapping epoch groups. Fits hold the cohort-specific forward-propagated LSF scale at 1.0 and exclude the prior penalty from spectral BIC. Split spectra still inherit order scaling and final clipping from the full coadd; this is disjoint-exposure cross-validation, not a fully independent UVES_popler reduction.",
        }
    finally:
        h2.fine_kernel = old_fine_kernel


def main() -> None:
    global h2_wave
    OUT.mkdir(parents=True, exist_ok=True)
    if not FITS_PATH.exists() or not WEIGHTS_PATH.exists() or not OVERLAP_PATH.exists():
        raise FileNotFoundError("Required forward-model artifact inputs are missing")
    kernel_files = list(KERNEL_ROOT.rglob("empirical_velocity_kernels.csv"))
    if not kernel_files:
        raise FileNotFoundError("Could not find empirical_velocity_kernels.csv in empirical-kernels artifact")
    kernels = load_order_kernels(kernel_files[0])
    if not kernels:
        raise RuntimeError("No order-resolved ThAr kernels loaded")

    flux_map, provenance_meta = load_flux_programme_map(FITS_PATH)
    wave, original_flux, original_error, original_valid, header = h2.read_spectrum(FITS_PATH)
    h2_wave = wave
    del original_flux, original_error, original_valid
    with fits.open(FITS_PATH, memmap=False) as hdul:
        # UVES_wFITSfile writes normalized flux, normalized error, normalized
        # expected fluctuation, continuum, status, ... in rows 1-9.
        continuum = np.asarray(hdul[0].data[3], dtype=float)

    group_products = {}
    fit_results = {}
    for cohort in COHORTS:
        products = build_epoch_products(cohort, flux_map, kernels, wave, continuum)
        fit = fit_cross_epoch_h2(cohort, products)
        # Do not serialize large per-pixel arrays.
        products_serializable = {k: v for k, v in products.items()
                                 if k not in ("split_flux", "split_error", "split_valid", "summary_rows")}
        group_products[cohort] = products_serializable
        fit_results[cohort] = fit

    summary = {
        "status": "complete",
        "target": "HE 0027-1836 / J003023-181956",
        "method": "disjoint-epoch reconstruction from accepted UVES_popler order-level redispersed contributions; fixed-native-scale empirical/Gaussian fits with cross-epoch intrinsic-width priors",
        "epoch_groups": {
            "archive_2003_2004": sorted(OLD_PROGRAMMES),
            "recent_2010_2012": [NEW_PROGRAMME],
        },
        "provenance": provenance_meta,
        "cohorts": group_products,
        "cross_epoch_h2_fits": fit_results,
        "limitations": [
            "The exposure groups and literature priors are non-overlapping by programme/time.",
            "The split spectra are reconstructed from per-order redispersed fluxes and inverse-variance weights accepted in the full 84-input coadd.",
            "Per-order scaling factors and large-error/sigma-clipping decisions are inherited from the full coadd rather than refit independently for each epoch subset.",
            "Both groups use the same UVES instrument and target; slit illumination, setup, seeing and epoch-dependent wavelength shifts can still differ.",
            "The comparison tests empirical ThAr kernels against same-FWHM Gaussian kernels at each cohort's forward-propagated native scale; it does not by itself prove a non-Gaussian science-object LSF advantage.",
        ],
        "interpretation": "This is a stronger disjoint-exposure cross-validation than fitting the full coadd with a literature prior derived from overlapping exposures. It remains conditional on reduction metadata inherited from the full coadd and should not be described as a fully independent reduction.",
    }
    (OUT / "epoch_split_h2_validation_summary.json").write_text(
        json.dumps(summary, indent=2, allow_nan=False), encoding="utf-8"
    )
    per_line_rows = []
    for cohort, fit in fit_results.items():
        for line_id, pixels in fit.get("per_line_pixel_counts", {}).items():
            per_line_rows.append({"cohort": cohort, "line_id": line_id, "spectrum_pixels": pixels})
    if per_line_rows:
        with (OUT / "epoch_split_line_coverage.csv").open("w", newline="", encoding="utf-8") as stream:
            writer = csv.DictWriter(stream, fieldnames=list(per_line_rows[0].keys()))
            writer.writeheader()
            writer.writerows(per_line_rows)

    print(json.dumps({
        "status": summary["status"],
        "provenance": provenance_meta,
        "cohorts": {
            key: {k: v for k, v in val.items() if not k.endswith("_path")}
            for key, val in group_products.items()
        },
        "cross_epoch_fits": {
            key: {
                "status": val.get("status"),
                "prior": val.get("cross_epoch_prior"),
                "n_lines": val.get("n_valid_h2_lines"),
                "delta_bic": val.get("delta_bic_empirical_minus_gaussian"),
                "empirical_b": val.get("fit_empirical_lsf", {}).get("b_km_s"),
                "gaussian_b": val.get("fit_same_fwhm_gaussian", {}).get("b_km_s"),
                "instrumental_scale_empirical": val.get("fit_empirical_lsf", {}).get("instrumental_scale"),
                "instrumental_scale_gaussian": val.get("fit_same_fwhm_gaussian", {}).get("instrumental_scale"),
            } for key, val in fit_results.items()
        },
    }, indent=2), flush=True)


# The wavelength array is loaded once from the original coadd in main().
h2_wave = None


if __name__ == "__main__":
    main()
