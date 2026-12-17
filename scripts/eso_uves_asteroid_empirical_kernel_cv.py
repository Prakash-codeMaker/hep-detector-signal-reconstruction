#!/usr/bin/env python3
"""Run strongly regularized held-out non-parametric science-LSF versus Gaussian validation.

A shared non-negative kernel is inferred from one wavelength-stratified subset
of solar lines and evaluated on disjoint held-out lines. This tests kernel shape
without reusing test-line pixels to estimate the empirical kernel.
"""
from __future__ import annotations

import csv
import json
import math
from pathlib import Path

import numpy as np
from astropy.io import fits
from scipy.optimize import least_squares, lsq_linear

ROOT = Path.cwd()
PROBE = ROOT / "asteroid_spectra_probe"
SPECTRA = PROBE / "phase3_spectra"
SOLAR = PROBE / "solar_reference" / "iag_solar_flux_atlas_405-1065.txt"
DOWNLOAD_SUMMARY = PROBE / "asteroid_phase3_download_summary.json"
PRODUCT_SUMMARY = ROOT / "asteroid_solar_lsf_fit" / "asteroid_solar_lsf_by_product.csv"
LINE_FITS = ROOT / "asteroid_solar_lsf_fit" / "asteroid_solar_line_fits.csv"
OUT = ROOT / "asteroid_solar_empirical_kernel_cv"
C_KMS = 299792.458
KERNEL_DV = 0.5
KERNEL_V = np.arange(-15.0, 15.0 + KERNEL_DV, KERNEL_DV)
SMOOTH_WEIGHT = 100.0
N_ALTERNATIONS = 7


def load_solar():
    arr = np.loadtxt(SOLAR, comments=("#", "!", ";"), ndmin=2)
    wn = arr[:, 0]
    good = np.isfinite(wn) & (wn > 0) & np.isfinite(arr[:, 1])
    wave = 1.0e8 / wn[good]
    flux = arr[good, 1]
    order = np.argsort(wave)
    return wave[order], flux[order]


def read_spectrum(path):
    with fits.open(path, memmap=False) as hdul:
        tab = hdul["SPECTRUM"].data
        wave = np.asarray(tab["WAVE"][0], dtype=float)
        flux = np.asarray(tab["FLUX"][0], dtype=float)
        err = np.asarray(tab["ERR"][0], dtype=float)
    good = np.isfinite(wave) & np.isfinite(flux) & np.isfinite(err) & (err > 0) & (flux > 0)
    return wave[good], flux[good], err[good]


def make_line_design(center, residual_shift, global_shift, wave, flux, err, solar_wave, solar_flux):
    expected_center = center * math.exp(global_shift / C_KMS)
    obs_v = C_KMS * np.log(wave / expected_center) - residual_shift
    mask = np.abs(obs_v) <= 22.0
    if np.count_nonzero(mask) < 12:
        return None
    v = obs_v[mask]
    f = flux[mask]
    e = err[mask]
    continuum = float(np.nanpercentile(f, 90))
    if not np.isfinite(continuum) or continuum <= 0:
        return None
    y = f / continuum
    e = e / continuum
    floor = max(float(np.nanmedian(e[e > 0])) * 0.15 if np.any(e > 0) else 1e-4, 1e-4)
    e = np.maximum(np.where(np.isfinite(e) & (e > 0), e, floor), floor)
    solar_mask = np.abs(C_KMS * np.log(solar_wave / center)) <= 60.0
    if np.count_nonzero(solar_mask) < 100:
        return None
    solar_v = C_KMS * np.log(solar_wave[solar_mask] / center)
    solar_f = solar_flux[solar_mask]
    design = np.empty((v.size, KERNEL_V.size), dtype=float)
    for j, shift in enumerate(KERNEL_V):
        design[:, j] = np.interp(v - shift, solar_v, solar_f, left=1.0, right=1.0)
    return {
        "center": center, "v": v, "x": v / 22.0, "y": y, "err": e,
        "design": design,
    }


def fit_line_nuisance(design, kernel, x, y, err):
    convolved = design @ kernel
    matrix = np.column_stack([np.ones_like(x), x, convolved])
    weight = 1.0 / err
    weight = np.minimum(weight, np.nanpercentile(weight, 90))
    coeff, *_ = np.linalg.lstsq(matrix * weight[:, None], y * weight, rcond=None)
    model = matrix @ coeff
    chi2 = float(np.sum(((y - model) / err) ** 2))
    return coeff, model, chi2


def second_difference_matrix(n):
    d = np.zeros((n - 2, n), dtype=float)
    for i in range(n - 2):
        d[i, i] = 1.0
        d[i, i + 1] = -2.0
        d[i, i + 2] = 1.0
    return d


def gaussian_kernel(fwhm):
    sigma = max(float(fwhm) / 2.354820045, 0.2)
    kernel = np.exp(-0.5 * (KERNEL_V / sigma) ** 2)
    return kernel / np.sum(kernel)


def recenter_kernel(kernel):
    k = np.maximum(np.asarray(kernel, dtype=float), 0.0)
    k /= np.sum(k)
    centroid = float(np.sum(KERNEL_V * k))
    centered = np.interp(KERNEL_V + centroid, KERNEL_V, k, left=0.0, right=0.0)
    total = float(np.sum(centered))
    return centered / total if total > 0 else k


def kernel_metrics(kernel):
    k = np.maximum(np.asarray(kernel, dtype=float), 0.0)
    k /= np.sum(k)
    centroid = float(np.sum(KERNEL_V * k))
    peak = int(np.argmax(k))
    half = 0.5 * k[peak]
    left = None
    right = None
    for i in range(peak, 0, -1):
        if k[i - 1] <= half <= k[i]:
            left = KERNEL_V[i - 1] + (half - k[i - 1]) * (KERNEL_V[i] - KERNEL_V[i - 1]) / (k[i] - k[i - 1])
            break
    for i in range(peak, len(k) - 1):
        if k[i] >= half >= k[i + 1]:
            right = KERNEL_V[i] + (k[i] - half) * (KERNEL_V[i + 1] - KERNEL_V[i]) / (k[i] - k[i + 1])
            break
    if left is None or right is None:
        return {"fwhm_km_s": None, "centroid_km_s": centroid}
    fwhm = float(right - left)
    gaussian = gaussian_kernel(fwhm)
    tv_distance = float(0.5 * np.sum(np.abs(k - gaussian)))
    wing_area = float(np.sum(k[np.abs(KERNEL_V - centroid) > fwhm]))
    second_moment = float(math.sqrt(np.sum((KERNEL_V - centroid) ** 2 * k)))
    return {
        "fwhm_km_s": fwhm,
        "centroid_km_s": centroid,
        "sigma_moment_km_s": second_moment,
        "wing_area_outside_plusminus_fwhm": wing_area,
        "total_variation_from_same_fwhm_gaussian": tv_distance,
    }


def fit_empirical_kernel(train_lines, initial_fwhm):
    kernel = gaussian_kernel(initial_fwhm)
    smooth = second_difference_matrix(KERNEL_V.size)
    for _ in range(N_ALTERNATIONS):
        blocks, targets = [], []
        for line in train_lines:
            coeff, _, _ = fit_line_nuisance(
                line["design"], kernel, line["x"], line["y"], line["err"]
            )
            b0, b1, amp = coeff
            if not np.isfinite(amp) or amp <= 0:
                continue
            weight = 1.0 / line["err"]
            weight = np.minimum(weight, np.nanpercentile(weight, 90))
            blocks.append((amp * line["design"]) * weight[:, None])
            targets.append((line["y"] - b0 - b1 * line["x"]) * weight)
        if not blocks:
            raise RuntimeError("No valid training line blocks")
        a = np.vstack(blocks)
        b = np.concatenate(targets)
        # Smoothness and unit-area constraints regularize the non-parametric kernel.
        a = np.vstack([a, SMOOTH_WEIGHT * smooth, 100.0 * np.ones((1, KERNEL_V.size))])
        b = np.concatenate([b, np.zeros(smooth.shape[0]), np.array([100.0])])
        result = lsq_linear(
            a, b, bounds=(0.0, np.inf), method="trf",
            tol=1e-7, lsmr_tol="auto", max_iter=300
        )
        kernel = np.maximum(result.x, 0.0)
        total = float(np.sum(kernel))
        if total <= 0:
            raise RuntimeError("Non-parametric kernel collapsed to zero area")
        kernel /= total
    return kernel


def evaluate_kernel(lines, kernel):
    total_chi2 = 0.0
    total_pixels = 0
    line_results = []
    for line in lines:
        _, _, chi2 = fit_line_nuisance(
            line["design"], kernel, line["x"], line["y"], line["err"]
        )
        total_chi2 += chi2
        total_pixels += line["y"].size
        line_results.append({"center": line["center"], "chi2": chi2, "pixels": line["y"].size})
    return total_chi2, total_pixels, line_results


def main():
    OUT.mkdir(exist_ok=True)
    solar_wave, solar_flux = load_solar()
    downloads = json.loads(DOWNLOAD_SUMMARY.read_text(encoding="utf-8"))
    path_by_dp = {
        str(x["dp_id"]): ROOT / x["local_file"]
        for x in downloads.get("inspected_files", [])
        if x.get("dp_id") and x.get("local_file")
    }
    product_rows = {}
    with PRODUCT_SUMMARY.open(newline="", encoding="utf-8") as stream:
        for row in csv.DictReader(stream):
            if row.get("status") == "fit_complete":
                product_rows[str(row["dp_id"])] = row
    line_groups = {}
    with LINE_FITS.open(newline="", encoding="utf-8") as stream:
        for row in csv.DictReader(stream):
            if row.get("quality_flag") != "pass":
                continue
            line_groups.setdefault(str(row["dp_id"]), []).append(row)

    product_results, kernel_rows, heldout_rows = [], [], []
    for dp_id, product in sorted(product_rows.items()):
        if dp_id not in path_by_dp or dp_id not in line_groups:
            continue
        wave, flux, err = read_spectrum(path_by_dp[dp_id])
        global_shift = float(product["global_solar_velocity_shift_km_s"])
        lines = []
        for row in line_groups[dp_id]:
            center = float(row["solar_line_center_A"])
            residual_shift = float(row["velocity_shift_km_s"])
            line = make_line_design(
                center, residual_shift, global_shift,
                wave, flux, err, solar_wave, solar_flux
            )
            if line is not None:
                lines.append(line)
        lines.sort(key=lambda x: x["center"])
        if len(lines) < 10:
            product_results.append({
                "dp_id": dp_id, "status": "insufficient_line_windows",
                "n_line_windows": len(lines),
            })
            continue

        fold_results = []
        for fold in (0, 1):
            train = [x for i, x in enumerate(lines) if i % 2 == fold]
            test = [x for i, x in enumerate(lines) if i % 2 != fold]
            try:
                kernel = fit_empirical_kernel(train, float(product["median_fwhm_km_s"]))
                kernel = recenter_kernel(kernel)
                metrics = kernel_metrics(kernel)
                if metrics.get("fwhm_km_s") is None:
                    raise RuntimeError("Could not measure empirical kernel FWHM")
                gaussian = gaussian_kernel(metrics["fwhm_km_s"])
                emp_chi2, emp_n, emp_lines = evaluate_kernel(test, kernel)
                gauss_chi2, gauss_n, gauss_lines = evaluate_kernel(test, gaussian)
                delta = emp_chi2 - gauss_chi2
                fold_results.append({
                    "fold": fold, "train_lines": len(train), "test_lines": len(test),
                    "heldout_pixels": emp_n, "empirical_chi2": emp_chi2,
                    "same_fwhm_gaussian_chi2": gauss_chi2,
                    "delta_chi2_empirical_minus_gaussian": delta,
                    "delta_chi2_per_pixel": delta / max(emp_n, 1),
                    **metrics,
                })
                for v, value in zip(KERNEL_V, kernel):
                    kernel_rows.append({
                        "dp_id": dp_id, "fold": fold,
                        "velocity_km_s": float(v), "kernel_density": float(value),
                    })
                for er, gr in zip(emp_lines, gauss_lines):
                    heldout_rows.append({
                        "dp_id": dp_id, "fold": fold,
                        "solar_line_center_A": er["center"],
                        "heldout_pixels": er["pixels"],
                        "empirical_chi2": er["chi2"],
                        "same_fwhm_gaussian_chi2": gr["chi2"],
                        "delta_chi2_empirical_minus_gaussian": er["chi2"] - gr["chi2"],
                    })
            except Exception as exc:
                fold_results.append({"fold": fold, "status": "fit_error", "error": repr(exc)})

        valid_folds = [x for x in fold_results if "delta_chi2_empirical_minus_gaussian" in x]
        if valid_folds:
            product_results.append({
                "dp_id": dp_id,
                "obs_id": product.get("obs_id"),
                "object": product.get("object"),
                "date_obs": product.get("date_obs"),
                "status": "complete",
                "n_line_windows": len(lines),
                "valid_folds": len(valid_folds),
                "median_empirical_kernel_fwhm_km_s": float(np.median([x["fwhm_km_s"] for x in valid_folds])),
                "median_wing_area_outside_plusminus_fwhm": float(np.median([x["wing_area_outside_plusminus_fwhm"] for x in valid_folds])),
                "median_total_variation_from_gaussian": float(np.median([x["total_variation_from_same_fwhm_gaussian"] for x in valid_folds])),
                "heldout_delta_chi2_empirical_minus_gaussian": float(sum(x["delta_chi2_empirical_minus_gaussian"] for x in valid_folds)),
                "heldout_delta_chi2_per_pixel": float(
                    sum(x["delta_chi2_empirical_minus_gaussian"] for x in valid_folds)
                    / max(sum(x["heldout_pixels"] for x in valid_folds), 1)
                ),
                "folds": fold_results,
            })
        else:
            product_results.append({
                "dp_id": dp_id, "status": "no_valid_kernel_folds",
                "n_line_windows": len(lines), "folds": fold_results,
            })

    def write_csv(name, rows):
        if not rows:
            return
        fields = list(dict.fromkeys(k for row in rows for k in row))
        with (OUT / name).open("w", newline="", encoding="utf-8") as stream:
            writer = csv.DictWriter(stream, fieldnames=fields)
            writer.writeheader()
            writer.writerows(rows)

    write_csv("asteroid_empirical_kernel_profiles.csv", kernel_rows)
    write_csv("asteroid_empirical_kernel_heldout_line_scores.csv", heldout_rows)
    write_csv("asteroid_empirical_kernel_cv_by_product.csv", product_results)

    complete = [x for x in product_results if x.get("status") == "complete"]
    delta_values = [x["heldout_delta_chi2_empirical_minus_gaussian"] for x in complete]
    summary = {
        "status": "complete" if complete else "no_valid_kernel_cv",
        "n_products_attempted": len(product_rows),
        "n_products_with_two_fold_cv": len(complete),
        "n_heldout_line_scores": len(heldout_rows),
        "median_empirical_kernel_fwhm_km_s": float(np.median([
            x["median_empirical_kernel_fwhm_km_s"] for x in complete
        ])) if complete else None,
        "median_wing_area_outside_plusminus_fwhm": float(np.median([
            x["median_wing_area_outside_plusminus_fwhm"] for x in complete
        ])) if complete else None,
        "median_total_variation_from_gaussian": float(np.median([
            x["median_total_variation_from_gaussian"] for x in complete
        ])) if complete else None,
        "products_where_empirical_improves_heldout_chi2": sum(x < 0 for x in delta_values),
        "products_where_gaussian_improves_heldout_chi2": sum(x > 0 for x in delta_values),
        "median_heldout_delta_chi2_empirical_minus_gaussian": float(np.median(delta_values)) if delta_values else None,
        "total_heldout_delta_chi2_empirical_minus_gaussian": float(sum(delta_values)) if delta_values else None,
        "interpretation": (
            "Negative held-out delta chi-square favors the empirical kernel; positive favors the same-FWHM Gaussian. "
            "Kernel profiles are trained on one wavelength-stratified half of the accepted solar lines and scored "
            "on the disjoint other half, with the split reversed for the second fold."
        ),
        "limitations": [
            "The empirical kernel is inferred from Phase-3 resampled spectra and is not a raw detector-pixel LSF.",
            "Only line windows accepted by the preceding Gaussian fit are used; this conservative selection can reduce sensitivity to unusual line shapes.",
            "Each product uses a shared kernel across its selected wavelength range; wavelength-dependent kernel variation is not yet modelled.",
            "Per-line velocity offsets are fixed to the preceding Gaussian-fit values for both test models.",
            "This is a science-object kernel-shape test; it does not establish that the asteroid LSF is transferable to every quasar exposure.",
        ],
        "product_results": product_results,
    }
    (OUT / "asteroid_empirical_kernel_cv_summary.json").write_text(
        json.dumps(summary, indent=2, allow_nan=False), encoding="utf-8"
    )
    print(json.dumps({
        "status": summary["status"],
        "products_with_two_fold_cv": summary["n_products_with_two_fold_cv"],
        "heldout_line_scores": summary["n_heldout_line_scores"],
        "median_kernel_fwhm_km_s": summary["median_empirical_kernel_fwhm_km_s"],
        "median_wing_area": summary["median_wing_area_outside_plusminus_fwhm"],
        "median_total_variation": summary["median_total_variation_from_gaussian"],
        "products_empirical_better": summary["products_where_empirical_improves_heldout_chi2"],
        "products_gaussian_better": summary["products_where_gaussian_improves_heldout_chi2"],
        "median_delta_chi2": summary["median_heldout_delta_chi2_empirical_minus_gaussian"],
        "total_delta_chi2": summary["total_heldout_delta_chi2_empirical_minus_gaussian"],
    }, indent=2))


if __name__ == "__main__":
    main()
