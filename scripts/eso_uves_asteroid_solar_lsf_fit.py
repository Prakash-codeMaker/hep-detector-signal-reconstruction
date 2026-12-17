#!/usr/bin/env python3
"""Fit asteroid reflected-solar spectra with the high-resolution IAG solar template.

The fitted width is a first-pass science-spectrum effective Gaussian LSF. It is
not the definitive non-Gaussian LSF and must be interpreted with the stated
Phase-3 resampling, telluric, and slit-illumination limitations.
"""
from __future__ import annotations

import csv
import json
import math
from pathlib import Path

import numpy as np
from astropy.io import fits
from scipy.ndimage import gaussian_filter1d, percentile_filter
from scipy.optimize import least_squares
from scipy.signal import find_peaks

ROOT = Path.cwd()
PROBE = ROOT / "asteroid_spectra_probe"
SPECTRA = PROBE / "phase3_spectra"
SOLAR = PROBE / "solar_reference" / "iag_solar_flux_atlas_405-1065.txt"
DOWNLOAD_SUMMARY = PROBE / "asteroid_phase3_download_summary.json"
INVENTORY = ROOT / "asteroid_lsf_results" / "eso_uves_asteroid_archive_inventory.json"
OUT = ROOT / "asteroid_solar_lsf_fit"
C_KMS = 299792.458
FTS_RESOLVING_POWER = 1.0e6
FTS_FWHM_KMS = C_KMS / FTS_RESOLVING_POWER
FTS_SIGMA_KMS = FTS_FWHM_KMS / 2.354820045
DV_GRID = 0.10
MAX_LINES_PER_SPECTRUM = 35
TELLURIC_MASKS = [
    (6270.0, 6335.0),  # O2/H2O complex
    (6860.0, 6950.0),  # O2 B band (mostly outside these spectra)
    (5885.0, 5900.0),  # Na D core region excluded conservatively
    (6550.0, 6575.0),  # broad H-alpha region
]


def load_solar():
    if not SOLAR.exists():
        raise FileNotFoundError(f"Solar reference missing: {SOLAR}")
    arr = np.loadtxt(SOLAR, comments=("#", "!", ";"), ndmin=2)
    if arr.shape[1] < 2:
        raise RuntimeError(f"Unexpected solar atlas shape: {arr.shape}")
    wn = arr[:, 0]
    good = np.isfinite(wn) & (wn > 0) & np.isfinite(arr[:, 1])
    wave = 1.0e8 / wn[good]
    flux = arr[good, 1]
    order = np.argsort(wave)
    return wave[order], flux[order]


def masked_telluric(wave):
    return any(lo <= wave <= hi for lo, hi in TELLURIC_MASKS)


def choose_lines(solar_wave, solar_flux, wave_min, wave_max):
    use = (solar_wave >= max(wave_min + 0.5, 4050.0)) & (solar_wave <= wave_max - 0.5)
    idx = np.flatnonzero(use)
    if idx.size < 100:
        return []
    local_flux = solar_flux[idx]
    peaks, props = find_peaks(
        -local_flux, prominence=0.055, distance=180
    )
    candidates = []
    for j, peak in enumerate(peaks):
        center = float(solar_wave[idx[peak]])
        depth = float(local_flux[peak])
        prominence = float(props["prominences"][j])
        if depth < 0.25 or depth > 0.92:
            continue
        if masked_telluric(center):
            continue
        if center < 4055 or center > 6800:
            continue
        candidates.append((center, prominence, depth))
    # Keep strong, isolated features distributed over the wavelength range.
    candidates.sort(key=lambda x: x[1], reverse=True)
    selected = []
    for center, prominence, depth in candidates:
        if all(abs(center - old[0]) >= 0.75 for old in selected):
            selected.append((center, prominence, depth))
        if len(selected) >= MAX_LINES_PER_SPECTRUM:
            break
    return sorted(selected, key=lambda x: x[0])


def fit_one_line(center, global_shift, obs_wave, obs_flux, obs_err, solar_wave, solar_flux):
    c = C_KMS
    expected_center = center * math.exp(global_shift / c)
    obs_v = c * np.log(obs_wave / expected_center)
    keep = np.abs(obs_v) <= 24.0
    if np.count_nonzero(keep) < 10:
        return None
    v_obs = obs_v[keep]
    flux = obs_flux[keep]
    err = obs_err[keep]

    # Local continuum normalization; the linear nuisance term absorbs residual slope.
    continuum = float(np.nanpercentile(flux, 90))
    if not np.isfinite(continuum) or continuum <= 0:
        return None
    y = flux / continuum
    e = err / continuum
    e_floor = max(float(np.nanmedian(e[e > 0])) * 0.15 if np.any(e > 0) else 1e-3, 1e-4)
    e = np.where(np.isfinite(e) & (e > 0), e, e_floor)
    e = np.maximum(e, e_floor)

    solar_sel = np.abs(c * np.log(solar_wave / center)) <= 180.0
    if np.count_nonzero(solar_sel) < 100:
        return None
    v_solar = c * np.log(solar_wave[solar_sel] / center)
    f_solar = solar_flux[solar_sel]
    v_grid = np.arange(-180.0, 180.0 + DV_GRID, DV_GRID)
    template = np.interp(v_grid, v_solar, f_solar, left=1.0, right=1.0)
    x = v_obs / 24.0

    def residual(params):
        sigma, shift, cont0, cont1, depth_scale = params
        broadened = gaussian_filter1d(
            template, sigma / DV_GRID, mode="nearest", truncate=5.0
        )
        shifted = np.interp(v_obs - shift, v_grid, broadened, left=1.0, right=1.0)
        model = (cont0 + cont1 * x) * (1.0 - depth_scale * (1.0 - shifted))
        return (model - y) / e

    try:
        result = least_squares(
            residual,
            x0=[2.4, 0.0, 1.0, 0.0, 1.0],
            bounds=(
                [0.4, -8.0, 0.75, -0.20, 0.55],
                [5.5, 8.0, 1.25, 0.20, 1.45],
            ),
            loss="soft_l1",
            f_scale=1.0,
            max_nfev=120,
        )
    except Exception:
        return None
    sigma, shift, cont0, cont1, depth_scale = result.x
    resid = residual(result.x)
    dof = max(resid.size - result.x.size, 1)
    chi2 = float(np.sum(resid ** 2) / dof)
    if not result.success or sigma <= 0.42 or sigma >= 5.45 or chi2 > 30:
        return None

    sigma_err = None
    try:
        jtj = result.jac.T @ result.jac
        cov = np.linalg.inv(jtj) * max(float(np.sum(resid ** 2) / dof), 1e-12)
        sigma_err = float(math.sqrt(max(cov[0, 0], 0.0)))
    except Exception:
        pass

    sigma_corrected = math.sqrt(max(sigma * sigma - FTS_SIGMA_KMS ** 2, 0.0))
    fwhm = 2.354820045 * sigma_corrected
    quality_pass = (
        abs(shift) <= 5.0
        and 0.70 <= depth_scale <= 1.30
        and chi2 <= 12.0
        and (sigma_err is None or sigma_err <= 1.5)
    )
    return {
        "solar_line_center_A": center,
        "sigma_fit_km_s": float(sigma),
        "sigma_error_km_s": sigma_err,
        "fwhm_km_s": float(fwhm),
        "resolving_power": float(C_KMS / fwhm) if fwhm > 0 else None,
        "velocity_shift_km_s": float(shift),
        "depth_scale": float(depth_scale),
        "reduced_chi2": chi2,
        "n_pixels": int(resid.size),
        "quality_flag": "pass" if quality_pass else "review",
    }


def estimate_global_shift(wave, flux, err, solar_wave, solar_flux):
    """Cross-correlate the full extracted spectrum with the solar atlas."""
    continuum = percentile_filter(flux, percentile=90, size=1201, mode="nearest")
    continuum = np.where(np.isfinite(continuum) & (continuum > 0), continuum, np.nanmedian(flux[flux > 0]))
    norm = flux / continuum
    norm_err = err / continuum
    stride = max(1, len(wave) // 12000)
    w = wave[::stride]
    f = norm[::stride]
    e = norm_err[::stride]
    valid = np.isfinite(w) & np.isfinite(f) & np.isfinite(e) & (e > 0) & (f > 0)
    for lo, hi in TELLURIC_MASKS:
        valid &= ~((w >= lo) & (w <= hi))
    w, f, e = w[valid], f[valid], e[valid]
    if w.size < 500:
        raise RuntimeError("Too few valid pixels for global solar-template cross-correlation")
    weight = 1.0 / np.maximum(e, np.nanmedian(e) * 0.2) ** 2
    weight = np.minimum(weight, np.nanpercentile(weight, 90))
    obs_resid = f - 1.0
    shifts = np.arange(-200.0, 200.01, 1.0)
    scores = []
    for shift in shifts:
        ref = np.interp(
            w * math.exp(-shift / C_KMS), solar_wave, solar_flux,
            left=np.nan, right=np.nan
        )
        good = np.isfinite(ref)
        if np.count_nonzero(good) < 300:
            scores.append(-np.inf)
            continue
        a = obs_resid[good]
        b = ref[good] - 1.0
        wt = weight[good]
        numerator = float(np.sum(wt * a * b))
        denominator = math.sqrt(float(np.sum(wt * a * a) * np.sum(wt * b * b)))
        scores.append(numerator / denominator if denominator > 0 else -np.inf)
    scores = np.asarray(scores)
    best = int(np.nanargmax(scores))
    shift = float(shifts[best])
    if 0 < best < len(shifts) - 1:
        y0, y1, y2 = scores[best - 1:best + 2]
        denom = y0 - 2 * y1 + y2
        if np.isfinite(denom) and denom != 0:
            shift += float(0.5 * (y0 - y2) / denom)
    return shift, float(scores[best])


def read_product(path):
    with fits.open(path, memmap=False) as hdul:
        tab = hdul["SPECTRUM"].data
        wave = np.asarray(tab["WAVE"][0], dtype=float)
        flux = np.asarray(tab["FLUX"][0], dtype=float)
        err = np.asarray(tab["ERR"][0], dtype=float)
        header = dict(hdul[0].header)
        object_name = str(hdul[0].header.get("OBJECT", ""))
        date_obs = str(hdul[0].header.get("DATE-OBS", ""))
        exptime = float(hdul[0].header.get("EXPTIME", np.nan))
        setting = {
            "mode": hdul[0].header.get("HIERARCH ESO INS MODE"),
            "blue_central_wavelength_nm": hdul[0].header.get("HIERARCH ESO INS GRAT1 WLEN"),
            "red_central_wavelength_nm": hdul[0].header.get("HIERARCH ESO INS GRAT2 WLEN"),
        }
    valid = np.isfinite(wave) & np.isfinite(flux) & np.isfinite(err) & (err > 0) & (flux > 0)
    return wave[valid], flux[valid], err[valid], object_name, date_obs, exptime, setting


def main():
    OUT.mkdir(exist_ok=True)
    solar_wave, solar_flux = load_solar()
    download_summary = json.loads(DOWNLOAD_SUMMARY.read_text(encoding="utf-8"))
    inventory = json.loads(INVENTORY.read_text(encoding="utf-8"))

    raw_ref_by_ob = {}
    for raw in inventory.get("candidate_rows", []):
        ob_id = str(raw.get("ob_id") or "")
        refs = raw.get("published_log_match_candidates") or []
        if ob_id and refs:
            raw_ref_by_ob.setdefault(ob_id, set()).update(
                (x.get("target"), x.get("date"), x.get("published_R"))
                for x in refs
            )

    metadata_by_filename = {
        Path(str(x.get("local_file", ""))).name: x
        for x in download_summary.get("inspected_files", [])
        if x.get("dp_id") and x.get("local_file")
    }
    line_rows, product_rows = [], []
    files = sorted(SPECTRA.glob("*.fits"))
    if not files:
        raise FileNotFoundError("No downloaded asteroid Phase-3 FITS spectra found")

    for path in files:
        meta = metadata_by_filename.get(path.name, {})
        dp_id = str(meta.get("dp_id") or path.stem)
        obs_id = str(meta.get("obs_id") or "")
        try:
            wave, flux, err, object_name, date_obs, exptime, setting = read_product(path)
        except Exception as exc:
            product_rows.append({
                "dp_id": dp_id, "status": "fits_read_error", "error": repr(exc)
            })
            continue

        low = max(float(np.min(wave)), float(solar_wave[0]))
        high = min(float(np.max(wave)), float(solar_wave[-1]))
        if high <= low:
            product_rows.append({"dp_id": dp_id, "status": "no_solar_template_overlap"})
            continue
        global_shift, xcorr_score = estimate_global_shift(wave, flux, err, solar_wave, solar_flux)
        lines = choose_lines(solar_wave, solar_flux, low, high)
        fitted = []
        for center, prominence, depth in lines:
            expected_center = center * math.exp(global_shift / C_KMS)
            obs_mask = np.abs(C_KMS * np.log(wave / expected_center)) <= 24.0
            if np.count_nonzero(obs_mask) < 10:
                continue
            fit = fit_one_line(
                center, global_shift, wave[obs_mask], flux[obs_mask], err[obs_mask],
                solar_wave, solar_flux
            )
            if fit is not None:
                fit.update({
                    "dp_id": dp_id, "obs_id": obs_id,
                    "object": object_name, "date_obs": date_obs,
                    "solar_line_prominence": prominence,
                    "solar_line_min_flux": depth,
                })
                line_rows.append(fit)
                fitted.append(fit)

        quality_fitted = [x for x in fitted if x.get("quality_flag") == "pass"]
        if len(quality_fitted) >= 5:
            widths = np.asarray([x["fwhm_km_s"] for x in quality_fitted], dtype=float)
            med_fwhm = float(np.median(widths))
            mad_fwhm = float(1.4826 * np.median(np.abs(widths - med_fwhm)))
            pub_refs = sorted(raw_ref_by_ob.get(obs_id, set()))
            pub_r = sorted({float(x[2]) for x in pub_refs if x[2] is not None})
            product_rows.append({
                "dp_id": dp_id, "obs_id": obs_id, "object": object_name,
                "date_obs": date_obs, "exptime_s": exptime,
                "setting": setting, "status": "fit_complete",
                "candidate_lines": len(lines), "all_line_fits": len(fitted), "accepted_line_fits": len(quality_fitted),
                "global_solar_velocity_shift_km_s": global_shift,
                "global_cross_correlation_score": xcorr_score,
                "global_shift_boundary_hit": bool(abs(global_shift) >= 199.0),
                "median_fwhm_km_s": med_fwhm, "robust_scatter_fwhm_km_s": mad_fwhm,
                "median_resolving_power": C_KMS / med_fwhm,
                "published_R_candidates": pub_r,
                "median_published_R": float(np.median(pub_r)) if pub_r else None,
                "median_reduced_chi2": float(np.median([x["reduced_chi2"] for x in quality_fitted])),
                "median_velocity_shift_km_s": float(np.median([x["velocity_shift_km_s"] for x in quality_fitted])),
                "median_sigma_error_km_s": float(np.nanmedian([
                    x["sigma_error_km_s"] for x in quality_fitted if x["sigma_error_km_s"] is not None
                ])) if any(x["sigma_error_km_s"] is not None for x in quality_fitted) else None,
            })
        else:
            product_rows.append({
                "dp_id": dp_id, "obs_id": obs_id, "object": object_name,
                "date_obs": date_obs, "status": "insufficient_quality_line_fits",
                "candidate_lines": len(lines), "all_line_fits": len(fitted), "accepted_line_fits": len(quality_fitted),
                "global_solar_velocity_shift_km_s": global_shift,
                "global_cross_correlation_score": xcorr_score,
                "global_shift_boundary_hit": bool(abs(global_shift) >= 199.0),
            })

    with (OUT / "asteroid_solar_line_fits.csv").open("w", newline="", encoding="utf-8") as stream:
        fields = list(dict.fromkeys(k for row in line_rows for k in row))
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        writer.writerows(line_rows)
    with (OUT / "asteroid_solar_lsf_by_product.csv").open("w", newline="", encoding="utf-8") as stream:
        fields = list(dict.fromkeys(k for row in product_rows for k in row))
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        writer.writerows(product_rows)

    valid_products = [x for x in product_rows if x.get("status") == "fit_complete"]
    summary = {
        "status": "complete" if valid_products else "no_valid_product_fits",
        "solar_reference": {
            "atlas": "IAG solar flux atlas, Reiners et al. 2016",
            "url": "https://www.astro.physik.uni-goettingen.de/research/flux_atlas/solar_atlas_V1_405-1065",
            "resolving_power_assumed": FTS_RESOLVING_POWER,
            "fts_fwhm_km_s": FTS_FWHM_KMS,
            "telluric_masks_A": TELLURIC_MASKS,
        },
        "method": (
            "Cross-correlate each extracted asteroid spectrum against the IAG solar "
            "atlas for a global Doppler shift, then fit local solar-line windows with "
            "a Gaussian-convolved template. Per-line residual shifts are constrained "
            "to +/-8 km/s; only lines passing depth, shift, chi-square, and uncertainty "
            "checks contribute to product-level LSF summaries. The FTS width is removed "
            "in quadrature."
        ),
        "n_phase3_products": len(files),
        "n_products_with_valid_fits": len(valid_products),
        "n_accepted_line_fits": len(line_rows),
        "product_results": product_rows,
        "scientific_limits": [
            "This is a first-pass Gaussian-equivalent effective LSF measured from Phase-3 extracted spectra, not a reconstruction of the non-Gaussian raw-exposure LSF.",
            "The IAG solar atlas is an independent high-resolution solar flux reference (R approximately 1,000,000); its telluric regions are masked conservatively, but residual telluric contamination and atlas-to-observation wavelength-frame differences still require audit.",
            "Phase-3 spectra are already pipeline extracted and resampled; their effective LSF includes those processing steps.",
            "The asteroid exposure OB IDs link to the raw science observations, but some Phase-3 products may aggregate more than one exposure within an OB.",
            "The result must not be generalized to the quasar coadd until instrument setup, slit width, and epoch differences are compared explicitly.",
        ],
    }
    (OUT / "asteroid_solar_lsf_fit_summary.json").write_text(
        json.dumps(summary, indent=2, allow_nan=False), encoding="utf-8"
    )
    print(json.dumps({
        "status": summary["status"],
        "products": len(files),
        "valid_products": len(valid_products),
        "accepted_line_fits": len(line_rows),
        "median_product_fwhm_km_s": float(np.median([
            x["median_fwhm_km_s"] for x in valid_products
        ])) if valid_products else None,
        "median_product_R": float(np.median([
            x["median_resolving_power"] for x in valid_products
        ])) if valid_products else None,
    }, indent=2))


if __name__ == "__main__":
    main()
