#!/usr/bin/env python3
"""[run-uves-h2-lsf-validation] Widen scale range and re-check unregularized H2 LSF fits.

The six J=3 transitions were identified as CLEAN by Rahmani et al. (2013),
MNRAS 435, 861-878, Table B1 and Section 4. Their single-component fit gives
b(J=3)=3.34 +/- 0.14 km/s. This is a literature-informed consistency test,
not a fully independent instrument calibration: the publication used related
UVES observations of the same target and assumed an instrumental resolution.

Inputs are the reproduced UVES_popler FITS spectrum and the native-pixel
forward-propagated empirical LSF products from refined workflow run 33.
The fit compares the 2013 intrinsic-width prior with an alternative 2007
published J=3 width as a sensitivity test; it does not assume the two studies
are independent of the full SQUAD exposure set.
"""
from __future__ import annotations

import csv
import json
import math
import re
from datetime import datetime
from pathlib import Path

import numpy as np
from astropy.io import fits
from scipy.optimize import least_squares

ROOT = Path.cwd()
FITS_PATH = ROOT / "weighted_coadd_run" / "reproduced.fits"
LSF_SUMMARY = ROOT / "weighted_coadd_results" / "native_pixel_forward_coadd_lsf_summary.csv"
LSF_PROFILES = ROOT / "weighted_coadd_results" / "native_pixel_forward_coadd_velocity_kernels.csv"
OUT = ROOT / "h2_lsf_validation"
OUT.mkdir(parents=True, exist_ok=True)

C_KMS = 299792.458
B_J3_KMS = 3.34
B_J3_ERR_KMS = 0.14
# Earlier independent 2004 UVES data analysis (Noterdaeme et al. 2007).
B_J3_2007_KMS = 3.77
B_J3_2007_ERR_KMS = 0.07
FINE_DV = 0.10
FINE_V = np.arange(-70.0, 70.0 + FINE_DV / 2, FINE_DV)

# Six J=3 transitions explicitly classified CLEAN in Rahmani et al. (2013),
# Section 4 and Fig. C1. The redshifts are their Table B1 single-component fits.
H2_LINES = [
    {"id": "L10P3", "rest_A": 987.7688, "z_literature": 2.401852},
    {"id": "W0Q3",  "rest_A": 1012.6796, "z_literature": 2.401850},
    {"id": "L5R3",  "rest_A": 1041.1588, "z_literature": 2.401850},
    {"id": "L4P3",  "rest_A": 1056.4714, "z_literature": 2.401852},
    {"id": "L2P3",  "rest_A": 1084.5603, "z_literature": 2.401857},
    {"id": "L1P3",  "rest_A": 1099.7872, "z_literature": 2.401849},
]


def read_spectrum(path: Path):
    if not path.exists():
        raise FileNotFoundError(f"Missing coadd FITS: {path}")
    with fits.open(path, memmap=False) as hdul:
        data = np.asarray(hdul[0].data, dtype=float)
        hdr = hdul[0].header.copy()
    if data.ndim != 2 or data.shape[0] < 5:
        raise RuntimeError(f"Unexpected UVES_popler primary array shape {data.shape}; expected (9, npix)")
    npix = data.shape[1]
    pixels = np.arange(npix, dtype=float)
    crpix = float(hdr.get("CRPIX1", 1.0))
    crval = float(hdr["CRVAL1"])
    cdelt = float(hdr.get("CD1_1", hdr.get("CDELT1")))
    if str(hdr.get("CTYPE1", "")).upper() == "LOGLIN" or int(hdr.get("DC-FLAG", 0)) == 1:
        wave = 10.0 ** (crval + (pixels + 1.0 - crpix) * cdelt)
    else:
        wave = crval + (pixels + 1.0 - crpix) * cdelt
    flux = data[0]
    error = data[1]
    status = data[4]
    valid = (status == 1) & np.isfinite(flux) & np.isfinite(error) & (error > 0)
    return wave, flux, error, valid, hdr


def optional_float(row, key: str, default: float = 0.0) -> float:
    raw = row.get(key, "")
    if raw is None or str(raw).strip() == "":
        return default
    try:
        value = float(raw)
    except (TypeError, ValueError):
        return default
    return value if math.isfinite(value) else default


def read_lsf_products(summary_path: Path, profiles_path: Path):
    if not summary_path.exists() or not profiles_path.exists():
        raise FileNotFoundError("Native-pixel forward LSF CSV products are missing")
    summary = {}
    with summary_path.open(newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f):
            sample = float(row["sample_wavelength_A"])
            summary[sample] = {
                "n_order_kernel_contributors": optional_float(row, "n_order_kernel_contributors"),
                "mean_native_profile_weight_coverage": optional_float(row, "mean_native_profile_weight_coverage"),
                "p10_output_pixel_weight_coverage": optional_float(row, "p10_output_pixel_weight_coverage"),
                "min_output_pixel_weight_coverage": optional_float(row, "min_output_pixel_weight_coverage"),
                "fwhm_km_s": optional_float(row, "fwhm_km_s"),
                "status": row.get("status", ""),
            }
    profiles = {}
    with profiles_path.open(newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f):
            sample = float(row["sample_wavelength_A"])
            obj = profiles.setdefault(sample, {"v": [], "p": []})
            obj["v"].append(float(row["velocity_offset_km_s"]))
            obj["p"].append(float(row["kernel_density_per_km_s"]))
    for sample, obj in profiles.items():
        v = np.asarray(obj["v"], dtype=float)
        p = np.asarray(obj["p"], dtype=float)
        order = np.argsort(v)
        v, p = v[order], p[order]
        area = float(np.trapz(p, v))
        if area <= 0 or not math.isfinite(area):
            raise RuntimeError(f"Invalid LSF kernel area at {sample} A")
        p = p / area
        centroid = float(np.trapz(v * p, v))
        obj["v"] = v - centroid
        obj["p"] = p
    return summary, profiles


def fine_kernel(sample: int, summary, profiles, model: str, scale: float):
    if sample not in profiles or sample not in summary:
        raise KeyError(f"No LSF kernel at sample {sample} A")
    info = summary[sample]
    if info["status"] != "forward_modelled_native_pixel_coadd_kernel":
        raise RuntimeError(f"LSF sample is not marked as a valid forward kernel at {sample} A")
    if info["n_order_kernel_contributors"] < 10:
        raise RuntimeError(f"Insufficient independent LSF contributors at {sample} A")
    if info["mean_native_profile_weight_coverage"] < 0.90:
        raise RuntimeError(f"Insufficient LSF weight coverage at {sample} A")
    if info["p10_output_pixel_weight_coverage"] < 0.90:
        raise RuntimeError(f"Insufficient pixel-level LSF coverage at {sample} A")

    if model == "empirical":
        v = profiles[sample]["v"]
        p = profiles[sample]["p"]
        kern = np.interp(FINE_V / scale, v, p, left=0.0, right=0.0) / scale
    elif model == "gaussian":
        fwhm = info["fwhm_km_s"]
        sigma = max(fwhm * scale / 2.354820045, 0.1)
        kern = np.exp(-0.5 * (FINE_V / sigma) ** 2) / (math.sqrt(2 * math.pi) * sigma)
    else:
        raise ValueError(model)
    area = float(np.trapz(kern, FINE_V))
    return kern / area


def convolved_absorption(v_data, tau0, vshift, b_kms, kern):
    intrinsic = np.exp(-tau0 * np.exp(-((FINE_V - vshift) / b_kms) ** 2))
    conv = np.convolve(intrinsic, kern, mode="same") * FINE_DV
    return np.interp(v_data, FINE_V, conv)


def make_line_data(wave, flux, error, valid, line):
    z = float(line["z_literature"])
    center = float(line["rest_A"]) * (1.0 + z)
    v = C_KMS * np.log(wave / center)
    mask = valid & (np.abs(v) <= 28.0)
    if np.count_nonzero(mask) < 20:
        raise RuntimeError(f"{line['id']}: only {np.count_nonzero(mask)} valid pixels")
    reference_step = 25.0 if 3300.0 <= center < 3800.0 else 100.0
    nearest = math.floor(center / reference_step) * reference_step + reference_step / 2.0
    # Match the forward-model reference grid: 25 A in the H2 region and
    # 100 A elsewhere. The selected kernel is local to this reference cell.
    return {
        **line,
        "center_wave_A": center,
        "sample_wavelength_A": nearest,
        "v": v[mask],
        "flux": flux[mask],
        "error": error[mask],
        "n_pixels": int(np.count_nonzero(mask)),
    }


def fit_model_fixed_native_scale(line_data, summary, profiles, model,
                                    b_prior_kms=B_J3_KMS,
                                    b_prior_err_kms=B_J3_ERR_KMS,
                                    use_prior=False):
    """Fit intrinsic b and line nuisance parameters with the measured LSF fixed at scale 1.

    This isolates kernel shape at the empirically propagated native resolution.
    It is not an independent validation, but avoids the unconstrained b--LSF
    scale degeneracy exposed by the free-scale fits.
    """
    x0 = [b_prior_kms if use_prior else 3.5]
    lower = [2.0 if use_prior else 0.5]
    upper = [5.0 if use_prior else 8.0]
    for line in line_data:
        x0.extend([math.log(0.3), 0.0, 1.0, 0.0])
        lower.extend([-7.0, -5.0, 0.80, -0.15])
        upper.extend([4.0, 5.0, 1.20, 0.15])

    def residual(params):
        b_kms = float(params[0])
        output = [(b_kms - b_prior_kms) / b_prior_err_kms] if use_prior else []
        idx = 1
        for line in line_data:
            log_tau, vshift, c0, c1 = params[idx:idx + 4]
            idx += 4
            tau0 = math.exp(float(log_tau))
            kern = fine_kernel(line["sample_wavelength_A"], summary, profiles,
                               model, scale=1.0)
            absorption = convolved_absorption(
                line["v"], tau0, vshift, b_kms, kern
            )
            continuum = c0 + c1 * (line["v"] / 28.0)
            output.extend((continuum * absorption - line["flux"]) / line["error"])
        return np.asarray(output, dtype=float)

    result = least_squares(
        residual, np.asarray(x0),
        bounds=(np.asarray(lower), np.asarray(upper)),
        max_nfev=3000, loss="linear", x_scale="jac"
    )
    residual_all = residual(result.x)
    prior_chi2 = (
        float(((float(result.x[0]) - b_prior_kms) / b_prior_err_kms) ** 2)
        if use_prior else 0.0
    )
    spectral_chi2 = max(float(np.sum(residual_all ** 2)) - prior_chi2, 0.0)
    ndata = int(sum(line["n_pixels"] for line in line_data))
    npar = int(len(result.x))
    dof = max(ndata - npar, 1)
    return {
        "success": bool(result.success),
        "message": str(result.message),
        "b_km_s": float(result.x[0]),
        "instrumental_scale": 1.0,
        "instrumental_scale_fixed": True,
        "prior_used_for_optimization": bool(use_prior),
        "prior_chi2_not_counted_as_data": prior_chi2,
        "spectral_chi2": spectral_chi2,
        "reduced_chi2": spectral_chi2 / dof,
        "bic": spectral_chi2 + npar * math.log(max(ndata, 2)),
        "ndata": ndata,
        "n_parameters": npar,
        "dof": dof,
        "at_lower_intrinsic_b_bound": bool(float(result.x[0]) <= lower[0] + 1e-5),
        "at_upper_intrinsic_b_bound": bool(float(result.x[0]) >= upper[0] - 1e-5),
        "intrinsic_b_bounds_km_s": [lower[0], upper[0]],
        "parameters": result.x.tolist(),
    }


def fit_two_component_native_scale(line_data, summary, profiles, model):
    """Unregularized two-component Doppler absorption fit at fixed native LSF scale."""
    x0 = [1.0, 1.9, 4.0]
    lower = [0.2, 0.2, 0.0]
    upper = [5.0, 5.0, 12.0]
    for line in line_data:
        # Two component optical depths, common line shift, and local continuum.
        x0.extend([math.log(0.25), math.log(0.02), 0.0, 1.0, 0.0])
        lower.extend([-10.0, -10.0, -5.0, 0.80, -0.15])
        upper.extend([6.0, 6.0, 5.0, 1.20, 0.15])

    def residual(params):
        b1, b2, delta_v = map(float, params[:3])
        output = []
        idx = 3
        for line in line_data:
            log_tau1, log_tau2, vshift, c0, c1 = params[idx:idx + 5]
            idx += 5
            tau1, tau2 = math.exp(float(log_tau1)), math.exp(float(log_tau2))
            intrinsic = np.exp(
                -tau1 * np.exp(-((FINE_V - vshift) / b1) ** 2)
                -tau2 * np.exp(-((FINE_V - vshift - delta_v) / b2) ** 2)
            )
            kern = fine_kernel(line["sample_wavelength_A"], summary, profiles,
                               model, scale=1.0)
            conv = np.convolve(intrinsic, kern, mode="same") * FINE_DV
            absorption = np.interp(line["v"], FINE_V, conv)
            continuum = c0 + c1 * (line["v"] / 28.0)
            output.extend((continuum * absorption - line["flux"]) / line["error"])
        return np.asarray(output, dtype=float)

    result = least_squares(
        residual, np.asarray(x0),
        bounds=(np.asarray(lower), np.asarray(upper)),
        max_nfev=5000, loss="linear", x_scale="jac",
    )
    spectral_residual = residual(result.x)
    chi2 = float(np.sum(spectral_residual ** 2))
    ndata = int(sum(line["n_pixels"] for line in line_data))
    npar = int(len(result.x))
    dof = max(ndata - npar, 1)
    return {
        "success": bool(result.success),
        "message": str(result.message),
        "intrinsic_b1_km_s": float(result.x[0]),
        "intrinsic_b2_km_s": float(result.x[1]),
        "component_separation_km_s": float(result.x[2]),
        "instrumental_scale": 1.0,
        "instrumental_scale_fixed": True,
        "spectral_chi2": chi2,
        "reduced_chi2": chi2 / dof,
        "bic": chi2 + npar * math.log(max(ndata, 2)),
        "ndata": ndata,
        "n_parameters": npar,
        "dof": dof,
        "parameters": result.x.tolist(),
    }


def match_literature_exposure_sets(fits_path: Path):
    """Match literature exposure logs against the coadd ExposureInfo DP IDs.

    Rahmani et al. (2013) Table 1 gives 19 exact UT start timestamps. The
    Noterdaeme et al. (2007) observation section names programmes 072.A-0442,
    073.A-0071 and 074.A-0201. This is a provenance match, not a claim that
    either paper's fitted b value is statistically independent of the coadd.
    """
    expected_2013 = [
        ("EXP01", "2010-07-13T07:59:03.56"),
        ("EXP02", "2010-07-15T07:46:52.45"),
        ("EXP03", "2010-08-09T06:33:45.04"),
        ("EXP04", "2010-08-10T07:06:48.37"),
        ("EXP05", "2010-08-19T07:45:02.18"),
        ("EXP06", "2010-10-05T01:22:39.57"),
        ("EXP07", "2011-10-31T02:30:27.36"),
        ("EXP08", "2011-10-31T04:20:34.65"),
        ("EXP09", "2011-11-01T02:10:20.43"),
        ("EXP10", "2011-11-02T01:57:51.97"),
        ("EXP11", "2011-11-03T02:03:07.21"),
        ("EXP12", "2011-11-04T00:36:35.75"),
        ("EXP13", "2011-11-04T02:33:35.34"),
        ("EXP14", "2012-07-16T08:19:06.35"),
        ("EXP15", "2012-07-25T07:34:12.34"),
        ("EXP16", "2012-08-14T06:22:02.87"),
        ("EXP17", "2012-08-16T05:57:14.67"),
        ("EXP18", "2012-08-16T07:54:15.53"),
        ("EXP19", "2012-08-22T07:37:54.22"),
    ]
    older_programmes = {"072.A-0442", "073.A-0071", "074.A-0201"}
    archive_rows = {}
    with fits.open(fits_path, memmap=False) as hdul:
        if "ExposureInfo" not in hdul:
            raise RuntimeError("FITS has no ExposureInfo table")
        table = hdul["ExposureInfo"].data
        for row in table:
            archive = str(row["ArchiveFileName"]).strip()
            programme_raw = str(row["ProgramID"]).strip()
            programme = programme_raw.split("(")[0]
            if not archive or archive.lower() == "none":
                continue
            archive_rows[archive] = {
                "archive_file": archive,
                "program_id": programme,
                "program_run": programme_raw,
                "ut_date": str(row["UTDate"]).strip(),
                "exptime_s": float(row["ExpTime"]),
                "cenwav_nm": int(row["CenWav"]),
            }

    def parse_archive_time(filename):
        match = re.search(r"UVES\.(\d{4}-\d{2}-\d{2}T\d{2}:\d{2}:\d{2}\.\d+)\.fits$", filename)
        if not match:
            return None
        return datetime.fromisoformat(match.group(1))

    parsed = []
    for record in archive_rows.values():
        stamp = parse_archive_time(record["archive_file"])
        if stamp is not None:
            record["timestamp"] = stamp
            parsed.append(record)

    rahmani_rows = []
    for exposure_id, stamp_text in expected_2013:
        expected = datetime.fromisoformat(stamp_text)
        same_date = [
            record for record in parsed
            if record["timestamp"].date() == expected.date()
            and record["program_id"] == "185.A-0745"
        ]
        nearest = sorted(
            same_date,
            key=lambda record: abs((record["timestamp"] - expected).total_seconds())
        )
        exact = nearest[0] if nearest else None
        delta = abs((exact["timestamp"] - expected).total_seconds()) if exact else None
        matched = exact is not None and delta <= 0.05
        # The coadd has two UVES arm/setup DP IDs around each published start.
        associated = [
            record for record in same_date
            if abs((record["timestamp"] - expected).total_seconds()) <= 20.0
        ]
        rahmani_rows.append({
            "paper": "Rahmani et al. 2013 Table 1",
            "exposure_id": exposure_id,
            "published_utc_start": stamp_text,
            "matched": matched,
            "match_delta_seconds": delta if delta is not None else "",
            "archive_file": exact["archive_file"] if matched else "",
            "program_id": exact["program_id"] if matched else "",
            "coadd_archive_products_within_20s": ";".join(
                record["archive_file"] for record in sorted(
                    associated, key=lambda item: item["timestamp"]
                )
            ),
            "n_associated_archive_products": len(associated),
        })

    older_rows = [
        {
            "paper": "Noterdaeme et al. 2007 cited archive programme",
            "exposure_id": "",
            "published_utc_start": record["timestamp"].isoformat(),
            "matched": True,
            "match_delta_seconds": "",
            "archive_file": record["archive_file"],
            "program_id": record["program_id"],
            "coadd_archive_products_within_20s": record["archive_file"],
            "n_associated_archive_products": 1,
            "exptime_s": record["exptime_s"],
            "cenwav_nm": record["cenwav_nm"],
        }
        for record in sorted(parsed, key=lambda item: item["timestamp"])
        if record["program_id"] in older_programmes
    ]

    programme_counts = {
        programme: sum(1 for record in archive_rows.values()
                       if record["program_id"] == programme)
        for programme in sorted(older_programmes)
    }
    all_programme_products = sum(programme_counts.values())
    rahmani_matches = sum(bool(row["matched"]) for row in rahmani_rows)
    rahmani_associated = sum(int(row["n_associated_archive_products"]) for row in rahmani_rows)
    summary = {
        "exposure_info_rows": int(len(table)),
        "unique_archive_dp_ids_in_coadd": int(len(archive_rows)),
        "rahmani_2013_table1_expected_exposures": len(expected_2013),
        "rahmani_2013_exact_timestamp_matches": rahmani_matches,
        "rahmani_2013_timestamp_tolerance_seconds": 0.05,
        "rahmani_2013_associated_archive_products_within_20s": rahmani_associated,
        "noterdaeme_2007_cited_programmes_present": sorted(
            programme for programme, count in programme_counts.items() if count > 0
        ),
        "noterdaeme_2007_archive_dp_id_count_from_cited_programmes": all_programme_products,
        "noterdaeme_2007_dp_ids_by_programme": programme_counts,
        "interpretation": (
            "The SQUAD coadd's ExposureInfo table contains all 19 Rahmani et al. (2013) "
            "Table 1 start timestamps and archive products from all three programmes cited "
            "by Noterdaeme et al. (2007). The published intrinsic-width constraints are "
            "therefore based on overlapping underlying UVES observations and are not "
            "independent priors for this coadd."
        ),
    }
    out_2013 = OUT / "rahmani_2013_exposure_timestamp_matches.csv"
    out_2007 = OUT / "noterdaeme_2007_programme_archive_products.csv"
    with out_2013.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(rahmani_rows[0].keys()))
        writer.writeheader()
        writer.writerows(rahmani_rows)
    with out_2007.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(older_rows[0].keys()))
        writer.writeheader()
        writer.writerows(older_rows)
    summary["outputs"] = {
        "rahmani_2013_timestamp_matches": str(out_2013.relative_to(ROOT)),
        "noterdaeme_2007_programme_archive_products": str(out_2007.relative_to(ROOT)),
    }
    return summary


def residual_vector(params, line_data, summary, profiles, model,
                    b_prior_kms, b_prior_err_kms, use_prior=True):
    # Shared b and instrumental scale; per-line optical depth, centroid shift,
    # and local affine continuum. Literature priors are optional because the
    # cited papers use exposures that overlap this coadd.
    b_kms = float(params[0])
    scale = float(params[1])
    out = [(b_kms - b_prior_kms) / b_prior_err_kms] if use_prior else []
    idx = 2
    for line in line_data:
        log_tau, vshift, c0, c1 = params[idx:idx + 4]
        idx += 4
        tau0 = math.exp(float(log_tau))
        kern = fine_kernel(line["sample_wavelength_A"], summary, profiles, model, scale)
        absorption = convolved_absorption(line["v"], tau0, vshift, b_kms, kern)
        continuum = c0 + c1 * (line["v"] / 28.0)
        pred = continuum * absorption
        out.extend((pred - line["flux"]) / line["error"])
    return np.asarray(out, dtype=float)


def fit_model(line_data, summary, profiles, model,
              b_prior_kms=B_J3_KMS, b_prior_err_kms=B_J3_ERR_KMS,
              use_prior=True):
    # No-prior fits use a broad positive intrinsic-width interval and expose
    # the b--instrumental-scale degeneracy instead of importing a result from
    # a literature spectrum that is part of the same SQUAD coadd.
    initial_b = b_prior_kms if use_prior else 3.5
    x0 = [initial_b, 1.0]
    lower = [2.0 if use_prior else 0.5, 0.20]
    upper = [5.0 if use_prior else 8.0, 1.50]
    for line in line_data:
        x0.extend([math.log(0.3), 0.0, 1.0, 0.0])
        lower.extend([-7.0, -5.0, 0.80, -0.15])
        upper.extend([4.0, 5.0, 1.20, 0.15])
    result = least_squares(
        residual_vector, np.asarray(x0), bounds=(np.asarray(lower), np.asarray(upper)),
        args=(line_data, summary, profiles, model, b_prior_kms, b_prior_err_kms, use_prior), max_nfev=3000,
        loss="linear", x_scale="jac",
    )
    residual = residual_vector(result.x, line_data, summary, profiles, model,
                               b_prior_kms, b_prior_err_kms, use_prior)
    # The no-prior model is the primary fit because the published values use
    # overlapping exposures. Prior-regularized fits are retained as sensitivity
    # tests, but their BIC uses only the spectral residual, never the prior.
    objective_chi2 = float(np.sum(residual ** 2))
    prior_chi2 = (
        float(((float(result.x[0]) - b_prior_kms) / b_prior_err_kms) ** 2)
        if use_prior else 0.0
    )
    spectral_chi2 = max(objective_chi2 - prior_chi2, 0.0)
    ndata = int(sum(line["n_pixels"] for line in line_data))
    npar = int(len(result.x))
    dof = max(ndata - npar, 1)
    spectral_bic = spectral_chi2 + npar * math.log(max(ndata, 2))
    return {
        "success": bool(result.success),
        "message": str(result.message),
        "b_km_s": float(result.x[0]),
        "instrumental_scale": float(result.x[1]),
        "chi2": spectral_chi2,
        "spectral_chi2": spectral_chi2,
        "prior_used_for_optimization": bool(use_prior),
        "prior_chi2_not_counted_as_data": prior_chi2,
        "total_objective_chi2_including_prior": objective_chi2,
        "intrinsic_b_bounds_km_s": [0.5, 8.0] if not use_prior else [2.0, 5.0],
        "instrumental_scale_bounds": [0.20, 1.50],
        "at_lower_instrumental_scale_bound": bool(float(result.x[1]) <= lower[1] + 1e-5),
        "at_upper_instrumental_scale_bound": bool(float(result.x[1]) >= upper[1] - 1e-5),
        "ndata": ndata,
        "n_parameters": npar,
        "dof": dof,
        "reduced_chi2": spectral_chi2 / dof,
        "bic": spectral_bic,
        "parameters": result.x.tolist(),
    }


def main():
    wave, flux, error, valid, hdr = read_spectrum(FITS_PATH)
    summary, profiles = read_lsf_products(LSF_SUMMARY, LSF_PROFILES)
    lines = [make_line_data(wave, flux, error, valid, row) for row in H2_LINES]

    # Ensure each literature-clean line is actually tied to a sufficiently
    # populated, well-covered local forward LSF sample before fitting.
    for line in lines:
        sample = line["sample_wavelength_A"]
        if sample not in summary:
            raise RuntimeError(f"{line['id']}: missing local LSF sample {sample} A")
        line["lsf_n_order_contributors"] = int(summary[sample]["n_order_kernel_contributors"])
        line["lsf_mean_coverage"] = float(summary[sample]["mean_native_profile_weight_coverage"])
        line["lsf_p10_coverage"] = float(summary[sample]["p10_output_pixel_weight_coverage"])

    empirical = fit_model(lines, summary, profiles, "empirical")
    gaussian = fit_model(lines, summary, profiles, "gaussian")

    # Alternative literature prior from the 2004 UVES analysis of the same
    # absorber. This is a prior-sensitivity test, not an independent LSF
    # validation: the SQUAD coadd can include overlapping archive exposures.
    empirical_2007 = fit_model(
        lines, summary, profiles, "empirical", B_J3_2007_KMS, B_J3_2007_ERR_KMS
    )
    gaussian_2007 = fit_model(
        lines, summary, profiles, "gaussian", B_J3_2007_KMS, B_J3_2007_ERR_KMS
    )

    # Primary unconstrained fits: both cited b values derive from observations
    # that are present in this SQUAD coadd, so they are not independent priors.
    empirical_no_prior = fit_model(lines, summary, profiles, "empirical", use_prior=False)
    gaussian_no_prior = fit_model(lines, summary, profiles, "gaussian", use_prior=False)

    # Controlled shape comparison at the empirically propagated instrumental
    # scale (factor=1): it removes the free-scale degeneracy and asks whether
    # the non-Gaussian structure improves the fit at the measured resolution.
    empirical_fixed_native = fit_model_fixed_native_scale(
        lines, summary, profiles, "empirical", use_prior=False
    )
    gaussian_fixed_native = fit_model_fixed_native_scale(
        lines, summary, profiles, "gaussian", use_prior=False
    )
    # The published Rahmani analysis considered single- and two-component
    # Voigt profiles and marginally favoured two components. This simplified
    # two-Doppler-component fit tests whether that physical structure changes
    # the empirical-versus-Gaussian kernel-shape comparison.
    empirical_two_component = fit_two_component_native_scale(
        lines, summary, profiles, "empirical"
    )
    gaussian_two_component = fit_two_component_native_scale(
        lines, summary, profiles, "gaussian"
    )
    leave_one_out_two_component = []
    for excluded in lines:
        subset = [line for line in lines if line["id"] != excluded["id"]]
        loo_emp_two = fit_two_component_native_scale(
            subset, summary, profiles, "empirical"
        )
        loo_gau_two = fit_two_component_native_scale(
            subset, summary, profiles, "gaussian"
        )
        leave_one_out_two_component.append({
            "excluded_line": excluded["id"],
            "delta_bic_empirical_minus_gaussian": (
                loo_emp_two["bic"] - loo_gau_two["bic"]
            ),
            "empirical_b1_km_s": loo_emp_two["intrinsic_b1_km_s"],
            "empirical_b2_km_s": loo_emp_two["intrinsic_b2_km_s"],
            "empirical_separation_km_s": loo_emp_two["component_separation_km_s"],
            "gaussian_b1_km_s": loo_gau_two["intrinsic_b1_km_s"],
            "gaussian_b2_km_s": loo_gau_two["intrinsic_b2_km_s"],
            "gaussian_separation_km_s": loo_gau_two["component_separation_km_s"],
        })

    leave_one_out_fixed_native = []
    for excluded in lines:
        subset = [line for line in lines if line["id"] != excluded["id"]]
        loo_emp = fit_model_fixed_native_scale(
            subset, summary, profiles, "empirical", use_prior=False
        )
        loo_gau = fit_model_fixed_native_scale(
            subset, summary, profiles, "gaussian", use_prior=False
        )
        leave_one_out_fixed_native.append({
            "excluded_line": excluded["id"],
            "delta_bic_empirical_minus_gaussian": loo_emp["bic"] - loo_gau["bic"],
            "empirical_b_km_s": loo_emp["b_km_s"],
            "gaussian_b_km_s": loo_gau["b_km_s"],
        })

    # Exact exposure provenance cross-match against the FITS ExposureInfo table.
    exposure_overlap = match_literature_exposure_sets(FITS_PATH)
    if exposure_overlap["rahmani_2013_exact_timestamp_matches"] != 19:
        raise RuntimeError(
            "Expected 19/19 Rahmani Table 1 exposure timestamps to match; found "
            f"{exposure_overlap['rahmani_2013_exact_timestamp_matches']}"
        )
    if exposure_overlap["noterdaeme_2007_archive_dp_id_count_from_cited_programmes"] != 18:
        raise RuntimeError(
            "Expected 18 coadd archive DP IDs from the three Noterdaeme programmes; found "
            f"{exposure_overlap['noterdaeme_2007_archive_dp_id_count_from_cited_programmes']}"
        )

    # Leave-one-line-out influence check: the kernel-shape preference should
    # not be driven entirely by one transition or local continuum placement.
    leave_one_out = []
    for excluded in lines:
        subset = [line for line in lines if line["id"] != excluded["id"]]
        loo_empirical = fit_model(subset, summary, profiles, "empirical")
        loo_gaussian = fit_model(subset, summary, profiles, "gaussian")
        leave_one_out.append({
            "excluded_line": excluded["id"],
            "n_lines": len(subset),
            "empirical_reduced_chi2": loo_empirical["reduced_chi2"],
            "gaussian_reduced_chi2": loo_gaussian["reduced_chi2"],
            "delta_bic_empirical_minus_gaussian": (
                loo_empirical["bic"] - loo_gaussian["bic"]
            ),
            "empirical_b_km_s": loo_empirical["b_km_s"],
            "gaussian_b_km_s": loo_gaussian["b_km_s"],
            "empirical_instrumental_scale": loo_empirical["instrumental_scale"],
            "gaussian_instrumental_scale": loo_gaussian["instrumental_scale"],
        })

    leave_one_out_2007_prior = []
    for excluded in lines:
        subset = [line for line in lines if line["id"] != excluded["id"]]
        loo_empirical = fit_model(
            subset, summary, profiles, "empirical", B_J3_2007_KMS, B_J3_2007_ERR_KMS
        )
        loo_gaussian = fit_model(
            subset, summary, profiles, "gaussian", B_J3_2007_KMS, B_J3_2007_ERR_KMS
        )
        leave_one_out_2007_prior.append({
            "excluded_line": excluded["id"],
            "delta_bic_empirical_minus_gaussian": (
                loo_empirical["bic"] - loo_gaussian["bic"]
            ),
            "empirical_b_km_s": loo_empirical["b_km_s"],
            "gaussian_b_km_s": loo_gaussian["b_km_s"],
            "empirical_instrumental_scale": loo_empirical["instrumental_scale"],
            "gaussian_instrumental_scale": loo_gaussian["instrumental_scale"],
        })

    per_line = []
    p = empirical_fixed_native["parameters"]
    idx = 1
    for line in lines:
        log_tau, vshift, c0, c1 = p[idx:idx + 4]
        idx += 4
        lsf = summary[line["sample_wavelength_A"]]
        per_line.append({
            "line_id": line["id"],
            "rest_wavelength_A": line["rest_A"],
            "literature_redshift": line["z_literature"],
            "observed_center_A": line["center_wave_A"],
            "local_lsf_reference_A": line["sample_wavelength_A"],
            "n_spectrum_pixels": line["n_pixels"],
            "n_lsf_order_contributors": int(lsf["n_order_kernel_contributors"]),
            "mean_lsf_weight_coverage": lsf["mean_native_profile_weight_coverage"],
            "p10_lsf_pixel_coverage": lsf["p10_output_pixel_weight_coverage"],
            "fwhm_lsf_km_s": summary[line["sample_wavelength_A"]]["fwhm_km_s"],
            "fitted_optical_depth_central": math.exp(log_tau),
            "fitted_centroid_offset_km_s": vshift,
            "fitted_continuum_at_line_center": c0,
            "fitted_continuum_slope_per_28kms": c1,
        })

    summary_out = {
        "status": "complete",
        "target": "HE 0027-1836 / J003023-181956",
        "test": "published clean H2 J=3 absorption-line profile consistency check",
        "validation_model_version": "h2_clean_line_convolution_v3_fine_reference_grid",
        "literature_reference": "Rahmani et al. 2013, MNRAS 435, 861-878, doi:10.1093/mnras/stt1356",
        "literature_intrinsic_doppler_b_km_s": B_J3_KMS,
        "literature_intrinsic_doppler_b_uncertainty_km_s": B_J3_ERR_KMS,
        "alternative_prior_reference": "Noterdaeme et al. 2007, A&A 474, 393-407, doi:10.1051/0004-6361:20078021",
        "alternative_prior_observation_epoch": "UVES observations of HE 0027-1836 in 2004",
        "alternative_prior_intrinsic_doppler_b_km_s": B_J3_2007_KMS,
        "alternative_prior_intrinsic_doppler_b_uncertainty_km_s": B_J3_2007_ERR_KMS,
        "alternative_prior_is_sensitivity_test_not_independent_validation": True,
        "n_clean_lines": len(lines),
        "exposure_provenance_crossmatch": exposure_overlap,
        "free_scale_no_prior_fit_empirical_forward_lsf": empirical_no_prior,
        "free_scale_no_prior_fit_gaussian_same_local_fwhm": gaussian_no_prior,
        "free_scale_no_prior_delta_bic_empirical_minus_gaussian": (
            empirical_no_prior["bic"] - gaussian_no_prior["bic"]
        ),
        "primary_fixed_native_scale_fit_empirical_forward_lsf": empirical_fixed_native,
        "primary_fixed_native_scale_fit_gaussian_same_local_fwhm": gaussian_fixed_native,
        "primary_fixed_native_scale_delta_bic_empirical_minus_gaussian": (
            empirical_fixed_native["bic"] - gaussian_fixed_native["bic"]
        ),
        "two_component_fixed_native_scale_fit_empirical": empirical_two_component,
        "two_component_fixed_native_scale_fit_gaussian": gaussian_two_component,
        "two_component_fixed_native_scale_delta_bic_empirical_minus_gaussian": (
            empirical_two_component["bic"] - gaussian_two_component["bic"]
        ),
        "two_component_fixed_native_scale_leave_one_line_out": leave_one_out_two_component,
        "two_component_fixed_native_scale_leave_one_line_out_delta_bic_range": [
            min(x["delta_bic_empirical_minus_gaussian"] for x in leave_one_out_two_component),
            max(x["delta_bic_empirical_minus_gaussian"] for x in leave_one_out_two_component),
        ],
        "primary_fixed_native_scale_leave_one_line_out": leave_one_out_fixed_native,
        "primary_fixed_native_scale_leave_one_line_out_delta_bic_range": [
            min(x["delta_bic_empirical_minus_gaussian"] for x in leave_one_out_fixed_native),
            max(x["delta_bic_empirical_minus_gaussian"] for x in leave_one_out_fixed_native),
        ],
        "fit_empirical_forward_lsf_2013_literature_prior_sensitivity": empirical,
        "fit_gaussian_same_local_fwhm_2013_literature_prior_sensitivity": gaussian,
        "delta_bic_empirical_minus_gaussian": empirical["bic"] - gaussian["bic"],
        "alternative_2007_prior_fit_empirical_forward_lsf_sensitivity": empirical_2007,
        "alternative_2007_prior_fit_gaussian_same_local_fwhm_sensitivity": gaussian_2007,
        "alternative_2007_prior_delta_bic_empirical_minus_gaussian": (
            empirical_2007["bic"] - gaussian_2007["bic"]
        ),
        "alternative_2007_prior_leave_one_line_out": leave_one_out_2007_prior,
        "alternative_2007_prior_leave_one_line_out_delta_bic_range": [
            min(x["delta_bic_empirical_minus_gaussian"] for x in leave_one_out_2007_prior),
            max(x["delta_bic_empirical_minus_gaussian"] for x in leave_one_out_2007_prior),
        ],
        "leave_one_line_out": leave_one_out,
        "leave_one_line_out_delta_bic_range": [
            min(x["delta_bic_empirical_minus_gaussian"] for x in leave_one_out),
            max(x["delta_bic_empirical_minus_gaussian"] for x in leave_one_out),
        ],
        "model_comparison_statistic": (
            "The primary empirical-vs-Gaussian comparison is the no-prior fit because both cited "
            "literature exposure sets are present in this coadd. Prior-regularized results are "
            "sensitivity fits only; their literature prior penalty is excluded from spectral "
            "chi-square, reduced chi-square and BIC, but their fitted parameters remain prior-influenced."
        ),
        "interpretation": (
            "The primary empirical-versus-Gaussian comparison is the no-prior fit. Both literature "
            "widths are shown only as sensitivity constraints because the ExposureInfo cross-match "
            "confirms that the coadd includes all 19 Rahmani Table 1 exposure timestamps and all "
            "three Noterdaeme cited programme IDs (18 associated archive DP IDs). The literature "
            "fits therefore reuse information from the same underlying UVES observations and are "
            "not independent external validation. A negative delta BIC favours the empirical kernel; "
            "a positive value favours the Gaussian comparator. The no-prior fit can expose the "
            "intrinsic-width/instrumental-scale degeneracy. Remaining mismatches may reflect slit "
            "illumination, wavelength calibration, multi-component absorption structure, or LSF-model error."
        ),
        "spectrum": {
            "file": str(FITS_PATH.relative_to(ROOT)),
            "npix": int(flux.size),
            "wavelength_start_A": float(wave[0]),
            "wavelength_end_A": float(wave[-1]),
            "dispersion_header": float(hdr.get("UP_DISP", float("nan"))),
            "valid_pixels": int(np.count_nonzero(valid)),
        },
        "per_line": per_line,
    }
    (OUT / "h2_lsf_validation_summary.json").write_text(
        json.dumps(summary_out, indent=2, allow_nan=False), encoding="utf-8"
    )
    with (OUT / "h2_clean_line_fits.csv").open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(per_line[0].keys()))
        writer.writeheader()
        writer.writerows(per_line)
    readme = """# H2 line cross-check of the UVES coadd LSF

This validation uses six J=3 H2 transitions described as CLEAN by Rahmani et al.
(2013), MNRAS 435, 861-878. The reproduced coadd's ExposureInfo table was
cross-matched to all 19 Table 1 UTC start times from that paper: all 19 are
present. The same coadd also contains 18 archive DP IDs from the three
programmes cited in the earlier Noterdaeme et al. (2007) study. Therefore
neither literature width is an independent prior for this coadd.

The free-scale fits are unregularized, with a broad positive b interval, and
show the intrinsic-width/instrumental-scale degeneracy. The primary controlled
shape comparison fixes the instrumental scale at 1.0 (the measured
forward-propagated native-kernel width) and compares the empirical profile with
a same-FWHM Gaussian. Both single- and two-component Doppler absorption models
are fitted; the latter addresses the two-component H2 structure discussed by
Rahmani et al. (2013). The two literature widths are retained only as
sensitivity fits because their exposure sets overlap the coadd.

Exposure cross-match tables are written to rahmani_2013_exposure_timestamp_matches.csv and noterdaeme_2007_programme_archive_products.csv. See h2_lsf_validation_summary.json and h2_clean_line_fits.csv.
"""
    (OUT / "README.md").write_text(readme, encoding="utf-8")
    print(json.dumps({
        "status": summary_out["status"],
        "free_scale_no_prior_empirical_fit": empirical_no_prior,
        "free_scale_no_prior_gaussian_fit": gaussian_no_prior,
        "free_scale_no_prior_delta_bic": summary_out["free_scale_no_prior_delta_bic_empirical_minus_gaussian"],
        "fixed_native_scale_empirical_fit": empirical_fixed_native,
        "fixed_native_scale_gaussian_fit": gaussian_fixed_native,
        "fixed_native_scale_delta_bic": summary_out["primary_fixed_native_scale_delta_bic_empirical_minus_gaussian"],
        "two_component_empirical": empirical_two_component,
        "two_component_gaussian": gaussian_two_component,
        "two_component_delta_bic": summary_out["two_component_fixed_native_scale_delta_bic_empirical_minus_gaussian"],
        "two_component_leave_one_line_out": leave_one_out_two_component,
        "fixed_native_scale_leave_one_line_out": leave_one_out_fixed_native,
        "exposure_provenance_crossmatch": exposure_overlap,
        "empirical_2013_prior_sensitivity": empirical,
        "gaussian_2013_prior_sensitivity": gaussian,
        "delta_bic_empirical_minus_gaussian_2013_prior_sensitivity": summary_out["delta_bic_empirical_minus_gaussian"],
        "alternative_2007_prior_empirical": empirical_2007,
        "alternative_2007_prior_gaussian": gaussian_2007,
        "alternative_2007_prior_delta_bic": summary_out["alternative_2007_prior_delta_bic_empirical_minus_gaussian"],
        "alternative_2007_prior_leave_one_line_out": leave_one_out_2007_prior,
        "leave_one_line_out": leave_one_out,
        "fitted_b_km_s": empirical["b_km_s"],
        "instrumental_scale": empirical["instrumental_scale"],
        "lines": per_line,
    }, indent=2), flush=True)


if __name__ == "__main__":
    main()
