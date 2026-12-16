#!/usr/bin/env python3
"""Known-truth injection/recovery and null-control tests on ESO UVES SQUAD spectra."""
from __future__ import annotations
import csv
import json
import math
import sys
import urllib.request
from pathlib import Path

import numpy as np
from astropy.io import fits
from scipy.ndimage import gaussian_filter1d
from scipy.integrate import trapezoid

sys.path.insert(0, str(Path(__file__).resolve().parent))
import eso_voigt_joint_fit as vfit

C = 299792.458
ROOT = Path.cwd()
DATA = ROOT / "injection_data"
OUT = ROOT / "injection_results"
DATA.mkdir(exist_ok=True)
OUT.mkdir(exist_ok=True)

SAMPLES = [
    {
        "target": "J000149-015939",
        "dp_id": "ADP.2019-03-12T05:26:43.817",
        "zem": 2.815,
        "R_injection_factor": 1.05,
        "continuum_offset": 0.004,
        "continuum_slope": 0.012,
        "truth": {
            "CIV": [{"logN": 13.90, "b": 20.0, "v": 18.0}],
            "MgII": [{"logN": 13.40, "b": 22.0, "v": -20.0}],
        },
    },
    {
        "target": "J003023-181956",
        "dp_id": "ADP.2019-03-12T05:26:43.868",
        "zem": 2.550,
        "R_injection_factor": 0.95,
        "continuum_offset": -0.006,
        "continuum_slope": -0.010,
        "truth": {
            "CIV": [
                {"logN": 13.80, "b": 16.0, "v": -30.0},
                {"logN": 13.80, "b": 16.0, "v": 30.0},
            ],
            "MgII": [
                {"logN": 13.50, "b": 20.0, "v": -32.0},
                {"logN": 13.50, "b": 20.0, "v": 32.0},
            ],
        },
    },
    {
        "target": "J010516-184642",
        "dp_id": "ADP.2019-03-12T05:26:43.955",
        "zem": 3.025,
        "R_injection_factor": 1.10,
        "continuum_offset": 0.008,
        "continuum_slope": 0.008,
        "truth": {
            "CIV": [{"logN": 14.20, "b": 28.0, "v": -15.0}],
            "MgII": [
                {"logN": 13.70, "b": 22.0, "v": -25.0},
                {"logN": 13.70, "b": 22.0, "v": 25.0},
            ],
        },
    },
]

def download_product(dp_id: str, target: str) -> Path:
    path = DATA / f"{target}.fits"
    if path.exists() and path.stat().st_size > 100_000:
        return path
    url = f"https://dataportal.eso.org/dataPortal/file/{dp_id}"
    req = urllib.request.Request(url, headers={"User-Agent": "SQUAD-injection-recovery/1.0"})
    with urllib.request.urlopen(req, timeout=120) as response, path.open("wb") as out:
        while True:
            chunk = response.read(1024 * 1024)
            if not chunk:
                break
            out.write(chunk)
    if path.stat().st_size < 100_000:
        raise RuntimeError(f"Downloaded ESO spectrum is unexpectedly small: {target}")
    return path

def read_product(path: Path):
    with fits.open(path, memmap=True) as hdus:
        hdu = next(h for h in hdus if getattr(getattr(h, "data", None), "names", None)
                   and {"WAVE", "FLUX", "ERR"}.issubset(set(h.data.names)))
        names = list(hdu.data.names)
        row = hdu.data[0]
        wave = np.asarray(row["WAVE"]).squeeze().astype(float)
        flux = np.asarray(row["FLUX"]).squeeze().astype(float)
        err = np.asarray(row["ERR"]).squeeze().astype(float)
        status = np.asarray(row["STATUS"]).squeeze() if "STATUS" in names else np.ones(wave.size)
        npa = np.asarray(row["NPACLIP"]).squeeze() if "NPACLIP" in names else np.ones(wave.size)
        resolving_power = float(hdus[0].header.get("SPEC_RES", np.nan))
    n = min(wave.size, flux.size, err.size, status.size, npa.size)
    wave, flux, err, status, npa = [x[:n] for x in (wave, flux, err, status, npa)]
    good = (np.isfinite(wave) & np.isfinite(flux) & np.isfinite(err) &
            (err > 0) & (status == 1) & (npa > 0))
    order = np.argsort(wave)
    return wave[order], flux[order], err[order], good[order], resolving_power

def candidate_score(wave, flux, valid, z, spec):
    line_scores = []
    for rest in spec["rest"]:
        centre = rest * (1 + z)
        velocity = C * np.log(wave / centre)
        m = (np.abs(velocity) <= spec["vwin"]) & valid
        if m.sum() < 120:
            return None
        f = flux[m]
        median = float(np.median(f))
        q10 = float(np.percentile(f, 10))
        robust_scatter = float(1.4826 * np.median(np.abs(f - median)))
        if not np.isfinite([median, q10, robust_scatter]).all():
            return None
        # Prefer locally continuum-like windows, penalizing broad/strong absorption,
        # bad residual structure and low-flux pixels.
        score = abs(median - 1.0) + 0.30 * max(0.0, 0.90 - q10) + 0.20 * robust_scatter
        line_scores.append({
            "rest_wavelength_A": rest,
            "valid_pixels": int(m.sum()),
            "median_flux": median,
            "q10_flux": q10,
            "robust_scatter": robust_scatter,
            "score": score,
        })
    return {"score": float(np.mean([x["score"] for x in line_scores])),
            "lines": line_scores}

def choose_clean_redshift(wave, flux, valid, zem, spec, ion):
    rest0 = min(spec["rest"])
    zmin = max(wave.min() / min(spec["rest"]) - 1.0, 0.0)
    zmax = min(wave.max() / max(spec["rest"]) - 1.0, zem - 0.12)
    if ion == "CIV":
        # Keep both doublet lines redward of the quasar's Ly-alpha emission
        # to avoid selecting a Ly-alpha-forest window for this injection check.
        zmin = max(zmin, (1215.67 * (1 + zem) + 150.0) / rest0 - 1.0)
    if zmax <= zmin:
        raise RuntimeError(f"No redshift interval with two covered {ion} lines")
    candidates = np.arange(zmin, zmax, 0.0025)
    scored = []
    for z in candidates:
        result = candidate_score(wave, flux, valid, float(z), spec)
        if result is not None:
            scored.append((result["score"], float(z), result))
    if not scored:
        raise RuntimeError(f"No sufficiently sampled clean doublet window for {ion}")
    scored.sort(key=lambda x: x[0])
    score, zbest, detail = scored[0]
    if any(x["median_flux"] < 0.88 or x["q10_flux"] < 0.58 for x in detail["lines"]):
        raise RuntimeError(
            f"Could not find a clean enough {ion} injection site; best score={score}, detail={detail}"
        )
    return {
        "z_injection": zbest,
        "clean_window_score": score,
        "candidate_count": len(scored),
        "line_windows": detail["lines"],
        "selection_note": "Lowest continuum-deviation score among valid, covered candidate windows; verify visually before treating as a certified line-free region."
    }

def build_injected_arrays(wave, flux, err, spec, z, truth, resolving_power, injection_factor,
                          cont_offset, cont_slope):
    injected = flux.copy()
    injected_err = err.copy()
    dlog = float(np.nanmedian(np.diff(np.log(wave))))
    dv_pix = C * dlog
    R_true = resolving_power * injection_factor
    sigma_lsf_pix = ((C / R_true) / 2.354820045) / dv_pix
    line_products = []
    for j, rest in enumerate(spec["rest"]):
        centre = rest * (1 + z)
        v = C * np.log(wave / centre)
        tau = np.zeros(wave.size)
        for comp in truth:
            tau += vfit.tau_voigt(v - comp["v"], comp["logN"], comp["b"],
                                  spec["f"][j], rest, spec["gamma"][j])
        intrinsic = np.exp(-np.clip(tau, 0, 700))
        transmission = gaussian_filter1d(intrinsic, sigma_lsf_pix, mode="nearest", truncate=4.0)
        mask = np.abs(v) <= spec["vwin"]
        continuum_delta = cont_offset + cont_slope * (v / spec["vwin"])
        continuum_factor = np.clip(1.0 + continuum_delta, 0.8, 1.2)
        injected[mask] *= transmission[mask] * continuum_factor[mask]
        # Approximate photon-noise scaling for a multiplicative absorption injection.
        injected_err[mask] *= np.sqrt(np.clip(transmission[mask], 0.05, 1.0))
        local = mask & np.isfinite(wave)
        ew_added = float(trapezoid(1.0 - transmission[local], wave[local]) / (1 + z))
        line_products.append({
            "rest_wavelength_A": rest,
            "true_added_EW_rest_A": ew_added,
            "injected_transmission_min": float(np.min(transmission[local])),
            "instrumental_R_used_for_injection": R_true,
        })
    return injected, injected_err, line_products

def total_log_column(components):
    vals = [10.0 ** float(c["log10_N_cm-2"]) for c in components]
    return math.log10(sum(vals)) if vals else None

def run_fit(label, ion, spec, z, wave, flux, err, valid, resolving_power):
    vfit.Z_ABS = z
    vfit.OUT = OUT / label
    vfit.OUT.mkdir(parents=True, exist_ok=True)
    return vfit.fit_ion(
        label, spec, wave, flux, err, err, valid, resolving_power
    )

def main():
    rows = []
    document = {
        "title": "SQUAD known-truth absorption injection/recovery benchmark",
        "purpose": "Measure whether the joint Voigt fitter recovers injected known columns and component structures in real SQUAD residual/noise backgrounds.",
        "targets": [],
        "method_caveats": [
            "Synthetic Voigt lines are injected into real continuum-normalized Phase-3 flux, preserving its observed residual structures.",
            "The test uses a Gaussian LSF for injection and fitting, with deliberate ±5–10 percent LSF-width mismatch between true injection R and nominal fit R.",
            "Small continuum offset/slope perturbations are inserted to test local continuum freedom.",
            "The test is algorithmic self-consistency rather than independent astrophysical validation because the injection and fitting use the same Voigt atomic constants and profile family.",
            "No full covariance matrix is inferred; actual correlated noise remains in the spectrum but the optimizer still uses diagonal errors.",
            "Candidate injection windows are selected automatically by local continuum-like flux metrics and should be visually inspected before scientific use.",
            "A null control fits the unmodified real spectrum at the selected injection redshift to assess spurious absorption fits.",
        ],
    }

    for sample in SAMPLES:
        target = sample["target"]
        print("TARGET", target, flush=True)
        product = download_product(sample["dp_id"], target)
        wave, flux, err, valid, resolving_power = read_product(product)
        if not np.isfinite(resolving_power) or resolving_power <= 0:
            raise RuntimeError(f"Missing product resolving power for {target}")
        if not (0.75 < float(np.median(flux[valid])) < 1.25):
            raise RuntimeError(f"Spectrum does not appear continuum normalized for {target}")
        target_result = {
            "target": target, "product_id": sample["dp_id"],
            "wavelength_range_A": [float(wave.min()), float(wave.max())],
            "pixels": int(wave.size), "valid_pixels": int(valid.sum()),
            "nominal_resolving_power": resolving_power,
            "nominal_pixel_velocity_spacing_km_s": float(C*np.median(np.diff(np.log(wave)))),
            "injections": [],
        }
        for ion in ("CIV", "MgII"):
            spec = vfit.IONS[ion]
            chosen = choose_clean_redshift(wave, flux, valid, sample["zem"], spec, ion)
            z = chosen["z_injection"]
            truth = sample["truth"][ion]
            injected_flux, injected_err, injected_lines = build_injected_arrays(
                wave, flux, err, spec, z, truth, resolving_power,
                sample["R_injection_factor"], sample["continuum_offset"], sample["continuum_slope"]
            )

            # Baseline null control: same redshift, same fit window, no artificial line.
            null = run_fit(
                f"NULL_{target}_{ion}", ion, spec, z, wave, flux, err, valid, resolving_power
            )
            # Injection recovery: known synthetic components added to the unmodified spectrum.
            recovered = run_fit(
                f"INJECT_{target}_{ion}", ion, spec, z,
                wave, injected_flux, injected_err, valid, resolving_power
            )
            true_logN = math.log10(sum(10.0**float(c["logN"]) for c in truth))
            rec_components = recovered["selected_fit"]["components_exploratory_not_for_inference"]
            null_components = null["selected_fit"]["components_exploratory_not_for_inference"]
            rec_logN = total_log_column(rec_components)
            null_logN = total_log_column(null_components)
            rec_vel = (
                sum((10.0**c["log10_N_cm-2"])*c["v_km_s"] for c in rec_components) /
                sum(10.0**c["log10_N_cm-2"] for c in rec_components)
                if rec_components else None
            )
            true_vel = (
                sum((10.0**c["logN"])*c["v"] for c in truth) /
                sum(10.0**c["logN"] for c in truth)
            )
            recovery = {
                "target": target, "ion": ion, "z_injection": z,
                "redshift_selection": chosen,
                "truth_components": truth,
                "true_total_log10_N_cm-2": true_logN,
                "true_column_weighted_velocity_km_s": true_vel,
                "injection_R_factor_relative_to_fit_R": sample["R_injection_factor"],
                "continuum_offset": sample["continuum_offset"],
                "continuum_slope_fractional_across_fit_half_window": sample["continuum_slope"],
                "injected_lines": injected_lines,
                "null_control": {
                    "selected_component_count": null["selected_component_count_min_BIC_among_1_to_4"],
                    "fitted_total_log10_N_cm-2": null_logN,
                    "reduced_chi2": null["selected_fit"]["reduced_chi2"],
                },
                "recovery": {
                    "selected_component_count": recovered["selected_component_count_min_BIC_among_1_to_4"],
                    "recovered_components": rec_components,
                    "recovered_total_log10_N_cm-2": rec_logN,
                    "total_logN_error_dex": rec_logN-true_logN if rec_logN is not None else None,
                    "recovered_column_weighted_velocity_km_s": rec_vel,
                    "velocity_error_km_s": rec_vel-true_vel if rec_vel is not None else None,
                    "reduced_chi2": recovered["selected_fit"]["reduced_chi2"],
                    "model_EW_by_transition": recovered["selected_fit"]["EW_model_by_transition"],
                    "direct_EW_by_transition": recovered["selected_fit"]["EW_direct_by_transition_same_fit_window"],
                    "fit_model_comparison": recovered["model_comparison"],
                },
            }
            target_result["injections"].append(recovery)
            rows.append({
                "target": target, "ion": ion, "z_injection": z,
                "truth_ncomp": len(truth),
                "recovered_ncomp": recovery["recovery"]["selected_component_count"],
                "true_logN": true_logN, "recovered_logN": rec_logN,
                "logN_error_dex": recovery["recovery"]["total_logN_error_dex"],
                "true_v_km_s": true_vel, "recovered_v_km_s": rec_vel,
                "velocity_error_km_s": recovery["recovery"]["velocity_error_km_s"],
                "reduced_chi2": recovery["recovery"]["reduced_chi2"],
                "null_logN": null_logN,
                "null_reduced_chi2": null["selected_fit"]["reduced_chi2"],
                "R_injection_factor": sample["R_injection_factor"],
                "continuum_offset": sample["continuum_offset"],
                "continuum_slope": sample["continuum_slope"],
                "clean_window_score": chosen["clean_window_score"],
            })
        document["targets"].append(target_result)

    # Compact aggregate accuracy and null-control diagnostics.
    errors = [r["logN_error_dex"] for r in rows if r["logN_error_dex"] is not None]
    velocity_errors = [r["velocity_error_km_s"] for r in rows if r["velocity_error_km_s"] is not None]
    document["aggregate"] = {
        "injection_count": len(rows),
        "median_absolute_logN_error_dex": float(np.median(np.abs(errors))) if errors else None,
        "maximum_absolute_logN_error_dex": float(np.max(np.abs(errors))) if errors else None,
        "median_absolute_velocity_error_km_s": float(np.median(np.abs(velocity_errors))) if velocity_errors else None,
        "number_with_abs_logN_error_le_0.3_dex": int(sum(abs(x) <= 0.3 for x in errors)),
        "number_with_component_count_recovered_exactly": int(sum(
            r["truth_ncomp"] == r["recovered_ncomp"] for r in rows
        )),
    }
    (OUT / "injection_recovery_summary.json").write_text(json.dumps(document, indent=2, allow_nan=False))
    with (OUT / "injection_recovery_summary.csv").open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)
    print("INJECTION_RECOVERY_AGGREGATE=" + json.dumps(document["aggregate"]), flush=True)
    print("INJECTION_RECOVERY_SUMMARY=" + json.dumps(rows, indent=2), flush=True)

if __name__ == "__main__":
    main()
