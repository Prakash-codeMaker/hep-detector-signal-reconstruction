#!/usr/bin/env python3
"""Independent C IV injection cross-check using the VoigtFit package."""
from __future__ import annotations
import csv, importlib.metadata, json, math
from pathlib import Path

import numpy as np
from VoigtFit.dataset import DataSet

from eso_injection_recovery import (
    SAMPLES, download_product, read_product, choose_clean_redshift,
    build_injected_arrays,
)

C = 299792.458
ROOT = Path.cwd()
OUT = ROOT / "voigtfit_independent_results"
OUT.mkdir(exist_ok=True)

VFIT_LINE_DATA = {
    "CIV_1548": {"rest_A": 1548.1870, "f": 0.191, "gamma_s-1": 2.630e8},
    "CIV_1550": {"rest_A": 1550.7720, "f": 0.0953, "gamma_s-1": 2.630e8},
}
INJECTION_LINE_DATA = {
    "CIV_1548": {"rest_A": 1548.1949, "f": 0.19080, "gamma_s-1": 2.650e8},
    "CIV_1550": {"rest_A": 1550.7700, "f": 0.09520, "gamma_s-1": 2.640e8},
}

def component_values(params):
    result = []
    keys = list(params.keys())
    idxs = sorted({
        int(k[len("logN"):-len("_CIV")])
        for k in keys if k.startswith("logN") and k.endswith("_CIV")
    })
    for i in idxs:
        def val(name):
            obj = params.get(name)
            return float(obj.value if hasattr(obj, "value") else obj)
        z = val(f"z{i}_CIV")
        b = val(f"b{i}_CIV")
        logn = val(f"logN{i}_CIV")
        err = getattr(params.get(f"logN{i}_CIV"), "stderr", None)
        result.append({
            "component": i,
            "z": z,
            "velocity_km_s": float(C * math.log((1+z)/(1+CURRENT_Z[0]))),
            "b_km_s": b,
            "log10_N_cm-2": logn,
            "logN_stderr_dex": float(err) if err is not None and np.isfinite(err) else None,
        })
    return result

CURRENT_Z = [1.0]

def main():
    try:
        version = importlib.metadata.version("VoigtFit")
    except importlib.metadata.PackageNotFoundError:
        version = "unknown"
    results = {
        "package": "VoigtFit",
        "package_version": version,
        "purpose": "Independent C IV doublet fit of the same known-truth injections used in the custom fitter benchmark.",
        "lines_in_independent_atomic_database": VFIT_LINE_DATA,
        "injection_atomic_data": INJECTION_LINE_DATA,
        "targets": [],
        "limitations": [
            "VoigtFit and the custom fitter use different atomic line-list values; the wavelength, oscillator-strength and damping differences are recorded explicitly.",
            "The same synthetic data and underlying Gaussian LSF assumption are used for an implementation-level comparison, not independent astrophysical validation.",
            "The nominal product resolution is supplied as c/R; no empirical wavelength-dependent LSF has been provided.",
            "The real spectrum residual noise is retained, but the independent fitter uses diagonal per-pixel errors and does not apply a measured full covariance matrix.",
            "Only C IV is checked here because the VoigtFit atomic line list exposes the required C IV transitions; this run does not independently validate Mg II.",
        ],
    }

    for sample in SAMPLES:
        target = sample["target"]
        print("VOIGTFIT_TARGET", target, flush=True)
        product = download_product(sample["dp_id"], target)
        wave, flux, err, valid, R = read_product(product)
        spec = __import__("eso_voigt_joint_fit").IONS["CIV"]
        chosen = choose_clean_redshift(wave, flux, valid, sample["zem"], spec, "CIV")
        z = chosen["z_injection"]
        truth = sample["truth"]["CIV"]
        injected_flux, injected_err, injected_lines = build_injected_arrays(
            wave, flux, err, spec, z, truth, R,
            sample["R_injection_factor"], sample["continuum_offset"], sample["continuum_slope"]
        )

        dataset = DataSet(redshift=z, name=f"VoigtFit_{target}_CIV")
        dataset.verbose = False
        # Resolution argument is c/R in km/s; normalized=True preserves the SQUAD continuum.
        dataset.add_data(
            wave, injected_flux, res=C/R, err=injected_err,
            normalized=True, mask=valid, filename=target
        )
        dataset.add_many_lines(["CIV_1548", "CIV_1550"], velspan=249.0)
        dataset.cheb_order = 1
        for comp in truth:
            # Deliberately offset starting guesses so the result is not a direct echo
            # of the planted input values.
            dataset.add_component_velocity(
                "CIV",
                v=float(comp["v"] + 5.0),
                b=float(comp["b"] * 1.15),
                logN=float(comp["logN"] - 0.15),
                var_z=True, var_b=True, var_N=True,
            )
        dataset.prepare_dataset(
            norm=False, mask=False, verbose=True, check_lines=False
        )
        # VoigtFit 3.24 prepares the data by setting ready2fit; the method
        # does not return a truthy success flag on success.
        if not dataset.ready2fit:
            raise RuntimeError(
                f"VoigtFit preparation failed for {target}; "
                f"n_regions={len(dataset.regions)}, "
                f"n_lines={len(dataset.lines)}, "
                f"n_data_chunks={len(dataset.data)}"
            )
        popt, chi2 = dataset.fit(verbose=False)
        params = popt.params
        CURRENT_Z[0] = z
        components = component_values(params)
        if not components:
            raise RuntimeError(f"VoigtFit returned no CIV components for {target}")
        true_total = math.log10(sum(10.0**c["logN"] for c in truth))
        fit_total = math.log10(sum(10.0**c["log10_N_cm-2"] for c in components))
        true_centroid = (
            sum(10.0**c["logN"]*c["v"] for c in truth) /
            sum(10.0**c["logN"] for c in truth)
        )
        fit_centroid = (
            sum(10.0**c["log10_N_cm-2"]*c["velocity_km_s"] for c in components) /
            sum(10.0**c["log10_N_cm-2"] for c in components)
        )
        # Expected velocity offsets induced by the small rest-wavelength differences
        # between the injection model and VoigtFit's independent atomic line list.
        atomic_offsets = {}
        for line in VFIT_LINE_DATA:
            li = VFIT_LINE_DATA[line]["rest_A"]
            inj = INJECTION_LINE_DATA[line]["rest_A"]
            atomic_offsets[line] = float(C * math.log(inj/li))

        target_result = {
            "target": target, "product_id": sample["dp_id"],
            "z_injection": z,
            "clean_window_selection": chosen,
            "truth_components": truth,
            "injected_lines": injected_lines,
            "fit_components": components,
            "true_total_logN": true_total,
            "VoigtFit_total_logN": fit_total,
            "total_logN_error_dex": fit_total-true_total,
            "true_column_weighted_centroid_velocity_km_s": true_centroid,
            "VoigtFit_column_weighted_centroid_velocity_km_s": fit_centroid,
            "centroid_velocity_error_km_s": fit_centroid-true_centroid,
            "chi2": float(chi2),
            "reduced_chi2": float(popt.redchi),
            "fit_success": bool(popt.success),
            "fit_message": str(popt.message),
            "independent_atomic_line_rest_wavelength_velocity_offsets_km_s": atomic_offsets,
            "independent_best_fit_parameter_names": list(params.keys()),
        }
        results["targets"].append(target_result)
        print("VOIGTFIT_RESULT=" + json.dumps({
            "target": target,
            "true_total_logN": true_total,
            "VoigtFit_total_logN": fit_total,
            "logN_error_dex": fit_total-true_total,
            "true_centroid_velocity_km_s": true_centroid,
            "VoigtFit_centroid_velocity_km_s": fit_centroid,
            "velocity_error_km_s": fit_centroid-true_centroid,
            "reduced_chi2": float(popt.redchi),
            "fit_success": bool(popt.success),
        }), flush=True)

    errors = [abs(t["total_logN_error_dex"]) for t in results["targets"]]
    verrors = [abs(t["centroid_velocity_error_km_s"]) for t in results["targets"]]
    results["aggregate"] = {
        "crosschecks": len(results["targets"]),
        "median_absolute_logN_error_dex": float(np.median(errors)),
        "maximum_absolute_logN_error_dex": float(np.max(errors)),
        "median_absolute_velocity_error_km_s": float(np.median(verrors)),
        "all_optimizer_runs_success": all(t["fit_success"] for t in results["targets"]),
    }
    (OUT/"voigtfit_independent_summary.json").write_text(json.dumps(results, indent=2, allow_nan=False))
    with (OUT/"voigtfit_independent_summary.csv").open("w", newline="") as f:
        fields = [
            "target","z_injection","true_total_logN","VoigtFit_total_logN",
            "total_logN_error_dex","true_column_weighted_centroid_velocity_km_s",
            "VoigtFit_column_weighted_centroid_velocity_km_s",
            "centroid_velocity_error_km_s","reduced_chi2","fit_success"
        ]
        writer = csv.DictWriter(f, fieldnames=fields)
        writer.writeheader()
        for t in results["targets"]:
            writer.writerow({k:t.get(k) for k in fields})
    print("VOIGTFIT_AGGREGATE="+json.dumps(results["aggregate"]), flush=True)
    print("VOIGTFIT_FULL_SUMMARY="+json.dumps(results, indent=2, allow_nan=False), flush=True)

if __name__ == "__main__":
    main()
