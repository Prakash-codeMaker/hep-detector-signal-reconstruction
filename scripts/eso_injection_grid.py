#!/usr/bin/env python3
"""Deterministic strength/width/component-separation injection grid on ESO SQUAD spectra."""
from __future__ import annotations

import csv
import json
import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import eso_injection_recovery as core

OUT = Path.cwd() / "injection_grid_results"
OUT.mkdir(exist_ok=True)

# Six conditions per ion: a strength sweep, a narrow profile, and two
# two-component systems with deliberately different separations.
SCENARIOS = [
    {"name": "weak_single", "kind": "single", "logN": {"CIV": 12.80, "MgII": 12.50}, "b": 12.0},
    {"name": "nominal_single", "kind": "single", "logN": {"CIV": 13.50, "MgII": 13.20}, "b": 20.0},
    {"name": "strong_single", "kind": "single", "logN": {"CIV": 14.20, "MgII": 13.90}, "b": 30.0},
    {"name": "narrow_single", "kind": "single", "logN": {"CIV": 13.50, "MgII": 13.20}, "b": 8.0},
    {"name": "close_pair", "kind": "pair", "logN_each": {"CIV": 13.20, "MgII": 12.90},
     "b": 12.0, "velocities": [-15.0, 15.0]},
    {"name": "resolved_pair", "kind": "pair", "logN_each": {"CIV": 13.40, "MgII": 13.10},
     "b": 18.0, "velocities": [-50.0, 50.0]},
]


def make_truth(ion: str, scenario: dict) -> list[dict]:
    if scenario["kind"] == "single":
        return [{"logN": float(scenario["logN"][ion]),
                 "b": float(scenario["b"]), "v": 0.0}]
    return [
        {"logN": float(scenario["logN_each"][ion]),
         "b": float(scenario["b"]), "v": float(v)}
        for v in scenario["velocities"]
    ]


def weighted_velocity(components: list[dict], logn_key: str, velocity_key: str):
    if not components:
        return None
    weights = [10.0 ** float(c[logn_key]) for c in components]
    return float(sum(w * float(c[velocity_key]) for w, c in zip(weights, components)) / sum(weights))


def summarize_component_match(truth: list[dict], recovered: list[dict]):
    if len(truth) != len(recovered):
        return {"component_logN_mae_dex": None, "component_b_mae_km_s": None,
                "component_velocity_mae_km_s": None, "separation_error_km_s": None}
    t = sorted(truth, key=lambda x: x["v"])
    r = sorted(recovered, key=lambda x: x["v_km_s"])
    logn_mae = float(np.mean([abs(float(a["logN"]) - float(b["log10_N_cm-2"]))
                              for a, b in zip(t, r)]))
    b_mae = float(np.mean([abs(float(a["b"]) - float(b["b_km_s"]))
                           for a, b in zip(t, r)]))
    v_mae = float(np.mean([abs(float(a["v"]) - float(b["v_km_s"]))
                           for a, b in zip(t, r)]))
    sep_error = None
    if len(t) == 2:
        true_sep = abs(float(t[1]["v"]) - float(t[0]["v"]))
        rec_sep = abs(float(r[1]["v_km_s"]) - float(r[0]["v_km_s"]))
        sep_error = float(abs(true_sep - rec_sep))
    return {"component_logN_mae_dex": logn_mae, "component_b_mae_km_s": b_mae,
            "component_velocity_mae_km_s": v_mae, "separation_error_km_s": sep_error}


def finite_median(values):
    clean = [float(x) for x in values if x is not None and np.isfinite(float(x))]
    return float(np.median(clean)) if clean else None


def grouped_summary(rows, key):
    groups = sorted({r[key] for r in rows})
    out = []
    for group in groups:
        selected = [r for r in rows if r[key] == group]
        errors = [r["total_logN_error_dex"] for r in selected]
        out.append({
            key: group,
            "n": len(selected),
            "exact_component_count": sum(bool(r["component_count_exact"]) for r in selected),
            "within_0p3_dex": sum(
                r["total_logN_error_dex"] is not None and abs(r["total_logN_error_dex"]) <= 0.3
                for r in selected
            ),
            "median_abs_total_logN_error_dex": finite_median(
                [abs(x) if x is not None else None for x in errors]
            ),
            "median_abs_component_velocity_error_km_s": finite_median(
                [r["component_velocity_mae_km_s"] for r in selected]
            ),
            "median_abs_separation_error_km_s": finite_median(
                [r["separation_error_km_s"] for r in selected]
            ),
        })
    return out


def main():
    rows = []
    targets = []
    for sample in core.SAMPLES:
        target = sample["target"]
        print(f"GRID TARGET {target}", flush=True)
        product = core.download_product(sample["dp_id"], target)
        wave, flux, err, valid, resolving_power = core.read_product(product)
        if not np.isfinite(resolving_power) or resolving_power <= 0:
            raise RuntimeError(f"Missing product resolving power for {target}")

        target_doc = {
            "target": target, "product_id": sample["dp_id"],
            "nominal_resolving_power": float(resolving_power),
            "valid_pixels": int(valid.sum()), "ions": []
        }

        for ion in ("CIV", "MgII"):
            spec = core.vfit.IONS[ion]
            chosen = core.choose_clean_redshift(wave, flux, valid, sample["zem"], spec, ion)
            z = float(chosen["z_injection"])
            print(f"  {ion}: selected z={z:.6f}; fitting one real-spectrum null control", flush=True)

            # One shared unmodified-spectrum control per target and ion.
            null = core.run_fit(
                f"GRID_NULL_{target}_{ion}", ion, spec, z,
                wave, flux, err, valid, resolving_power
            )
            null_fit = null["selected_fit"]
            null_components = null_fit["components_exploratory_not_for_inference"]
            null_logN = core.total_log_column(null_components)

            ion_doc = {
                "ion": ion, "z_injection": z, "redshift_selection": chosen,
                "null_control": {
                    "selected_component_count": null["selected_component_count_min_BIC_among_1_to_4"],
                    "fitted_total_log10_N_cm-2": null_logN,
                    "reduced_chi2": null_fit["reduced_chi2"],
                },
                "scenario_results": []
            }

            for scenario in SCENARIOS:
                scenario_name = scenario["name"]
                truth = make_truth(ion, scenario)
                injected_flux, injected_err, injected_lines = core.build_injected_arrays(
                    wave, flux, err, spec, z, truth, resolving_power,
                    sample["R_injection_factor"], sample["continuum_offset"],
                    sample["continuum_slope"]
                )
                label = f"GRID_{target}_{ion}_{scenario_name}"
                recovered = core.run_fit(
                    label, ion, spec, z, wave, injected_flux, injected_err,
                    valid, resolving_power
                )
                selected = recovered["selected_fit"]
                rec_components = selected["components_exploratory_not_for_inference"]
                true_logN = math.log10(sum(10.0 ** float(c["logN"]) for c in truth))
                rec_logN = core.total_log_column(rec_components)
                logn_error = rec_logN - true_logN if rec_logN is not None else None
                true_v = weighted_velocity(truth, "logN", "v")
                rec_v = weighted_velocity(rec_components, "log10_N_cm-2", "v_km_s")
                comp_metrics = summarize_component_match(truth, rec_components)
                row = {
                    "target": target, "ion": ion, "scenario": scenario_name,
                    "z_injection": z, "truth_ncomp": len(truth),
                    "recovered_ncomp": recovered["selected_component_count_min_BIC_among_1_to_4"],
                    "component_count_exact": len(truth) == recovered["selected_component_count_min_BIC_among_1_to_4"],
                    "true_total_logN": true_logN, "recovered_total_logN": rec_logN,
                    "total_logN_error_dex": logn_error,
                    "true_column_weighted_velocity_km_s": true_v,
                    "recovered_column_weighted_velocity_km_s": rec_v,
                    "centroid_velocity_error_km_s": rec_v - true_v if rec_v is not None else None,
                    **comp_metrics,
                    "reduced_chi2": float(selected["reduced_chi2"]),
                    "null_total_logN": null_logN,
                    "null_reduced_chi2": float(null_fit["reduced_chi2"]),
                    "R_injection_factor": float(sample["R_injection_factor"]),
                    "continuum_offset": float(sample["continuum_offset"]),
                    "continuum_slope": float(sample["continuum_slope"]),
                    "clean_window_score": float(chosen["clean_window_score"]),
                }
                rows.append(row)
                ion_doc["scenario_results"].append({
                    **row,
                    "truth_components": truth,
                    "recovered_components": rec_components,
                    "injected_lines": injected_lines,
                    "model_comparison": recovered["model_comparison"],
                })
                print(
                    f"    {scenario_name}: ncomp {row['truth_ncomp']}->{row['recovered_ncomp']}; "
                    f"dlogN={row['total_logN_error_dex']}; redchi2={row['reduced_chi2']:.3f}",
                    flush=True
                )
            target_doc["ions"].append(ion_doc)
        targets.append(target_doc)

    aggregate = {
        "injection_count": len(rows),
        "targets": len({r["target"] for r in rows}),
        "ions": sorted({r["ion"] for r in rows}),
        "scenarios_per_target_ion": len(SCENARIOS),
        "exact_component_count": int(sum(r["component_count_exact"] for r in rows)),
        "within_0p3_dex": int(sum(
            r["total_logN_error_dex"] is not None and abs(r["total_logN_error_dex"]) <= 0.3
            for r in rows
        )),
        "median_abs_total_logN_error_dex": finite_median(
            [abs(r["total_logN_error_dex"]) if r["total_logN_error_dex"] is not None else None
             for r in rows]
        ),
        "median_abs_component_velocity_error_km_s": finite_median(
            [r["component_velocity_mae_km_s"] for r in rows]
        ),
        "median_abs_separation_error_km_s": finite_median(
            [r["separation_error_km_s"] for r in rows]
        ),
        "by_scenario": grouped_summary(rows, "scenario"),
        "by_ion": grouped_summary(rows, "ion"),
    }

    report = {
        "title": "ESO UVES SQUAD strength, width and component-separation injection grid",
        "purpose": "Stress-test recovery across a deliberately varied but deterministic set of synthetic C IV and Mg II profiles inserted into real SQUAD spectral backgrounds.",
        "scenario_definitions": SCENARIOS,
        "aggregate": aggregate,
        "targets": targets,
        "interpretation_caveats": [
            "The 36 injected cases share only three sightlines and six automatically selected continuum-like windows; they are not a representative survey population.",
            "Injection and custom fitting use the same Voigt profile family and atomic constants, so the test measures algorithmic recovery, not independent astrophysical truth.",
            "The Gaussian injection LSF is deliberately offset from the nominal fitting resolution by the existing per-sightline 5-10 percent factors; this is not an empirical UVES LSF.",
            "The spectra retain real residual structure, but the fitter uses diagonal per-pixel errors and no calibrated full noise covariance.",
            "Automatically selected windows are not certified line-free; each should be visually vetted before scientific interpretation.",
            "The real-spectrum null fits are a small set of controls, not a calibrated false-positive-rate estimate.",
            "Component-count recovery is an algorithmic diagnostic and does not prove that a fitted decomposition is physically unique.",
            "This grid does not constitute a blind absorber search, completeness curve, purity estimate, or publication-grade measurement validation."
        ],
    }
    (OUT / "injection_grid_summary.json").write_text(json.dumps(report, indent=2, allow_nan=False))
    with (OUT / "injection_grid_summary.csv").open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)
    print("INJECTION_GRID_AGGREGATE=" + json.dumps(aggregate), flush=True)
    print(f"GRID_RESULTS={OUT}", flush=True)


if __name__ == "__main__":
    main()
