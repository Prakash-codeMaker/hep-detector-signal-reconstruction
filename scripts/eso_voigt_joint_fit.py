#!/usr/bin/env python3
"""Joint tied-component, LSF-convolved Voigt fits to both members of C IV and Mg II."""
from __future__ import annotations
import csv, json, math
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from astropy.io import fits
from scipy.integrate import trapezoid
from scipy.optimize import least_squares
from scipy.special import wofz
from scipy.ndimage import gaussian_filter1d

ROOT = Path.cwd()
OUT = ROOT / "voigt_results"
OUT.mkdir(exist_ok=True)
P3 = ROOT / "uves_products/J003023-181956.fits"
ANC = ROOT / "uves_products/J003023-181956/J003023-181956.fits"
C = 299792.458
C_CGS = 2.99792458e10
R_E = 2.8179403262e-13
SQRT_PI = math.sqrt(math.pi)
Z_ABS = 2.402
IONS = {
    "CIV": {
        "rest": [1548.1949, 1550.7700],
        "f": [0.19080, 0.09520],
        "gamma": [2.65e8, 2.64e8],
        "vwin": 249.0, "vcap": 220.0, "logN0": 14.8, "b0": 28.0,
    },
    "MgII": {
        "rest": [2796.3552, 2803.5325],
        "f": [0.61550, 0.30580],
        "gamma": [2.60e8, 2.57e8],
        "vwin": 300.0, "vcap": 270.0, "logN0": 15.5, "b0": 45.0,
    },
}


def read_squad():
    with fits.open(P3, memmap=True) as hdus:
        hdu = next(h for h in hdus if getattr(getattr(h, "data", None), "names", None)
                   and {"WAVE", "FLUX", "ERR"}.issubset(set(h.data.names)))
        row = hdu.data[0]
        wave = np.asarray(row["WAVE"]).squeeze().astype(float)
        flux = np.asarray(row["FLUX"]).squeeze().astype(float)
        err = np.asarray(row["ERR"]).squeeze().astype(float)
        status = np.asarray(row["STATUS"]).squeeze()
        np_after = np.asarray(row["NPACLIP"]).squeeze()
        resolving_power = float(hdus[0].header.get("SPEC_RES", 54935.86278551532))
    with fits.open(ANC, memmap=True) as hdus:
        planes = np.asarray(hdus[0].data).squeeze().astype(float)
        if planes.shape[0] == 9:
            pass
        elif planes.shape[1] == 9:
            planes = planes.T
        else:
            raise RuntimeError(f"Unexpected ancillary array shape: {planes.shape}")
    if len(wave) != planes.shape[1]:
        raise RuntimeError("Phase-3 and ancillary array lengths differ")
    if not np.array_equal(flux, planes[0], equal_nan=True):
        raise RuntimeError("Phase-3 FLUX and ancillary UP_ARR01 do not match")
    if not np.array_equal(err, planes[1], equal_nan=True):
        raise RuntimeError("Phase-3 ERR and ancillary UP_ARR02 do not match")
    expected = planes[2]
    valid = ((status == 1) & (np_after > 0) & np.isfinite(wave) &
             np.isfinite(flux) & np.isfinite(err) & (err > 0))
    return wave, flux, err, expected, valid, resolving_power


def tau_voigt(v, logn, b, fosc, lam, gamma):
    ncol = 10.0 ** logn
    lam_cm = lam * 1e-8
    b_cms = b * 1e5
    a = gamma * lam_cm / (4.0 * math.pi * b_cms)
    u = np.asarray(v) / b
    h = np.real(wofz(u + 1j * a))
    return ncol * SQRT_PI * R_E * C_CGS * fosc * lam_cm / b_cms * h


def unpack(params, ncomp):
    comps = [tuple(params[3*i:3*i+3]) for i in range(ncomp)]
    cont = [tuple(params[3*ncomp+2*j:3*ncomp+2*j+2]) for j in range(2)]
    return comps, cont


def model(v, spec, j, params, ncomp, sigma_lsf_pix):
    comps, continua = unpack(params, ncomp)
    tau = np.zeros(v.size)
    for logn, b, vc in comps:
        tau += tau_voigt(v-vc, logn, b, spec["f"][j],
                         spec["rest"][j], spec["gamma"][j])
    trans = np.exp(-np.clip(tau, 0, 700))
    trans = gaussian_filter1d(trans, sigma_lsf_pix, mode="nearest", truncate=4.0)
    c0, c1 = continua[j]
    continuum = c0 + c1 * (v / spec["vwin"])
    return continuum * trans, trans, continuum


def initial(ncomp, spec, seed):
    rng = np.random.default_rng(800 + ncomp*53 + seed*709)
    offsets = {
        1: [0], 2: [-48, 48], 3: [-85, 0, 85], 4: [-125, -42, 42, 125]
    }[ncomp]
    p = []
    logn0 = spec["logN0"] - math.log10(ncomp)
    for v in offsets:
        p.extend([logn0+rng.normal(0, .25),
                  spec["b0"]*(1+rng.normal(0, .18)),
                  float(np.clip(v+rng.normal(0, 12), -.8*spec["vcap"], .8*spec["vcap"]))])
    p.extend([1., 0., 1., 0.])
    return np.asarray(p, dtype=float)


def fit_ion(name, spec, wave, flux, err, expected, valid, resolving_power):
    dlog = float(np.nanmedian(np.diff(np.log(wave))))
    dv_pix = C * dlog
    sigma_lsf_pix = ((C/resolving_power)/2.354820045) / dv_pix
    lines = []
    for j, rest in enumerate(spec["rest"]):
        centre = rest * (1+Z_ABS)
        v = C * np.log(wave/centre)
        ix = np.flatnonzero(np.abs(v) <= spec["vwin"])
        g = valid[ix] & np.isfinite(flux[ix]) & np.isfinite(err[ix]) & (err[ix] > 0)
        lines.append({"v": v[ix], "y": flux[ix], "sig": err[ix],
                      "good": g, "ix": ix, "centre": centre, "j": j})
    comparisons = []
    fitted = []
    for ncomp in range(1, 5):
        best = None
        for seed in range(4):
            p0 = initial(ncomp, spec, seed)
            lower, upper = [], []
            for _ in range(ncomp):
                lower += [10, 2, -spec["vcap"]]
                upper += [19, 180, spec["vcap"]]
            lower += [.72, -.25, .72, -.25]
            upper += [1.28, .25, 1.28, .25]
            lower = np.asarray(lower, float)
            upper = np.asarray(upper, float)

            def residual(params):
                values = []
                for d in lines:
                    m, _, _ = model(d["v"], spec, d["j"], params, ncomp, sigma_lsf_pix)
                    g = d["good"]
                    values.append((d["y"][g]-m[g])/d["sig"][g])
                return np.concatenate(values)

            opt = least_squares(
                residual, p0, bounds=(lower, upper), method="trf",
                loss="soft_l1", f_scale=1.5, x_scale="jac",
                max_nfev=1600, ftol=1e-8, xtol=1e-8, gtol=1e-8,
            )
            rr = residual(opt.x)
            robust = float(np.sum(2*1.5**2*(np.sqrt(1+(rr/1.5)**2)-1)))
            if best is None or robust < best["robust"]:
                best = {"params": opt.x, "robust": robust,
                        "success": bool(opt.success), "nfev": int(opt.nfev)}
        params = best["params"]
        chi2, nobs, line_fits = 0.0, 0, []
        for d in lines:
            m, trans, cont = model(d["v"], spec, d["j"], params, ncomp, sigma_lsf_pix)
            g = d["good"]
            rr = (d["y"][g]-m[g])/d["sig"][g]
            chi2 += float(np.sum(rr**2))
            nobs += int(g.sum())
            line_fits.append({"model": m, "trans": trans, "continuum": cont})
        k = params.size
        dof = max(1, nobs-k)
        reduced = chi2/dof
        bic = float(nobs*np.log(max(chi2/nobs, 1e-12)) + k*np.log(nobs))
        aic = float(nobs*np.log(max(chi2/nobs, 1e-12)) + 2*k)
        comparisons.append({
            "components": ncomp, "chi2": chi2, "dof": dof,
            "reduced_chi2": reduced, "AIC": aic, "BIC": bic,
            "robust_objective": best["robust"], "optimizer_success": best["success"],
            "nfev": best["nfev"],
        })
        fitted.append({"params": params, "models": line_fits, "chi2": chi2,
                       "dof": dof, "reduced_chi2": reduced, "BIC": bic})
    selected = min(fitted, key=lambda x: x["BIC"])
    ncomp = next(r["components"] for r in comparisons if r["BIC"] == selected["BIC"])
    params = selected["params"]
    components, continua = unpack(params, ncomp)
    comp_rows = []
    for i, (logn, b, vc) in enumerate(components, start=1):
        comp_rows.append({"component": i, "log10_N_cm-2": float(logn),
                          "b_km_s": float(b), "v_km_s": float(vc)})
    ew_rows, acf_rows, direct_rows = [], [], []
    for j, d in enumerate(lines):
        fit_model, trans, cont = model(d["v"], spec, j, params, ncomp, sigma_lsf_pix)
        restwave = spec["rest"][j] * np.exp(d["v"]/C)
        ew_model = float(trapezoid(1-trans, restwave))
        g = d["good"]
        direct_ew = float(trapezoid(1-d["y"][g], wave[d["ix"][g]])/(1+Z_ABS))
        ew_rows.append({"rest_wavelength_A": spec["rest"][j],
                        "EW_model_in_fit_window_A": ew_model})
        direct_rows.append({"rest_wavelength_A": spec["rest"][j],
                            "EW_direct_A": direct_ew})
        # Residual ACF in model-defined near-continuum pixels (diagnostic only).
        r = np.zeros(d["v"].size)
        r[g] = (d["y"][g]-fit_model[g])/d["sig"][g]
        near = (trans > .97) & g
        rhos = []
        for lag in range(1, 7):
            pairs = near[:-lag] & near[lag:]
            rhos.append(float(np.corrcoef(r[:-lag][pairs], r[lag:][pairs])[0,1])
                         if pairs.sum() >= 12 else None)
        acf_rows.append(rhos)
    summary = {
        "ion": name, "selected_component_count_min_BIC_among_1_to_4": ncomp,
        "model_comparison": comparisons,
        "selected_fit": {
            "exploratory_total_log10_N_cm-2_not_for_inference":
                float(math.log10(sum(10**c[0] for c in components))),
            "components_exploratory_not_for_inference": comp_rows,
            "EW_model_by_transition": ew_rows,
            "EW_direct_by_transition_same_fit_window": direct_rows,
            "reduced_chi2": selected["reduced_chi2"], "chi2": selected["chi2"],
            "dof": selected["dof"],
            "near_continuum_residual_autocorrelation_lags_1_to_6_by_line": acf_rows,
            "median_Phase3_ERR_fit_windows": [
                float(np.median(d["sig"][d["good"]])) for d in lines
            ],
            "median_auxiliary_expected_fluctuation_or_ERR_fit_windows": [
                float(np.median(expected[d["ix"]][d["good"]])) for d in lines
            ],
            "instrumental_FWHM_km_s": C/resolving_power,
            "pixel_velocity_spacing_km_s": dv_pix,
        },
        "method_notes": [
            "Both doublet transitions are fitted jointly, tying component logN, b and velocity.",
            "Intrinsic Voigt transmission is convolved with a Gaussian LSF from the product-level resolving power.",
            "Phase-3 FLUX/ERR are used; ancillary UP_ARR01/UP_ARR02 are verified exact matches.",
            "Ancillary UP_ARR03 expected fluctuation is retained as an alternate per-pixel uncertainty estimate, not a full covariance matrix.",
            "BIC/AIC and total/component column densities are exploratory only because residuals are serially correlated and the model is misspecified.",
            "Residual ACF is diagnostic; no formal covariance-aware parameter uncertainties are claimed.",
            "Known-redshift targeted fit at z_abs=2.402, not a blind search.",
        ],
    }
    fig, (ax, rx) = plt.subplots(2, 1, figsize=(11.5, 7), sharex=True,
                                 gridspec_kw={"height_ratios": [3, 1]})
    labels = ["stronger member", "weaker member"]
    for j, d in enumerate(lines):
        g = d["good"]
        fit_model, trans, cont = model(d["v"], spec, j, params, ncomp, sigma_lsf_pix)
        normy = d["y"]/cont
        normmodel = fit_model/cont
        norms = d["sig"]/cont
        ax.fill_between(d["v"], normmodel-norms, normmodel+norms, alpha=.10)
        ax.plot(d["v"][g], normy[g], ".", ms=2.3, alpha=.45,
                label=f'{spec["rest"][j]:.2f} A {labels[j]} data')
        ax.plot(d["v"], normmodel, lw=1.5, label=f'{spec["rest"][j]:.2f} A joint fit')
        rx.plot(d["v"][g], (d["y"][g]-fit_model[g])/d["sig"][g],
                ".", ms=2.0, alpha=.45, label=f'{spec["rest"][j]:.2f} A')
    ax.set_ylabel("Continuum-normalized flux")
    ax.set_title(f"{name}: tied-component LSF-convolved Voigt fit at z_abs={Z_ABS:.3f}")
    ax.set_ylim(-.45, 1.35)
    ax.grid(alpha=.2)
    ax.legend(ncol=2, fontsize=8)
    rx.axhline(0, color="black", lw=.8)
    rx.axhline(3, color="gray", ls="--", lw=.7)
    rx.axhline(-3, color="gray", ls="--", lw=.7)
    rx.set_ylabel("Residual / sigma")
    rx.set_xlabel("Velocity relative to each transition (km/s)")
    rx.grid(alpha=.2)
    fig.tight_layout()
    fig.savefig(OUT/f"{name}_joint_voigt_fit.png", dpi=180)
    plt.close(fig)
    (OUT/f"{name}_fit.json").write_text(json.dumps(summary, indent=2))
    return summary


def main():
    wave, flux, err, expected, valid, resolving_power = read_squad()
    results = {}
    for name, spec in IONS.items():
        print(f"Fitting {name}", flush=True)
        results[name] = fit_ion(name, spec, wave, flux, err, expected, valid, resolving_power)
        sf = results[name]["selected_fit"]
        print(json.dumps({
            "ion": name, "components": results[name]["selected_component_count_min_BIC_among_1_to_4"],
            "reduced_chi2": sf["reduced_chi2"],
            "model_EW": sf["EW_model_by_transition"],
            "direct_EW": sf["EW_direct_by_transition_same_fit_window"],
        }, indent=2), flush=True)
    (OUT/"combined_summary.json").write_text(json.dumps(results, indent=2))
    with (OUT/"model_comparison.csv").open("w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["ion", "components", "chi2", "dof", "reduced_chi2", "AIC", "BIC"])
        for ion, summary in results.items():
            for row in summary["model_comparison"]:
                writer.writerow([ion, row["components"], row["chi2"], row["dof"],
                                 row["reduced_chi2"], row["AIC"], row["BIC"]])
    print(f"Results written to {OUT}", flush=True)


if __name__ == "__main__":
    main()
