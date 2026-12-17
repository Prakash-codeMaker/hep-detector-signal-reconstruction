#!/usr/bin/env python3
"""Reproduce the SQUAD DR1 J003023-181956 UVES_popler v1.00 coadd.

The upstream C routine exports the final accepted order contributors after all
continuous regions have been combined. Per-output-pixel inverse-variance weights
are then joined to the order-resolved empirical ThAr kernels from the prior
workflow. The result is a wavelength-dependent, weight-aware mixture estimate;
it does not yet include an exact forward model of source-pixel integration and
output-grid redispersion of each empirical profile.
"""
from __future__ import annotations

import csv
import json
from array import array
import math
import os
import re
import shutil
import subprocess
import sys
from collections import defaultdict
from pathlib import Path
from typing import Any

import numpy as np
from astropy.io import fits

ROOT = Path.cwd()
ARCHIVE = ROOT / "archive"
SOURCE = ROOT / "UVES_popler"
RUN = ROOT / "weighted_coadd_run"
INPUTS = RUN / "inputs"
OUT = ROOT / "weighted_coadd_results"
TARGET = "J003023-181956"
UPL_REL = Path("reduction_extract") / f"{TARGET}-final-spectrum" / TARGET / f"{TARGET}.upl"
ORIGINAL_FITS_REL = UPL_REL.with_suffix(".fits")
KERNEL_ROOT = ROOT / "empirical-kernels"
C_KMS = 299792.458
WAVE_BIN_A = 100.0

EXPORT_HELPER = r'''
/* Export the final accepted source-order weights for every output coadd pixel.
   This is called once after UVES_combine_region has finished all regions, so
   each rdst==1 flag is the final post-large-error and post-sigma-clip state. */
static int UVES_export_coadd_order_weights(spectrum *spec, int nspec,
                                           cspectrum *cspec) {
  const char *outpath = getenv("UVES_COADD_WEIGHT_CSV");
  FILE *fp = NULL;
  double *sumw = NULL;
  int *ncon = NULL;
  int i = 0, j = 0, l = 0, p = 0;

  if (outpath == NULL || outpath[0] == '\0') return 1;
  sumw = (double *)calloc((size_t)cspec->np, sizeof(double));
  ncon = (int *)calloc((size_t)cspec->np, sizeof(int));
  if (sumw == NULL || ncon == NULL) {
    free(sumw); free(ncon);
    fprintf(stderr, "Could not allocate final coadd weight export arrays\n");
    return 0;
  }

  /* First pass: total accepted inverse-variance weight per coadd pixel. */
  for (i = 0; i < nspec; i++) {
    for (j = 0; j < spec[i].nor; j++) {
      if (spec[i].or[j].nuse < MINUSE || spec[i].or[j].rdst == NULL ||
          spec[i].or[j].rder == NULL) continue;
      for (l = 0; l < spec[i].or[j].nrdp; l++) {
        p = spec[i].or[j].csidx + l;
        if (p < 0 || p >= cspec->np || spec[i].or[j].rdst[l] != 1) continue;
        if (spec[i].or[j].rder[l] > 0.0 && isfinite(spec[i].or[j].rder[l])) {
          double w = 1.0 / (spec[i].or[j].rder[l] * spec[i].or[j].rder[l]);
          if (isfinite(w) && w > 0.0) { sumw[p] += w; ncon[p]++; }
        }
      }
    }
  }

  fp = fopen(outpath, "w");
  if (fp == NULL) {
    fprintf(stderr, "Could not open coadd weight export: %s\n", outpath);
    free(sumw); free(ncon);
    return 0;
  }
  fprintf(fp, "coadd_pixel_index,wavelength_A,flux_file,input_index,order_index_zero_based,"
              "order_rank,order_pixel_index,order_scale,exposure_time_s,redispersed_flux,"
              "redispersed_error,redispersed_median,redispersed_expected,redispersed_resolution,"
              "inverse_variance_weight,normalized_weight,n_contributors\n");

  /* Second pass: one row per final accepted source order and output pixel. */
  for (i = 0; i < nspec; i++) {
    for (j = 0; j < spec[i].nor; j++) {
      if (spec[i].or[j].nuse < MINUSE || spec[i].or[j].rdst == NULL ||
          spec[i].or[j].rder == NULL || spec[i].or[j].rdfl == NULL) continue;
      for (l = 0; l < spec[i].or[j].nrdp; l++) {
        double err = spec[i].or[j].rder[l];
        double w = 0.0;
        double frac = 0.0;
        p = spec[i].or[j].csidx + l;
        if (p < 0 || p >= cspec->np || spec[i].or[j].rdst[l] != 1 ||
            !(err > 0.0) || !isfinite(err) || !(sumw[p] > 0.0)) continue;
        w = 1.0 / (err * err);
        if (!(w > 0.0) || !isfinite(w)) continue;
        frac = w / sumw[p];
        fprintf(fp, "%d,%.12f,%s,%d,%d,%d,%d,%.12g,%.9g,%.12g,%.12g,"
                    "%.12g,%.12g,%.12g,%.12g,%.12g,%d\n",
                p, cspec->wl[p], spec[i].abfile, i, j, spec[i].or[j].crank,
                l, spec[i].or[j].scl, spec[i].etime,
                spec[i].or[j].rdfl[l], err,
                spec[i].or[j].rdme[l], spec[i].or[j].rdef[l],
                spec[i].or[j].rdres[l], w, frac, ncon[p]);
      }
    }
  }
  if (fflush(fp) != 0) {
    fclose(fp); free(sumw); free(ncon);
    fprintf(stderr, "Failed flushing coadd weight export\n");
    return 0;
  }
  fclose(fp);
  free(sumw); free(ncon);
  return 1;
}
'''

def run_checked(command: list[str], cwd: Path, env: dict[str, str] | None = None,
                log_path: Path | None = None, timeout: int = 3600,
                accepted_exit_codes: tuple[int, ...] = (0,)) -> None:
    print("RUN:", " ".join(command), flush=True)
    proc = subprocess.run(command, cwd=cwd, env=env, text=True,
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          timeout=timeout)
    if log_path:
        log_path.write_text(proc.stdout, encoding="utf-8", errors="replace")
    if proc.returncode not in accepted_exit_codes:
        tail = "\n".join(proc.stdout.splitlines()[-100:])
        raise RuntimeError(f"Command failed ({proc.returncode}): {' '.join(command)}\n{tail}")
    print("\n".join(proc.stdout.splitlines()[-30:]), flush=True)

def patch_upstream_source() -> None:
    path = SOURCE / "UVES_combine_region.c"
    src = path.read_text(encoding="utf-8")
    if "UVES_export_coadd_order_weights" not in src:
        src = src.replace('#include <stdlib.h>\n', '#include <stdlib.h>\n#include <stdio.h>\n', 1)
        anchor = '#include "error.h"\n'
        if src.count(anchor) != 1:
            raise RuntimeError("Unexpected UVES_combine_region.c include layout")
        src = src.replace(anchor, anchor + "\n" + EXPORT_HELPER + "\n", 1)
        end_anchor = "  /* Clean up */\n  free(*used); free(used); free(*oo); free(oo);"
        if src.count(end_anchor) != 1:
            raise RuntimeError("Could not locate final cleanup point in UVES_combine_region.c")
        src = src.replace(
            end_anchor,
            '  /* Export final post-clipping order weights once all regions are complete. */\n'
            '  if (!UVES_export_coadd_order_weights(spec, nspec, cspec))\n'
            '    errormsg("UVES_combine_region(): Failed exporting final order weights");\n\n'
            + end_anchor,
            1,
        )
        path.write_text(src, encoding="utf-8")

    makefile = SOURCE / "Makefile"
    mk = makefile.read_text(encoding="utf-8")
    # The v1.00 dependency list hard-codes MacPorts header/library locations.
    mk = mk.replace("/opt/local/include", "/usr/include")
    mk = mk.replace("/opt/local/lib", "/usr/lib/x86_64-linux-gnu")
    replacements = {
        "SHELL": "/bin/bash",
        "CC": "gcc",
        "CFLAGS": "-O2 -Wall -I./ -I/usr/include",
        "LIBS": "-lm -lcpgplot -lpgplot -lX11 -lcfitsio",
        "TARGET": "$(CURDIR)/UVES_popler",
        "DEVTARGET": "$(CURDIR)/UVES_popler.dev",
    }
    for key, value in replacements.items():
        mk, count = re.subn(rf"(?m)^{re.escape(key)}\s*=.*$", f"{key} = {value}", mk, count=1)
        if count != 1:
            raise RuntimeError(f"Could not patch Makefile variable {key}")
    makefile.write_text(mk, encoding="utf-8")

def parse_upl(path: Path):
    text = path.read_text(encoding="utf-8", errors="replace")
    records: dict[str, dict[str, str]] = {}
    for line in text.splitlines():
        match = re.match(r"^\s*(\d{3})_(PATH|FLUX|ERRO|WPOL)\s*=\s*(.*?)\s*$", line)
        if match:
            idx, key, value = match.groups()
            records.setdefault(idx, {})[key] = value
    return text, records

def prepare_inputs() -> tuple[Path, Path]:
    source_upl = ARCHIVE / UPL_REL
    original_fits = ARCHIVE / ORIGINAL_FITS_REL
    squad_root = ARCHIVE / "reduction_extract" / TARGET / TARGET
    if not source_upl.exists() or not original_fits.exists() or not squad_root.exists():
        raise FileNotFoundError(
            f"Expected original archive inputs not found: {source_upl}, {original_fits}, {squad_root}"
        )
    RUN.mkdir(parents=True, exist_ok=True)
    INPUTS.mkdir(parents=True, exist_ok=True)
    OUT.mkdir(parents=True, exist_ok=True)
    upl_text, records = parse_upl(source_upl)
    if len(records) != 84:
        raise RuntimeError(f"Expected exactly 84 UPL inputs, found {len(records)}")

    manifest = []
    for idx, rec in sorted(records.items()):
        row = {"upl_index": idx}
        for key in ("FLUX", "ERRO", "WPOL"):
            filename = Path(rec.get(key, "")).name
            candidates = sorted(squad_root.rglob(filename))
            if len(candidates) != 1:
                raise RuntimeError(f"{idx}_{key}: expected one {filename}, found {len(candidates)}")
            dest = INPUTS / filename
            if not dest.exists():
                shutil.copy2(candidates[0], dest)
            row[key.lower()] = filename
            row[f"{key.lower()}_source"] = str(candidates[0].relative_to(ARCHIVE))
        # Keep UPL paths short: v1.00 stores them in fixed-size C buffers.
        # The program runs with cwd=RUN, so "inputs/" resolves to INPUTS.
        row["path"] = "inputs/"
        manifest.append(row)

    rewritten = []
    for line in upl_text.splitlines():
        if re.match(r"^\s*\d{3}_PATH\s*=", line):
            prefix = line.split("=", 1)[0]
            line = f"{prefix}= inputs/"
        rewritten.append(line)
    run_upl = RUN / "J003023-181956-reproduction.upl"
    run_upl.write_text("\n".join(rewritten) + "\n", encoding="utf-8")
    shutil.copy2(original_fits, RUN / "original-coadd.fits")
    (RUN / "input_manifest.json").write_text(
        json.dumps({"source_upl": str(source_upl.relative_to(ARCHIVE)),
                    "n_upl_inputs": len(records), "inputs": manifest}, indent=2),
        encoding="utf-8",
    )
    return run_upl, RUN / "original-coadd.fits"

def compare_fits(original_path: Path, reproduced_path: Path) -> dict[str, Any]:
    result: dict[str, Any] = {
        "original": original_path.name,
        "reproduced": reproduced_path.name,
        "original_exists": original_path.exists(),
        "reproduced_exists": reproduced_path.exists(),
        "hdu_comparison": [],
    }
    if not reproduced_path.exists():
        result["status"] = "reproduction_output_missing"
        return result
    with fits.open(original_path, memmap=False) as orig, fits.open(reproduced_path, memmap=False) as new:
        result["original_hdus"] = [
            {"index": i, "name": h.name, "shape": list(h.data.shape) if h.data is not None and hasattr(h.data, "shape") else None}
            for i, h in enumerate(orig)
        ]
        result["reproduced_hdus"] = [
            {"index": i, "name": h.name, "shape": list(h.data.shape) if h.data is not None and hasattr(h.data, "shape") else None}
            for i, h in enumerate(new)
        ]
        orig_by_name = {h.name: h for h in orig}
        for nh in new:
            if nh.name not in orig_by_name:
                result["hdu_comparison"].append({"name": nh.name, "status": "new_hdu"})
                continue
            oh = orig_by_name[nh.name]
            entry: dict[str, Any] = {"name": nh.name, "status": "compared"}
            if oh.data is None or nh.data is None:
                entry["status"] = "no_data"
            elif oh.data.shape != nh.data.shape:
                entry["status"] = "shape_mismatch"
                entry["original_shape"] = list(oh.data.shape)
                entry["reproduced_shape"] = list(nh.data.shape)
            else:
                fields = getattr(getattr(oh.data, "dtype", None), "names", None)
                if fields:
                    cols = []
                    for col in fields:
                        a = np.asarray(oh.data[col])
                        b = np.asarray(nh.data[col])
                        if a.shape != b.shape:
                            cols.append({"column": col, "status": "shape_mismatch"})
                        elif np.issubdtype(a.dtype, np.number) and np.issubdtype(b.dtype, np.number):
                            af = a.astype(float, copy=False)
                            bf = b.astype(float, copy=False)
                            finite = np.isfinite(af) & np.isfinite(bf)
                            if np.any(finite):
                                delta = np.abs(af[finite] - bf[finite])
                                denom = np.maximum(np.abs(af[finite]), 1e-30)
                                cols.append({
                                    "column": col, "status": "numeric",
                                    "max_abs_diff": float(np.max(delta)),
                                    "median_abs_diff": float(np.median(delta)),
                                    "max_relative_diff": float(np.max(delta / denom)),
                                    "n_finite": int(np.count_nonzero(finite)),
                                    "n_mismatch_gt_1e-8": int(np.count_nonzero(delta > 1e-8)),
                                })
                            else:
                                cols.append({"column": col, "status": "no_finite_values"})
                        else:
                            equal = np.array_equal(a, b)
                            cols.append({"column": col, "status": "exact" if equal else "different",
                                         "n_equal": int(np.count_nonzero(a == b))})
                    entry["columns"] = cols
                elif np.issubdtype(oh.data.dtype, np.number) and np.issubdtype(nh.data.dtype, np.number):
                    a = np.asarray(oh.data, dtype=float)
                    b = np.asarray(nh.data, dtype=float)
                    finite = np.isfinite(a) & np.isfinite(b)
                    delta = np.abs(a[finite] - b[finite])
                    entry.update({"max_abs_diff": float(np.max(delta)) if delta.size else None,
                                  "n_values": int(delta.size)})
                else:
                    entry["status"] = "non_numeric_unstructured"
            result["hdu_comparison"].append(entry)
    result["status"] = "comparison_complete"
    return result

def summarize_weights(path: Path) -> tuple[dict[str, Any], Path]:
    if not path.exists():
        return {"status": "weights_csv_missing"}, OUT / "coadd_order_weight_summary_100A.csv"
    per_pixel: dict[int, float] = defaultdict(float)
    per_pixel_rows: dict[int, int] = defaultdict(int)
    # Use compact float buffers: the full run exports several million
    # order/pixel rows, so per-row Python dictionaries waste substantial RAM.
    groups: dict[tuple[str, str, int, int], list[array]] = defaultdict(
        lambda: [array("d"), array("d"), array("d"), array("d")]
    )
    total_rows = 0
    with path.open(newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f):
            total_rows += 1
            p = int(row["coadd_pixel_index"])
            frac = float(row["normalized_weight"])
            wave = float(row["wavelength_A"])
            per_pixel[p] += frac
            per_pixel_rows[p] += 1
            flux = row["flux_file"]
            chip = flux.rsplit("_", 1)[-1].split(".", 1)[0].upper()
            wbin = int(math.floor(wave / WAVE_BIN_A) * WAVE_BIN_A)
            key = (flux, chip, int(row["order_index_zero_based"]), wbin)
            group = groups[key]
            group[0].append(frac)
            group[1].append(float(row["inverse_variance_weight"]))
            group[2].append(float(row["order_scale"]))
            group[3].append(float(row["redispersed_resolution"]))

    sums = np.asarray(list(per_pixel.values()), dtype=float)
    summary_path = OUT / "coadd_order_weight_summary_100A.csv"
    with summary_path.open("w", newline="", encoding="utf-8") as f:
        fields = ["flux_file", "chip", "order_index_zero_based", "wavelength_bin_min_A",
                  "wavelength_bin_max_A", "n_output_pixels", "sum_normalized_weight",
                  "mean_normalized_weight", "median_normalized_weight", "p16_normalized_weight",
                  "p84_normalized_weight", "sum_inverse_variance_weight",
                  "median_order_scale", "median_order_resolution_R"]
        writer = csv.DictWriter(f, fieldnames=fields)
        writer.writeheader()
        for (flux, chip, order, wbin), vals in sorted(groups.items()):
            frac = np.frombuffer(vals[0], dtype=np.float64)
            wt = np.frombuffer(vals[1], dtype=np.float64)
            scale = np.frombuffer(vals[2], dtype=np.float64)
            rr = np.frombuffer(vals[3], dtype=np.float64)
            finite_r = rr[np.isfinite(rr) & (rr > 0)]
            writer.writerow({
                "flux_file": flux, "chip": chip, "order_index_zero_based": order,
                "wavelength_bin_min_A": wbin, "wavelength_bin_max_A": wbin + WAVE_BIN_A,
                "n_output_pixels": len(vals), "sum_normalized_weight": float(np.sum(frac)),
                "mean_normalized_weight": float(np.mean(frac)),
                "median_normalized_weight": float(np.median(frac)),
                "p16_normalized_weight": float(np.percentile(frac, 16)),
                "p84_normalized_weight": float(np.percentile(frac, 84)),
                "sum_inverse_variance_weight": float(np.sum(wt)),
                "median_order_scale": float(np.median(scale)),
                "median_order_resolution_R": float(np.median(finite_r)) if finite_r.size else "",
            })
    return {
        "status": "complete",
        "accepted_order_contribution_rows": total_rows,
        "coadd_output_pixels_with_contributors": len(per_pixel),
        "per_pixel_weight_fraction_max_abs_residual_from_one": float(np.max(np.abs(sums - 1.0))) if sums.size else None,
        "median_contributors_per_output_pixel": float(np.median(list(per_pixel_rows.values()))) if per_pixel_rows else None,
        "max_contributors_per_output_pixel": max(per_pixel_rows.values()) if per_pixel_rows else 0,
        "order_weight_groups_100A": len(groups),
    }, summary_path

def fwhm_from_profile(x: np.ndarray, y: np.ndarray) -> float | None:
    if x.size < 3 or y.size != x.size or not np.all(np.isfinite(y)):
        return None
    k = int(np.argmax(y))
    peak = float(y[k])
    if peak <= 0:
        return None
    half = peak / 2.0
    left = None
    right = None
    for i in range(k - 1, -1, -1):
        if y[i] < half <= y[i + 1]:
            d = y[i + 1] - y[i]
            left = float(x[i] + (half - y[i]) * (x[i + 1] - x[i]) / d) if d else float(x[i])
            break
    for i in range(k, x.size - 1):
        if y[i] >= half > y[i + 1]:
            d = y[i + 1] - y[i]
            right = float(x[i] + (half - y[i]) * (x[i + 1] - x[i]) / d) if d else float(x[i])
            break
    return (right - left) if left is not None and right is not None and right > left else None

def build_weighted_empirical_kernels(weight_summary: Path, kernel_file: Path) -> dict[str, Any]:
    if not weight_summary.exists() or not kernel_file.exists():
        return {"status": "kernel_or_weight_summary_missing"}
    key_weights: dict[tuple[str, str, int, int], float] = {}
    all_band_weight: dict[int, float] = defaultdict(float)
    with weight_summary.open(newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f):
            flux = row["flux_file"]
            chip = row["chip"]
            order = int(row["order_index_zero_based"])
            wbin = int(row["wavelength_bin_min_A"])
            frac_sum = float(row["sum_normalized_weight"])
            key_weights[(flux, chip, order, wbin)] = frac_sum
            all_band_weight[wbin] += frac_sum

    kernels: dict[tuple[str, str, int, int], dict[str, Any]] = {}
    with kernel_file.open(newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f):
            if row["kernel_type"] != "order":
                continue
            key = (row["input_file"], row["chip"],
                   int(row["order_index_zero_based"]),
                   int(row["wavelength_bin_min_A"]))
            obj = kernels.setdefault(key, {
                "velocity": [], "density": [], "n_lines": int(row["n_lines"])
            })
            obj["velocity"].append(float(row["velocity_offset_km_s"]))
            obj["density"].append(float(row["median_kernel_density_per_km_s"]))

    out_kernel = OUT / "weighted_empirical_coadd_velocity_kernels_100A.csv"
    out_summary = OUT / "weighted_empirical_coadd_lsf_summary_100A.csv"
    band_profiles: dict[int, list[tuple[float, np.ndarray, np.ndarray]]] = defaultdict(list)
    coverage_by_band: dict[int, dict[str, float]] = defaultdict(lambda: {"represented": 0.0, "total": 0.0, "n": 0})
    for (flux, chip, order, wbin), weight in key_weights.items():
        coverage_by_band[wbin]["total"] += weight
        k = kernels.get((flux, chip, order, wbin))
        if k is None:
            continue
        vel = np.asarray(k["velocity"], dtype=float)
        den = np.asarray(k["density"], dtype=float)
        if vel.size < 3 or den.size != vel.size:
            continue
        norm = float(np.trapz(den, vel))
        if not math.isfinite(norm) or norm <= 0:
            continue
        den = den / norm
        band_profiles[wbin].append((weight, vel, den))
        coverage_by_band[wbin]["represented"] += weight
        coverage_by_band[wbin]["n"] += 1

    summary_rows = []
    long_rows = []
    for wbin in sorted(coverage_by_band):
        info = coverage_by_band[wbin]
        represented = info["represented"]
        total = info["total"]
        coverage = represented / total if total > 0 else 0.0
        profiles = band_profiles.get(wbin, [])
        if not profiles or coverage < 0.90:
            summary_rows.append({
                "wavelength_bin_min_A": wbin, "wavelength_bin_max_A": wbin + WAVE_BIN_A,
                "n_order_kernels": len(profiles), "represented_weight_fraction": coverage,
                "status": "insufficient_kernel_weight_coverage",
            })
            continue
        velocities = profiles[0][1]
        numerator = np.zeros_like(velocities)
        weight_sum = 0.0
        for weight, vel, den in profiles:
            if vel.size != velocities.size or not np.allclose(vel, velocities, atol=1e-9):
                continue
            numerator += weight * den
            weight_sum += weight
        if weight_sum <= 0:
            continue
        mixture = numerator / weight_sum
        area = float(np.trapz(mixture, velocities))
        if area <= 0:
            continue
        mixture /= area
        centroid = float(np.trapz(velocities * mixture, velocities))
        variance = float(np.trapz(((velocities - centroid) ** 2) * mixture, velocities))
        sigma = math.sqrt(max(variance, 0.0))
        fwhm = fwhm_from_profile(velocities, mixture)
        blue_wing = velocities <= centroid - 10.0
        red_wing = velocities >= centroid + 10.0
        wing_fraction = 0.0
        if np.count_nonzero(blue_wing) >= 2:
            wing_fraction += float(np.trapz(mixture[blue_wing], velocities[blue_wing]))
        if np.count_nonzero(red_wing) >= 2:
            wing_fraction += float(np.trapz(mixture[red_wing], velocities[red_wing]))
        summary_rows.append({
            "wavelength_bin_min_A": wbin, "wavelength_bin_max_A": wbin + WAVE_BIN_A,
            "n_order_kernels": len(profiles), "represented_weight_fraction": coverage,
            "n_lines_not_weighted": sum(kernels[key]["n_lines"] for key in kernels
                                         if key[3] == wbin and key in key_weights),
            "centroid_km_s": centroid, "sigma_km_s": sigma,
            "fwhm_km_s": fwhm, "fwhm_resolving_power_R": C_KMS / fwhm if fwhm else "",
            "gaussian_sigma_resolving_power_R": C_KMS / (2.354820045 * sigma) if sigma > 0 else "",
            "wing_fraction_abs_v_ge_10_km_s": wing_fraction,
            "status": "weighted_empirical_order_kernel_mixture",
        })
        for v, density in zip(velocities, mixture):
            long_rows.append({
                "wavelength_bin_min_A": wbin, "wavelength_bin_max_A": wbin + WAVE_BIN_A,
                "velocity_offset_km_s": float(v), "kernel_density_per_km_s": float(density),
                "represented_weight_fraction": coverage, "n_order_kernels": len(profiles),
            })
    def write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
        fields = list(rows[0].keys()) if rows else []
        with path.open("w", newline="", encoding="utf-8") as f:
            writer = csv.DictWriter(f, fieldnames=fields)
            writer.writeheader()
            writer.writerows(rows)
    write_csv(out_summary, summary_rows)
    write_csv(out_kernel, long_rows)
    complete = [r for r in summary_rows if r.get("status") == "weighted_empirical_order_kernel_mixture"]
    return {
        "status": "complete",
        "wavelength_bins_total": len(summary_rows),
        "wavelength_bins_with_at_least_90pct_kernel_weight_coverage": len(complete),
        "minimum_coverage_of_reported_bins": min((r["represented_weight_fraction"] for r in complete), default=None),
        "maximum_coverage_of_reported_bins": max((r["represented_weight_fraction"] for r in complete), default=None),
        "weighted_kernel_summary": str(out_summary.relative_to(ROOT)),
        "weighted_kernel_profiles": str(out_kernel.relative_to(ROOT)),
        "interpretation": "Order-resolved empirical ThAr kernels mixed with exact final UVES_popler order-level inverse-variance contribution fractions. Native-pixel-to-output-grid profile integration is not yet explicitly forward-modelled.",
    }

def main() -> None:
    if not SOURCE.exists():
        raise FileNotFoundError("UVES_popler source checkout is missing")
    OUT.mkdir(parents=True, exist_ok=True)
    RUN.mkdir(parents=True, exist_ok=True)
    patch_upstream_source()
    run_upl, original_fits = prepare_inputs()

    make_log = OUT / "uvpopler_make.log"
    run_checked(["make", "-j2"], SOURCE, log_path=make_log, timeout=3600)
    binary = SOURCE / "UVES_popler"
    if not binary.exists():
        raise FileNotFoundError("UVES_popler binary missing after make")

    weights_csv = OUT / "coadd_order_contribution_weights.csv"
    env = os.environ.copy()
    env["UVES_COADD_WEIGHT_CSV"] = str(weights_csv.resolve())
    run_log = OUT / "uvpopler_reproduction.log"
    # UVES_popler v1.00 limits the command-line input filename length;
    # invoke the UPL by its short basename from its own working directory.
    # UVES_popler v1.00's main() returns integer 1 after normal completion.
    # Accept that legacy convention only; immediately verify all products below.
    run_checked([str(binary), "-save", "2", "-prefix", "reproduced", run_upl.name],
                RUN, env=env, log_path=run_log, timeout=3600,
                accepted_exit_codes=(0, 1))
    reproduced_fits = RUN / "reproduced.fits"
    reproduced_upl = RUN / "reproduced.upl"
    if not weights_csv.exists():
        raise FileNotFoundError("C instrumented coadd order-weight CSV was not produced")
    if not reproduced_fits.exists():
        raise FileNotFoundError("UVES_popler did not produce reproduced.fits")

    fits_comparison = compare_fits(original_fits, reproduced_fits)
    (OUT / "fits_reproduction_comparison.json").write_text(
        json.dumps(fits_comparison, indent=2), encoding="utf-8"
    )
    weight_stats, weight_summary = summarize_weights(weights_csv)
    kernel_csv = KERNEL_ROOT / "uves_empirical_lsf_profiles" / "empirical_velocity_kernels.csv"
    if not kernel_csv.exists():
        kernel_csv = next(KERNEL_ROOT.rglob("empirical_velocity_kernels.csv"), None)
    kernel_stats = build_weighted_empirical_kernels(weight_summary, kernel_csv) if kernel_csv else {
        "status": "empirical_kernel_artifact_not_found"
    }

    summary = {
        "status": "complete",
        "target": TARGET,
        "upstream_source": "https://github.com/MTMurphy77/UVES_popler/tree/v1.00",
        "upstream_version": "v1.00",
        "source_upl_header": "Version 0.72 UPL (v1.00 code)",
        "upl_input_count": 84,
        "combination_method": "combmeth=0; UVES_combine_region -> UVES_combine_nocont",
        "actual_order_weight_definition": "1 / (final post-order-scaling redispersed statistical error)^2, accepted only where final rdst==1 after large-error filtering and clipsig sigma clipping",
        "fits_reproduction": fits_comparison,
        "order_weight_statistics": weight_stats,
        "weighted_empirical_kernel_statistics": kernel_stats,
        "outputs": {
            "order_contribution_weights": str(weights_csv.relative_to(ROOT)),
            "order_weight_summary_100A": str(weight_summary.relative_to(ROOT)),
            "weighted_kernel_summary_100A": str((OUT / "weighted_empirical_coadd_lsf_summary_100A.csv").relative_to(ROOT)),
            "weighted_kernel_profiles_100A": str((OUT / "weighted_empirical_coadd_velocity_kernels_100A.csv").relative_to(ROOT)),
            "reproduced_fits": str(reproduced_fits.relative_to(ROOT)),
            "reproduced_upl": str(reproduced_upl.relative_to(ROOT)) if reproduced_upl.exists() else None,
        },
        "scientific_limits": [
            "The final order-level inverse-variance weights are exported from UVES_popler v1.00 after its own order rescaling, large-error rejection, and sigma clipping.",
            "Empirical kernels are measured from extracted ThAr profiles in the archived CPL products, joined by flux file, chip, order index, and 100-A wavelength band.",
            "The current mixture does not yet convolve each native-pixel empirical profile through the exact fractional pixel-overlap redispersion operator before mixing.",
            "ThAr illumination and slit-filling can differ from the science-object illumination; this is an empirical calibration LSF estimate, not proof of the science-object response.",
            "Only wavelength bands where at least 90 percent of the accepted order-weight mass has a matching empirical order kernel are reported as weighted mixtures."
        ]
    }
    (OUT / "weighted_coadd_lsf_reconstruction_summary.json").write_text(
        json.dumps(summary, indent=2, allow_nan=False), encoding="utf-8"
    )
    (OUT / "README.md").write_text(
        "# UVES weighted empirical coadd LSF reconstruction\n\n"
        "This artifact combines the original SQUAD DR1 archive with an instrumented "
        "UVES_popler v1.00 reproduction. The C export captures final accepted order "
        "contributors after the production order rescaling and clipping steps. "
        "Those weights are joined to order-resolved empirical ThAr profiles.\n\n"
        "The weighted profile is an important advance over averaging resolving powers, "
        "but is not yet a fully forward-modelled effective coadd response: exact native "
        "pixel integration and overlap rebinning of each profile remain to be convolved "
        "through the resampling operator, and ThAr-vs-science illumination remains a "
        "systematic limitation.\n",
        encoding="utf-8",
    )
    print(json.dumps({
        "status": summary["status"],
        "fits_reproduction_status": fits_comparison.get("status"),
        "weights": weight_stats,
        "kernels": kernel_stats,
        "outputs": summary["outputs"],
    }, indent=2), flush=True)

if __name__ == "__main__":
    main()
