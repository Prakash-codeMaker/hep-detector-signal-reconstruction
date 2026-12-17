#!/usr/bin/env python3
"""Independently rerun UVES_popler for the two disjoint HE 0027-1836 epochs.

Unlike the quick cross-validation, each epoch gets its own UVES_popler run:
order scaling, large-error rejection, clipping, continuum fitting, redispersion,
and final order weights are recalculated using only that epoch's input spectra.
The empirical order ThAr kernels are then propagated through that epoch's own
native-pixel overlaps and accepted order weights before the H2 comparison.

This is still same-instrument / same-sightline validation. It is not an external
instrument calibration and does not remove possible ThAr-vs-science slit
illumination differences.
"""
from __future__ import annotations

import csv
import json
import math
import re
import shutil
from pathlib import Path
from typing import Any

import numpy as np
from astropy.io import fits

import eso_uves_reproduce_weighted_coadd as base
import eso_uves_validate_h2_lsf as h2

ROOT = Path.cwd()
ARCHIVE = ROOT / "archive"
SOURCE = ROOT / "UVES_popler"
OUT = ROOT / "independent_epoch_coadd_validation"
TARGET = "J003023-181956"
UPL_REL = Path("reduction_extract") / f"{TARGET}-final-spectrum" / TARGET / f"{TARGET}.upl"
COADD_REL = UPL_REL.with_suffix(".fits")
SQUAD_ROOT = ARCHIVE / "reduction_extract" / TARGET / TARGET
KERNEL_ROOT = ROOT / "empirical-kernels"
C_KMS = 299792.458
MIN_ORDER_KERNELS = 5
MIN_COVERAGE = 0.90

COHORTS = {
    "archive_2003_2004": {
        "programmes": {"072.A-0442", "073.A-0071", "074.A-0201"},
        "cross_epoch_literature_prior": {
            "name": "Rahmani et al. (2013), 2010-2012 epoch",
            "b_km_s": 3.34, "error_km_s": 0.14,
        },
    },
    "recent_2010_2012": {
        "programmes": {"185.A-0745"},
        "cross_epoch_literature_prior": {
            "name": "Noterdaeme et al. (2007), 2003-2004 epoch",
            "b_km_s": 3.77, "error_km_s": 0.07,
        },
    },
}

CARD_RE = re.compile(
    r"^\s*(\d{3})_(PATH|FLUX|ERRO|WPOL|VSHT|DTRT)\s*=\s*(.*?)\s*$"
)
PROGRAM_RE = re.compile(r"\s*\([^)]*\)\s*$")


def program_root(value: str) -> str:
    return PROGRAM_RE.sub("", value).strip()


def read_flux_programme_map(coadd_fits: Path) -> dict[str, dict[str, str]]:
    """Map UPL flux-product names to their science programme using ExposureInfo."""
    with fits.open(coadd_fits, memmap=False) as hdul:
        hdu = next((x for x in hdul if x.name.upper() == "EXPOSUREINFO"), None)
        if hdu is None or hdu.data is None:
            raise RuntimeError("Original coadd has no populated ExposureInfo table")
        names = {x.upper(): x for x in (hdu.data.dtype.names or [])}

        def get(row, *choices):
            for choice in choices:
                actual = names.get(choice.upper())
                if actual is not None:
                    return row[actual]
            return ""

        result: dict[str, dict[str, str]] = {}
        for row in hdu.data:
            raw_flux = str(get(row, "FluxFileName", "FluxFilename", "FluxFile")).strip()
            if not raw_flux:
                continue
            flux = Path(raw_flux).name
            raw_program = str(get(row, "ProgramID", "ProgrammeID")).strip()
            program = program_root(raw_program)
            obid = str(get(row, "OBID", "OBId")).strip()
            if not program:
                raise RuntimeError(f"Missing programme for ExposureInfo flux {flux}")
            key = flux.lower()
            record = {"flux_file": flux, "program_id": program, "obid": obid}
            if key in result and result[key]["program_id"] != program:
                raise RuntimeError(f"Conflicting programme metadata for {flux}")
            result[key] = record
    if len(result) != 84:
        raise RuntimeError(f"Expected 84 unique flux-to-programme records, found {len(result)}")
    return result


def parse_upl(path: Path) -> tuple[list[str], dict[str, dict[str, str]]]:
    lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    records: dict[str, dict[str, str]] = {}
    for line in lines:
        match = CARD_RE.match(line)
        if match:
            index, key, value = match.groups()
            records.setdefault(index, {})[key] = value
    if len(records) != 84:
        raise RuntimeError(f"Expected exactly 84 UPL entries, found {len(records)}")
    for index, record in records.items():
        for key in ("PATH", "FLUX", "ERRO", "WPOL"):
            if key not in record:
                raise RuntimeError(f"UPL entry {index} is missing {key}")
    return lines, records


def write_subset_upl(
    original_lines: list[str],
    records: dict[str, dict[str, str]],
    selected_indices: list[str],
    run_dir: Path,
) -> Path:
    """Write a valid, compactly reindexed UPL while retaining global settings."""
    index_map = {old: f"{i:03d}" for i, old in enumerate(selected_indices, start=1)}
    output: list[str] = []
    n_spectra_lines = 0
    n_actions_lines = 0
    for line in original_lines:
        if re.match(r"^\s*Number_of_spectra\s*=", line):
            output.append(f"Number_of_spectra = {len(selected_indices)}")
            n_spectra_lines += 1
            continue
        if re.match(r"^\s*Number_of_actions\s*=", line):
            # The archived action log references original 84-spectrum indices,
            # order numbers and fitted continua/scales. Replaying it against a
            # smaller reindexed subset is invalid and can crash UVES_popler.
            # A truly independent epoch reduction starts with no saved actions.
            output.append("Number_of_actions = 0")
            n_actions_lines += 1
            break
        match = CARD_RE.match(line)
        if match:
            old_index, key, value = match.groups()
            new_index = index_map.get(old_index)
            if new_index is None:
                continue
            if key == "PATH":
                value = "inputs/"
            output.append(f"{new_index}_{key} = {value}")
            continue
        output.append(line)
    if n_spectra_lines != 1:
        raise RuntimeError(f"Expected one Number_of_spectra line, found {n_spectra_lines}")
    if n_actions_lines != 1:
        raise RuntimeError(f"Expected one Number_of_actions line, found {n_actions_lines}")

    # Confirm the generated UPL contains every compact index and the declared count.
    written = "\n".join(output) + "\n"
    expected = {f"{i:03d}" for i in range(1, len(selected_indices) + 1)}
    actual = set()
    for line in output:
        match = CARD_RE.match(line)
        if match:
            actual.add(match.group(1))
    if actual != expected:
        raise RuntimeError("Subset UPL reindexing produced missing or unexpected indices")

    run_dir.mkdir(parents=True, exist_ok=True)
    upl = run_dir / "epoch-reproduction.upl"
    upl.write_text(written, encoding="utf-8")
    return upl


def prepare_cohort_inputs(
    cohort: str,
    cohort_cfg: dict[str, Any],
    source_lines: list[str],
    records: dict[str, dict[str, str]],
    flux_programmes: dict[str, dict[str, str]],
) -> tuple[Path, dict[str, Any]]:
    run_dir = OUT / cohort
    inputs_dir = run_dir / "inputs"
    inputs_dir.mkdir(parents=True, exist_ok=True)
    selected = []
    programme_counts: dict[str, int] = {}
    seen_flux: set[str] = set()

    for index, record in sorted(records.items()):
        flux = Path(record["FLUX"]).name
        metadata = flux_programmes.get(flux.lower())
        if metadata is None:
            raise RuntimeError(f"No ExposureInfo programme mapping for UPL flux {flux}")
        programme = metadata["program_id"]
        if programme not in cohort_cfg["programmes"]:
            continue
        if flux.lower() in seen_flux:
            raise RuntimeError(f"Duplicate UPL flux input in cohort: {flux}")
        seen_flux.add(flux.lower())
        selected.append(index)
        programme_counts[programme] = programme_counts.get(programme, 0) + 1

        for key in ("FLUX", "ERRO", "WPOL"):
            filename = Path(record[key]).name
            matches = sorted(SQUAD_ROOT.rglob(filename))
            if len(matches) != 1:
                raise RuntimeError(
                    f"{cohort} {index}_{key}: expected exactly one {filename}, found {len(matches)}"
                )
            target = inputs_dir / filename
            if not target.exists():
                shutil.copy2(matches[0], target)

    if not selected:
        raise RuntimeError(f"No UPL entries selected for {cohort}")
    upl = write_subset_upl(source_lines, records, selected, run_dir)
    manifest = {
        "cohort": cohort,
        "programmes": sorted(cohort_cfg["programmes"]),
        "programme_input_counts": programme_counts,
        "n_upl_inputs": len(selected),
        "input_files": len(seen_flux),
        "upl_file": str(upl.relative_to(ROOT)),
        "note": "UPL per-input settings VSHT and DTRT are preserved; PATH is rewritten to the cohort-local inputs directory; archived action history is reset to Number_of_actions=0 because it refers to the full 84-input index/order state and must not be replayed in a fresh subset reduction.",
    }
    (run_dir / "input_manifest.json").write_text(
        json.dumps(manifest, indent=2), encoding="utf-8"
    )
    return upl, manifest


def run_independent_uvpopler(
    cohort: str,
    upl: Path,
    binary: Path,
) -> tuple[Path, Path, Path]:
    run_dir = OUT / cohort
    analysis = run_dir / "analysis"
    analysis.mkdir(parents=True, exist_ok=True)
    weights = analysis / "coadd_order_contribution_weights.csv"
    overlap = analysis / "native_pixel_redispersion_overlap.csv"
    env = __import__("os").environ.copy()
    env["UVES_COADD_WEIGHT_CSV"] = str(weights.resolve())
    env["UVES_NATIVE_OVERLAP_CSV"] = str(overlap.resolve())
    log = analysis / "uvpopler_independent_epoch.log"

    base.run_checked(
        [str(binary), "-save", "2", "-prefix", "reproduced", upl.name],
        run_dir, env=env, log_path=log, timeout=5400, accepted_exit_codes=(0, 1)
    )
    spectrum = run_dir / "reproduced.fits"
    reproduced_upl = run_dir / "reproduced.upl"
    if not spectrum.exists():
        raise FileNotFoundError(f"{cohort}: UVES_popler did not create reproduced.fits")
    if not weights.exists() or not overlap.exists():
        raise FileNotFoundError(f"{cohort}: instrumented weight/overlap exports are missing")
    return spectrum, weights, overlap


def local_fine_kernel(sample, summary_map, profiles_map, model, scale):
    """Epoch-aware kernel selector; allow five orders for the smaller archive epoch."""
    if sample not in profiles_map or sample not in summary_map:
        raise KeyError(f"No native-pixel LSF kernel at {sample} A")
    info = summary_map[sample]
    if info["status"] != "forward_modelled_native_pixel_coadd_kernel":
        raise RuntimeError(f"Invalid native-pixel LSF at {sample} A")
    if info["n_order_kernel_contributors"] < MIN_ORDER_KERNELS:
        raise RuntimeError(f"Only {info['n_order_kernel_contributors']} order kernels at {sample} A")
    if info["mean_native_profile_weight_coverage"] < MIN_COVERAGE:
        raise RuntimeError(f"Mean LSF coverage below {MIN_COVERAGE} at {sample} A")
    if info["p10_output_pixel_weight_coverage"] < MIN_COVERAGE:
        raise RuntimeError(f"10th-percentile LSF coverage below {MIN_COVERAGE} at {sample} A")

    if model == "empirical":
        velocity = profiles_map[sample]["v"]
        density = profiles_map[sample]["p"]
        kernel = np.interp(h2.FINE_V / scale, velocity, density, left=0.0, right=0.0) / scale
    elif model == "gaussian":
        sigma = max(info["fwhm_km_s"] * scale / 2.354820045, 0.1)
        kernel = np.exp(-0.5 * (h2.FINE_V / sigma) ** 2) / (math.sqrt(2.0 * math.pi) * sigma)
    else:
        raise ValueError(model)
    area = float(np.trapz(kernel, h2.FINE_V))
    if area <= 0 or not math.isfinite(area):
        raise RuntimeError(f"Invalid kernel area at {sample} A")
    return kernel / area


def fit_independent_h2(
    cohort: str,
    spectrum: Path,
    lsf_summary_path: Path,
    lsf_profiles_path: Path,
) -> dict[str, Any]:
    summary, profiles = h2.read_lsf_products(lsf_summary_path, lsf_profiles_path)
    wave, flux, error, valid, header = h2.read_spectrum(spectrum)
    lines, rejected = [], []
    local_metrics = []
    for line in h2.H2_LINES:
        try:
            data = h2.make_line_data(wave, flux, error, valid, line)
            sample = data["sample_wavelength_A"]
            if sample not in summary:
                raise RuntimeError(f"No native LSF sample at {sample} A")
            # Apply the same line-window and coverage rules before the model fit.
            info = summary[sample]
            if info["status"] != "forward_modelled_native_pixel_coadd_kernel":
                raise RuntimeError(f"No valid native LSF profile at {sample} A")
            if info["n_order_kernel_contributors"] < MIN_ORDER_KERNELS:
                raise RuntimeError(f"Only {info['n_order_kernel_contributors']} order kernels at {sample} A")
            lines.append(data)
            local_metrics.append({
                "line_id": line["id"],
                "n_spectrum_pixels": data["n_pixels"],
                "sample_wavelength_A": sample,
                "n_order_kernel_contributors": int(info["n_order_kernel_contributors"]),
                "mean_native_profile_weight_coverage": info["mean_native_profile_weight_coverage"],
                "p10_output_pixel_weight_coverage": info["p10_output_pixel_weight_coverage"],
                "native_lsf_fwhm_km_s": info["fwhm_km_s"],
            })
        except Exception as exc:
            rejected.append({"line_id": line["id"], "reason": str(exc)})

    if len(lines) < 3:
        return {
            "status": "insufficient_h2_feature_coverage",
            "n_valid_h2_lines": len(lines),
            "rejected_lines": rejected,
            "local_lsf_metrics": local_metrics,
        }

    previous_kernel = h2.fine_kernel
    h2.fine_kernel = local_fine_kernel
    try:
        one_empirical = h2.fit_model_fixed_native_scale(
            lines, summary, profiles, "empirical", use_prior=False
        )
        one_gaussian = h2.fit_model_fixed_native_scale(
            lines, summary, profiles, "gaussian", use_prior=False
        )
        one_loo = []
        for omitted in lines:
            remaining = [x for x in lines if x["id"] != omitted["id"]]
            if len(remaining) < 2:
                continue
            em = h2.fit_model_fixed_native_scale(
                remaining, summary, profiles, "empirical", use_prior=False
            )
            ga = h2.fit_model_fixed_native_scale(
                remaining, summary, profiles, "gaussian", use_prior=False
            )
            one_loo.append({
                "omitted_line": omitted["id"],
                "delta_bic_empirical_minus_gaussian": em["bic"] - ga["bic"],
                "empirical_b_km_s": em["b_km_s"],
                "gaussian_b_km_s": ga["b_km_s"],
            })

        two_empirical = h2.fit_two_component_native_scale(
            lines, summary, profiles, "empirical"
        )
        two_gaussian = h2.fit_two_component_native_scale(
            lines, summary, profiles, "gaussian"
        )
        return {
            "status": "complete",
            "cohort": cohort,
            "spectrum": str(spectrum.relative_to(ROOT)),
            "n_valid_h2_lines": len(lines),
            "rejected_lines": rejected,
            "local_lsf_metrics": local_metrics,
            "one_component": {
                "empirical": one_empirical,
                "same_fwhm_gaussian": one_gaussian,
                "delta_bic_empirical_minus_gaussian": one_empirical["bic"] - one_gaussian["bic"],
                "leave_one_line_out": one_loo,
                "leave_one_line_out_delta_bic_range": [
                    min(x["delta_bic_empirical_minus_gaussian"] for x in one_loo),
                    max(x["delta_bic_empirical_minus_gaussian"] for x in one_loo),
                ] if one_loo else None,
            },
            "two_component": {
                "empirical": two_empirical,
                "same_fwhm_gaussian": two_gaussian,
                "delta_bic_empirical_minus_gaussian": two_empirical["bic"] - two_gaussian["bic"],
            },
            "instrumental_scale_fixed": 1.0,
            "priors_used": False,
            "interpretation": (
                "This validation uses a separate UVES_popler reduction for each epoch subset. "
                "Per-order scaling, rejection/clipping, continuum fitting, redispersion and accepted "
                "contributor weights are recalculated independently within the subset. The H2 fit "
                "uses no literature b prior; one- and two-component empirical-kernel models are "
                "compared with same-FWHM Gaussian controls at fixed native LSF scale."
            ),
        }
    finally:
        h2.fine_kernel = previous_kernel


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    if not SOURCE.exists():
        raise FileNotFoundError("UVES_popler source checkout not found")
    if not UPL_REL.exists() and not (ARCHIVE / UPL_REL).exists():
        raise FileNotFoundError(f"Original UPL is missing under {ARCHIVE}")
    original_upl = ARCHIVE / UPL_REL
    original_fits = ARCHIVE / COADD_REL
    if not original_fits.exists() or not SQUAD_ROOT.exists():
        raise FileNotFoundError("Original SQUAD coadd FITS or reduction products are missing")
    kernel_files = sorted(KERNEL_ROOT.rglob("empirical_velocity_kernels.csv"))
    if not kernel_files:
        raise FileNotFoundError("Order-resolved empirical ThAr kernels are missing")

    flux_programmes = read_flux_programme_map(original_fits)
    upl_lines, records = parse_upl(original_upl)
    base.SOURCE = SOURCE
    base.patch_upstream_source()
    make_log = OUT / "uvpopler_make.log"
    base.run_checked(["make", "-j2"], SOURCE, log_path=make_log, timeout=3600)
    binary = SOURCE / "UVES_popler"
    if not binary.exists():
        raise FileNotFoundError("UVES_popler binary missing after build")

    result = {
        "status": "running",
        "target": "HE 0027-1836 / J003023-181956",
        "method": (
            "Two independent UVES_popler v1.00 reductions using non-overlapping "
            "archive programme groups; each run recalculates its own order scaling, "
            "large-error rejection, sigma clipping, continuum fit, native redispersion "
            "and final accepted order weights."
        ),
        "upstream_uvpopler": "https://github.com/MTMurphy77/UVES_popler/tree/v1.00",
        "upstream_revision": "v1.00 tag; full coadd reference commit ce6da538b8ca5fcc1b6f272b606b9e86cb2b05d9",
        "source_upl": str(original_upl.relative_to(ROOT)),
        "n_source_upl_inputs": len(records),
        "epoch_groups": {},
    }

    for cohort, cfg in COHORTS.items():
        upl, manifest = prepare_cohort_inputs(cohort, cfg, upl_lines, records, flux_programmes)
        spectrum, weights, overlap = run_independent_uvpopler(cohort, upl, binary)
        analysis = OUT / cohort / "analysis"
        base.OUT = analysis
        lsf_stats = base.build_native_pixel_forward_model(
            weights, overlap, kernel_files[0]
        )
        lsf_summary = analysis / "native_pixel_forward_coadd_lsf_summary.csv"
        lsf_profiles = analysis / "native_pixel_forward_coadd_velocity_kernels.csv"
        h2_result = fit_independent_h2(cohort, spectrum, lsf_summary, lsf_profiles)

        result["epoch_groups"][cohort] = {
            "input_manifest": manifest,
            "spectrum_fits": str(spectrum.relative_to(ROOT)),
            "order_weight_rows": sum(1 for _ in weights.open(encoding="utf-8")) - 1,
            "native_overlap_rows": sum(1 for _ in overlap.open(encoding="utf-8")) - 1,
            "lsf_reconstruction": lsf_stats,
            "h2_validation": h2_result,
            "cross_epoch_literature_prior_not_used": cfg["cross_epoch_literature_prior"],
            "scientific_boundary": (
                "The split uses independent UVES epoch reductions with independent scaling/clipping, "
                "but it remains same-instrument/same-sightline and retains possible epoch-specific "
                "wavelength drift and ThAr-versus-science slit-illumination systematics."
            ),
        }

        # Remove copied raw extracted inputs from the deliverable to avoid
        # duplicating the ESO archive; all source identifiers remain in the manifest.
        shutil.rmtree(OUT / cohort / "inputs", ignore_errors=True)

    result["status"] = "complete"
    result["overall_interpretation"] = (
        "Treat the two independently reduced epochs as disjoint-exposure cross-validation. "
        "A reproducible empirical-kernel advantage must be present in both epoch groups and "
        "survive one-/two-component model checks and leave-one-line-out sensitivity. "
        "Do not claim a universal non-Gaussian science-object LSF without external illumination "
        "or independent-instrument validation."
    )
    (OUT / "independent_epoch_coadd_lsf_validation_summary.json").write_text(
        json.dumps(result, indent=2, allow_nan=False), encoding="utf-8"
    )
    print(json.dumps({
        "status": result["status"],
        "epoch_groups": {
            key: {
                "n_inputs": value["input_manifest"]["n_upl_inputs"],
                "programme_counts": value["input_manifest"]["programme_input_counts"],
                "valid_lsf_samples": value["lsf_reconstruction"]["reference_wavelength_samples_with_valid_forward_kernel"],
                "n_h2_lines": value["h2_validation"].get("n_valid_h2_lines"),
                "one_component_delta_bic": value["h2_validation"].get("one_component", {}).get("delta_bic_empirical_minus_gaussian"),
                "two_component_delta_bic": value["h2_validation"].get("two_component", {}).get("delta_bic_empirical_minus_gaussian"),
            } for key, value in result["epoch_groups"].items()
        },
    }, indent=2), flush=True)


if __name__ == "__main__":
    main()
