# ESO UVES SQUAD absorber reconstruction — validation record

## Project goal

Develop and test a reproducible pipeline for measuring C IV and Mg II absorption doublets in high-resolution quasar spectra from ESO UVES SQUAD DR1. The current work covers spectrum preparation, direct equivalent-width measurement, joint Voigt profile fitting, synthetic injection/recovery, independent fitter comparison, empirical non-catalogue window scans and exploratory noise-covariance diagnostics.

## Data and scope

The principal data source is the public ESO Phase-3 UVES SQUAD DR1 archive. Six combined spectra were used in the multi-sightline experiments, covering seven published DLA systems. The tests are targeted at known catalogue redshifts; they do not constitute a blind survey search or a population-complete sample.

The main spectrum-provenance check verified that the Phase-3 FLUX/ERR arrays match the SQUAD ancillary UP_ARR01/UP_ARR02 arrays exactly for J003023-181956. This check was done with Astropy, independently of the custom FITS parsing used during early exploration.

## Validation results

### 1. Known-truth injection and recovery

Six synthetic C IV and Mg II systems were inserted into three real normalized SQUAD spectra. The injected profiles used one- and two-component systems with known column densities, widths and velocities. The injection resolution differed from the fitting resolution by 5–10%, and small continuum offsets/slopes were applied. Each injection was paired with a fit to the unmodified spectrum at the same redshift.

Results:
- Correct component count in 6/6 cases.
- Median absolute total log-column error: 0.00082 dex.
- Maximum absolute total log-column error: 0.00585 dex.
- Median absolute column-weighted centroid-velocity error: 0.070 km/s.

This is an internal consistency test because the synthetic lines and custom fitter share the same Voigt profile family and atomic constants. It is not independent evidence that all real systems will be recovered with this accuracy.

Workflow: https://github.com/Prakash-codeMaker/hep-detector-signal-reconstruction/actions/runs/49754789375

### 2. Independent C IV implementation cross-check

The three C IV injections were independently fitted with VoigtFit 3.24 using its own parameterization and line list. All three fits converged:
- Median absolute total log-column error: 0.00299 dex.
- Maximum absolute total log-column error: 0.00723 dex.
- Median absolute centroid-velocity error: 0.98 km/s.

VoigtFit's C IV rest wavelengths differ slightly from those used to construct the injections. The per-line wavelength offsets correspond to approximately +1.53 km/s and -0.39 km/s, so the velocity discrepancy must not be interpreted as a pure optimizer error. This independent run validates C IV only; it does not independently validate Mg II.

Workflow: https://github.com/Prakash-codeMaker/hep-detector-signal-reconstruction/actions/runs/49755985747

### 3. Empirical non-catalogue doublet-window scan

A deterministic redshift-grid scan tested 372 C IV and 2,357 Mg II non-catalogue windows across the six spectra, masking the published DLA redshifts by ±1,000 km/s.

The median positive-combined diagonal-error EW significance was 5.26 for C IV and 11.15 for Mg II. Many windows also had doublet ratios in a broad plausible range. This is not a false-positive rate: the windows may contain unlisted absorbers, blends, telluric/sky residuals or continuum structure, and adjacent grid trials are not independent. The scan shows that a simple EW significance threshold is not a safe standalone detection rule for these spectra.

Workflow: https://github.com/Prakash-codeMaker/hep-detector-signal-reconstruction/actions/runs/49756487385

### 4. Exploratory banded covariance propagation

A short-lag residual covariance approximation was estimated from continuum-like spectral blocks and propagated to the 28 direct EW measurements across seven systems. With an 800-pixel block and lag shrinkage 0.8, the median banded/diagonal EW error ratio was about 1.64.

A nine-setting sensitivity test varied block sizes (400, 800, 1,200 pixels) and lag-shrinkage bases (0.6, 0.8, 1.0). The median error-inflation factor ranged from 1.38 to 2.11. Block size had a smaller effect than lag shrinkage. Thus the direction of the effect is consistent with diagonal errors understating integrated-EW uncertainty, but the exact correction is not calibrated and must not be quoted as a final uncertainty multiplier.

Workflows:
- https://github.com/Prakash-codeMaker/hep-detector-signal-reconstruction/actions/runs/49757051778
- https://github.com/Prakash-codeMaker/hep-detector-signal-reconstruction/actions/runs/49757489934

### 5. Multi-sightline real-absorber fits

Direct equivalent widths were measured for seven published systems across six SQUAD sightlines. Several real-system Voigt fits retained substantial structured residuals or selected the maximum tested component count. Those component columns remain exploratory; they are not presented as validated physical measurements.

Workflow: https://github.com/Prakash-codeMaker/hep-detector-signal-reconstruction/actions/runs/49752302732

## Current interpretation

The data-provenance checks, direct EW measurements, CI workflows, synthetic recovery tests and independent C IV package comparison are reproducible. The real-absorber profile modelling is not yet sufficiently validated for precision physical column-density claims or blind absorber-catalogue production.

## Remaining work before scientific claims

1. Empirically characterize the wavelength-dependent UVES line-spread function from appropriate calibration products.
2. Replace the heuristic covariance approximation with a validated covariance model or demonstrate its calibration on independent noise/calibration data.
3. Expand the injection grid over signal strength, S/N, component separation and realistic contamination, and visually vet each injection window.
4. Establish a properly defined null/completeness sample with expert line/telluric review; non-catalogue windows are not automatically line-free.
5. Benchmark real-system recovery against published metal-line measurements, not only DLA redshifts and H I columns.
6. Obtain review from an astronomer familiar with high-resolution quasar absorption-line analysis before making publication-grade claims.

## Reproducibility

All experiments are in isolated branches and GitHub Actions workflows. The default branch was not modified by these validation experiments.

- Injection source branch: https://github.com/Prakash-codeMaker/hep-detector-signal-reconstruction/tree/eso-project-f-injection-recovery
- Independent VoigtFit source branch: https://github.com/Prakash-codeMaker/hep-detector-signal-reconstruction/tree/eso-project-f-independent-voigtfit
- Empirical null scan source branch: https://github.com/Prakash-codeMaker/hep-detector-signal-reconstruction/tree/eso-project-f-null-ensemble
- Banded covariance and sensitivity source branch: https://github.com/Prakash-codeMaker/hep-detector-signal-reconstruction/tree/eso-project-f-banded-covariance

This document intentionally distinguishes algorithmic self-consistency from independent astrophysical validation.
