# ESO UVES SQUAD injection-grid protocol

## Question

How does the tied-doublet Voigt fitting workflow behave when the injected absorption strength, Doppler width, and component separation vary, while the background retains residual structure from real UVES SQUAD spectra?

## Design

The deterministic grid uses the same three SQUAD sightlines as the earlier six-injection test. Both C IV and Mg II are evaluated in one automatically selected continuum-like window per sightline. Each target/ion pair receives one fit to the unmodified spectrum and six injected profiles, for 36 injection cases plus six real-spectrum controls.

| Scenario | Components | C IV input | Mg II input | Width | Component velocities |
|---|---:|---:|---:|---:|---:|
| weak_single | 1 | log N = 12.80 | log N = 12.50 | b = 12 km/s | 0 km/s |
| nominal_single | 1 | log N = 13.50 | log N = 13.20 | b = 20 km/s | 0 km/s |
| strong_single | 1 | log N = 14.20 | log N = 13.90 | b = 30 km/s | 0 km/s |
| narrow_single | 1 | log N = 13.50 | log N = 13.20 | b = 8 km/s | 0 km/s |
| close_pair | 2 | log N = 13.20 each | log N = 12.90 each | b = 12 km/s | -15, +15 km/s |
| resolved_pair | 2 | log N = 13.40 each | log N = 13.10 each | b = 18 km/s | -50, +50 km/s |

The injection continues to use each sightline's existing 5–10% resolving-power offset and small continuum offset/slope perturbation. Synthetic profiles are inserted into the observed normalized-flux array, preserving the original background residuals.

## Reported diagnostics

For each case the workflow records:
- selected component count and whether it matches the injected count;
- true and recovered total log column density and their difference;
- component-wise log-column, Doppler-width, and velocity errors when component counts agree;
- recovered versus injected component separation for two-component cases;
- reduced chi-square, the corresponding unmodified-spectrum control fit, and the automatically selected window score.

The workflow also reports results grouped by ion and scenario. The 0.3 dex total-column tolerance is a descriptive benchmark threshold, not an established scientific acceptance criterion.

## Interpretation limits

This is still an algorithmic stress test, not an independent astrophysical validation:
1. Injection and fitting use the same Voigt profile family and atomic constants.
2. Only three sightlines and six automatically selected spectral windows are included.
3. Automatically selected continuum-like windows are not certified line-free and require visual inspection.
4. The injection uses a Gaussian LSF with an imposed mismatch from nominal resolving power, not an empirically measured wavelength-dependent UVES LSF.
5. The fitter uses diagonal pixel errors; the existing exploratory covariance estimate is not a calibrated covariance model.
6. Six unmodified-spectrum controls are insufficient to estimate a false-positive rate.
7. Component decompositions can be non-unique; component-count recovery alone does not demonstrate physical uniqueness.

The grid cannot be described as a blind-search completeness curve, purity estimate, or publication-grade validation dataset.

## Reproduction

Source: `scripts/eso_injection_grid.py`

Workflow: `.github/workflows/eso-project-f-injection-grid.yml`

Branch: `eso-project-f-injection-grid`

The workflow uploads the JSON and CSV summaries, the input spectra and the per-fit diagnostics as a GitHub Actions artifact.
