# ESO UVES calibration-derived line-width audit

## Motivation

The current Voigt fitter starts from a scalar resolving power. A wavelength-dependent calibration curve is preferable. ESO's UVES calibration pipeline provides `LINE_TABLE` products with fitted lamp-line positions, widths and local wavelength dispersion.

The proxy calculated by this audit is:

[
mathrm{FWHM}_{AA}(lambda)=2.354820045,XWidth(lambda),Pixel(lambda),
qquad
R(lambda)=rac{lambda}{mathrm{FWHM}_{AA}(lambda)}.
]

The velocity width is (c,mathrm{FWHM}_{AA}/lambda).

## Calibration matching

The workflow queries ESO's public TAP observation table for raw UVES science exposures matching each of the three SQUAD targets, then requests the ESO CalSelector `raw2master` association for each candidate. It inventories calibration categories, downloads matching `LINE_TABLE` products, and records the raw science DP ID and calibration provenance.

## Quality checks

Only rows with finite positive `XWidth`, `WaveC` and `Pixel` are retained. Where present, the code also requires `Select > 0` and `NLinSol > 0`. It writes individual lamp-line widths and a robust median trend in 300-Å bins.

Before using the curve in science fits:
1. Confirm CalSelector's completeness/certification flags and match status.
2. Check the detector arm/chip, wavelength setting, binning, slit width and calibration date against the contributing science exposure.
3. Confirm that the selected line-table extension corresponds to the object extraction window; ESO documentation specifies WIN2 for optimal extraction.
4. Confirm wavelength coverage over the C IV and Mg II regions actually used in the science fit.
5. Compare derived widths with ESO QC resolving-power/FWHM trends.
6. Inspect raw ThAr line profiles to measure non-Gaussian wings, asymmetry, blends and pixel-sampling effects before claiming a complete empirical LSF kernel.

## Scope limitation

This workflow initially measures a wavelength-dependent Gaussian-core width proxy from pipeline-fitted lamp-line widths. It does not yet recover a non-Gaussian LSF kernel from raw arc frames. The SQUAD coadds may combine multiple exposures or setups; one matched calibration must not be assumed to represent all contributing exposures.

## Sources

- ESO UVES calibration recipes: https://www.eso.org/observing/dfo/quality/UVES/pipeline/recipe_calib.html
- ESO UVES calibration products: https://www.eso.org/observing/dfo/quality/UVES/pipeline/pipe_calib.html
- ESO UVES product categories: https://www.eso.org/observing/dfo/quality/UVES/pipeline/product_codes.html
- ESO CalSelector: https://www.eso.org/cms/application_support/calselectorInfo.html
- ESO UVES Pipeline User Manual (Issue 6.6.1): https://ftp.eso.org/pub/dfs/pipelines/instruments/uves/uves-pipeline-manual-6.6.1.pdf

## Reproduction

- Script: `scripts/eso_uves_lsf_calibration.py`
- Workflow: `.github/workflows/eso-project-f-uves-lsf-calibration.yml`
- Branch: `eso-project-f-uves-lsf-calibration`

Workflow artifacts are retained for 14 days.
