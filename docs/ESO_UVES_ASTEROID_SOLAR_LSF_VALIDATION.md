# Independent asteroid solar-spectrum LSF validation

**Branch:** `eso-project-uves-asteroid-lsf-validation`  
**Target comparison:** UVES Phase-3 asteroid spectra versus the IAG high-resolution solar flux atlas  
**Latest successful workflow:** [GitHub Actions run 50106334848](https://github.com/Prakash-codeMaker/hep-detector-signal-reconstruction/actions/runs/50106334848)

## Executive result

The first independent science-object width cross-check is complete. Eleven single-night observing blocks were selected from the published asteroid observations: three Ceres blocks from 2010 and eight IRIS/EROS blocks from 2012. The 2006 IRIS observations were excluded because archive slit metadata did not agree with the published slit width; the 2011 Ceres observations were excluded because their Phase-3 OB product spans multiple dates.

The 11 selected OBs provide 22 Phase-3 spectra (11 blue and 11 red), all linked to raw UVES science records by ESO observation-block ID. All 22 spectra were downloaded and inspected.

A global Doppler cross-correlation against the solar atlas was followed by local Gaussian-convolved solar-line fits. The final run accepted **743 line fits across all 22 products**.

| Measurement | Result |
|---|---:|
| Phase-3 spectra | 22 / 22 |
| Accepted solar-line fits | 743 |
| Median science FWHM | **4.901 km/s** |
| Median resolving power | **61,168** |
| Median per-product robust FWHM scatter | **0.212 km/s** |
| Global Doppler shifts | −100.28 to −60.95 km/s |
| Cross-correlation scores | 0.952–0.992 |
| Doppler-search boundary hits | 0 |

The global shift is fitted independently for each product. Per-line residual shifts are constrained to ±8 km/s. The solar FTS reference width is removed in quadrature using an assumed atlas resolving power of 1,000,000.

## Results by arm and setting

| Arm / central wavelength | Products | Median FWHM | Median R | Published R reference |
|---|---:|---:|---:|---:|
| Blue / 390 nm | 11 | 5.150 km/s | 58,214 | 58,852 |
| Red / 564 nm | 9 | 4.705 km/s | 63,714 | Not arm-specific |
| Red / 580 nm | 2 | 4.676 km/s | 64,110 | Not arm-specific |

The blue-arm resolving power is approximately **1.1% below** the median published value for the matched asteroid observations. This is a useful independent consistency check: the solar-template fit recovers the published blue-arm resolution scale without using the quasar H₂ absorption widths.

The red-arm values are reported separately because the published table's resolving-power entry is not treated as a chip-resolved red-arm reference.

## Direct QC1 arc cross-check

The 22 raw science-arm records have 21 unique DataLink-associated `ARC_LAMP` raw arc DP.IDs. Each of the 21 arc IDs has an exact normalized QC1 `arcfile` identity match on the expected detector chip.

The primary comparison further requires matching slit width and central wavelength. This leaves **33 setup-compatible comparisons**:

- 11 blue science exposures against 7 unique blue arc IDs on chip B.
- 11 red science exposures against 8 unique red arc IDs, with separate QC1 chip L and U rows.

| Arm / chip | Median science FWHM | Median QC1-equivalent FWHM | Science / QC1 |
|---|---:|---:|---:|
| Blue / B | 5.150 km/s | 5.053 km/s | **1.015** |
| Red / L | 4.703 km/s | 4.980 km/s | **0.945** |
| Red / U | 4.703 km/s | 5.111 km/s | **0.916** |

Interpretation:

- The blue science width agrees with the setup-matched QC1 arc width to approximately 1.5%.
- The merged red science width is about 5.5% narrower than the QC1 chip-L equivalent and 8.4% narrower than chip-U.
- The red result is not yet a chip-by-chip science comparison: the Phase-3 red spectrum is merged across the two red chips, while QC1 reports them separately.

These are scalar width comparisons. QC1 `resol_med` does not provide the full non-Gaussian arc profile.

## Provenance and selection

- The 11 selected OBs comprise three 2010 Ceres observations and eight 2012 IRIS/EROS observations.
- The selected raw science records have 0.8-arcsec slit metadata.
- The blue central wavelength is 390 nm; red settings are 564 or 580 nm.
- The Phase-3 `obs_id` values join to the raw archive `ob_id` values.
- DataLink reports `Raw2Raw` association mode. This establishes archive association, but does not by itself prove which processed calibration product the historical pipeline ultimately consumed.
- QC1 exactness refers to the raw arc DP.ID matching the QC1 `arcfile` field and expected chip; it is not a claim that QC1 contains the full line profile.

## Solar reference and fitting method

The originally cited historical Kurucz 2005 download URL was unavailable during this run. The analysis therefore uses the public **IAG Solar Flux Atlas** by Reiners et al. (2016), with resolving power approximately 1,000,000. It is a disk-integrated solar flux reference, appropriate for asteroid-reflected sunlight.

The fitting sequence is:

1. Read the Phase-3 WAVE, FLUX and ERR arrays.
2. Cross-correlate the full spectrum against the solar atlas to determine its global Doppler shift.
3. Select isolated solar absorption features outside conservative telluric masks.
4. Fit each local line with the solar template convolved by a Gaussian kernel, with local continuum and line-depth nuisance parameters.
5. Correct the fitted width for the high-resolution atlas FTS width.
6. Retain only line fits passing residual-shift, depth-scale, reduced-χ² and uncertainty checks.

References:

- Rahmani et al. (2013), [MNRAS 435, 861](https://doi.org/10.1093/mnras/stt1356).
- Reiners et al. (2016), [IAG Solar Flux Atlas data and documentation](https://www.astro.physik.uni-goettingen.de/research/flux_atlas/).
- [ESO UVES wavelength-calibration QC1 diagnostics](https://www.eso.org/observing/dfo/quality/UVES/qc/wave_qc1.html).

## Scientific limits

1. These are independent science-target observations, not an independent instrument or an entirely independent observing programme. Some observations belong to programme 185.A-0745, which also contributes to the quasar dataset.
2. Phase-3 spectra are already pipeline-extracted and resampled. Their measured width is the effective response of those released products, not a reconstruction from the original unmerged detector pixels.
3. The red product combines two detector chips; chip-specific solar-line fits are still needed before interpreting the L/U QC1 difference physically.
4. Residual telluric absorption, wavelength-frame conventions, asteroid radial velocity, and the solar atlas's own FTS profile remain possible systematics. The global Doppler shifts are well constrained, but they do not remove telluric systematics.
5. This run tests Gaussian-equivalent widths. It does **not yet** establish whether an empirical non-Gaussian science LSF outperforms a same-FWHM Gaussian on held-out asteroid solar lines.
6. The 6.368 km/s median from the earlier quasar-coadd ThAr forward model is not directly interchangeable with these asteroid Phase-3 widths: the asteroid observations have different exposure weights, red settings and reduction history. The setup-matched asteroid QC1 comparison is the more appropriate arc-width check for this dataset.

## Next validation stage

The next scientific test is a held-out comparison of:
- a same-FWHM Gaussian kernel; and
- a non-parametric empirical kernel inferred from the solar-line residuals (and, where available, compared with the archived ThAr kernel shape).

Train/test line splits must be wavelength-stratified, and the red chip regions must be treated separately. The result should report held-out Δχ² / ΔBIC, kernel moments, wing area, and stability under line removal. Until that is done, the defensible conclusion is **width-level cross-validation passed, non-Gaussian science-LSF validation still open**.
