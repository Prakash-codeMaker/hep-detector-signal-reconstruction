# SQUAD DR1 final-coadd resolution analysis (run 80)

## Reproducible source

- Repository: `Prakash-codeMaker/hep-detector-signal-reconstruction`
- Branch: `eso-project-f-uves-lsf`
- Analysis: `scripts/eso_uves_squad_coadd_lsf_analysis.py`
- Workflow: `.github/workflows/eso-project-f-uves-lsf.yml`
- Successful corrected workflow: [run #80](https://github.com/Prakash-codeMaker/hep-detector-signal-reconstruction/actions/runs/49973817618)
- Run ID: `49973817618`
- Source commit: `f0ff5db0700062be77dc8b4e25245e7c2dd4047e`
- Coadd result artifact: `eso-uves-squad-coadd-lsf-analysis` (artifact ID `17080410802`, SHA-256 `6f95c22eaf0e77184d527cef88cb7c251b2da370ec3905c145908297c2c77e67`).

Run #80 re-executed the archive probe, original line-table analysis, coadd analysis, and QC1 matching after correcting the UPL parser to trim leading whitespace before interpreting key/value settings. All five required jobs completed successfully. The separate UVES wavecal PoC and optional audit jobs were skipped by workflow conditions; this does not affect the archived coadd-analysis result.

## Input product and UPL settings

Target coadd: `J003023-181956`.

The final FITS includes `CombinedSpecInfo`, `WavelengthCoverage`, and `ExposureInfo`. Primary-header values include `UP_NEXP=28`, `UP_TEXP=155272.0507 s`, `UP_DISP=1.3 km/s`, and `UP_ZEM=2.55`. The `ExposureInfo` table has 84 extracted-spectrum rows, corresponding to three extracted chip spectra for each of 28 coadded science exposures; it contains 56 unique science archive-file identifiers and 54 unique wavelength-calibration archive-file identifiers.

The corrected parser recovers these values from the associated UPL file:

| Setting | Recorded value |
|---|---:|
| UVES_popler version | 0.72 |
| `Number_of_spectra` | 84 |
| `disp` | 1.300000000000 |
| `zem` | 2.5500000 |
| `combmeth` | 0 |
| `clipsig` | 3.0000 |
| `scalmeth` | 1 |
| `scalclip` | 3.0000 |
| `nscalclip` | 5 |

Numeric method codes are reproduced as recorded; no additional interpretation is assigned to them here.

## Coarse coadd-resolution metadata

The released `CombinedSpecInfo` table has 391 coarse bins on a 1,000 km/s grid. 376 rows have positive wavelength values; 359 bins have nonzero values for both nominal and arc-derived resolving-power fields.

Across the 359 valid bins:

| Statistic | `NomResolPower` | `ArcResolPower` |
|---|---:|---:|
| Median | 55,789.450 | 58,797.182 |
| 16th percentile | 50,571.625 | 54,793.500 |
| 84th percentile | 56,935.860 | 59,598.395 |
| Minimum | 50,571.625 | 54,102.151 |
| Maximum | 59,834.350 | 60,065.313 |

Within the wavelength spans covered by the two November 2011 red-arm `LINE_TABLE` chips:

| Interval | Coarse bins | Median nominal R | Median coarse arc R |
|---|---:|---:|---:|
| L chip, 4624.3154–5597.4756 Å | 57 | 50,571.625 | 59,693.124 |
| U chip, 5673.8365–6605.4174 Å | 46 | 50,571.625 | 55,055.676 |

Interpretation matters: `NomResolPower` is the nominal UVES slit-width/arm/binning estimate. `ArcResolPower` is a median of per-input-arc values for spectra passing the coarse-bin wavelength-coverage test. It is not weighted by the final coadd's pixel contribution. Neither column is the effective coadded LSF.

## Independent exposure-to-LINE_TABLE check

The final coadd's `ExposureInfo.WavcalArcFWHM` gives an exposure-level median ThAr line FWHM in km/s. Its Gaussian-equivalent arc resolving power is (R=c/mathrm{FWHM}), with (c=299792.458 mathrm{km,s^{-1}}). The analysis matched science timestamps to the original SQUAD `WIN2` LINE_TABLE summaries and compared this value with each line table's median R.

For the two 4 November 2011 science exposures, all four red-chip pairs agree within 0.128 ppm:

| Science DP.ID | Chip | ThAr calibration timestamp | LINE_TABLE median R | Coadd arc-FWHM R | Difference |
|---|---:|---|---:|---:|---:|
| `UVES.2011-11-04T00:36:20.079` | L | 02:29:47.258 | 54,605.889618 | 54,605.889617 | -0.000013 ppm |
| `UVES.2011-11-04T00:36:20.079` | U | 02:29:47.258 | 54,171.105947 | 54,171.099015 | -0.127957 ppm |
| `UVES.2011-11-04T02:33:19.646` | L | 04:27:56.490 | 54,375.640172 | 54,375.638049 | -0.039053 ppm |
| `UVES.2011-11-04T02:33:19.646` | U | 04:27:56.490 | 54,158.671690 | 54,158.669823 | -0.034470 ppm |

The science timestamps match the archive line-table summaries within 1 ms. On the U-chip rows, where the line-table header parser did not expose the chip-local arc timestamp, the final FITS `WavcalArchiveFileName` remains the calibration provenance source. The four-way numerical agreement is a strong consistency check between the original archived line tables and the coadd's per-exposure arc-width metadata; it is not an independent measurement of a full coadd kernel.

## Output bundle

The workflow artifact `eso-uves-squad-coadd-lsf-analysis` contains five machine-readable files:

1. `coadd_combined_spec_info.csv` — all 391 coarse-grid rows.
2. `coadd_exposure_arc_resolution.csv` — all 84 per-chip exposure records.
3. `coadd_lsf_analysis_summary.json` — provenance, UPL settings, statistics, and scientific interpretation.
4. `coadd_vs_original_line_table_crosscheck.csv` — exposure-to-LINE_TABLE joins and R comparisons.
5. `coadd_wavelength_coverage.csv` — released wavelength-coverage regions.

The separately packaged ZIP also includes a README, provenance manifest, and SHA-256 checksums. The package SHA-256 is `fa9acf0ab7fb9318278bf8eb7f0ede82b84e3eee5025e9b5f45d6782c97c7259`.

## Scientific boundary and next step

This work recovers wavelength-resolved, per-exposure Gaussian-equivalent arc-line diagnostics and validates the coadd's per-exposure arc-width metadata against the original `WIN2` line tables. It does **not** reconstruct the full non-Gaussian effective LSF of the final coadded spectrum. That requires combining exposure-specific line-spread profiles using the wavelength-dependent weights and transformations actually applied during extraction, resampling, clipping, and coaddition, then validating the resulting kernel against independent unresolved or intrinsically narrow spectral features. The coarse `NomResolPower` and `ArcResolPower` summaries must not be substituted for that kernel.
