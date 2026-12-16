# ESO UVES QC1 date-matched resolution results

## Purpose

The dynamic \`LINE_TABLE\` products needed for a direct per-line instrumental-width reconstruction were not returned by the CalSelector Raw2Master route for the SQUAD spectra. As a separate diagnostic, this experiment queried ESO's public \`uves_wave\` QC1 table on every calendar date appearing in the 76 raw science-exposure provenance identifiers of the three selected SQUAD Phase-3 products.

The QC1 records describe UVES arc-lamp wavelength-calibration measurements. They are matched by calendar date, not by exact raw calibration DP.ID. They are contextual calibration diagnostics and must not be presented as the exact line-spread function of an individual science exposure or the resampled/coadded SQUAD spectrum.

## Reproducible retrieval

The script derives the observation dates from the Phase-3 FITS \`PROVn\` keywords or \`PHASE3PROVENANCE\` extension, then requests one day at a time from the ESO QC1 ASCII browser.

- Source: \`scripts/eso_uves_qc1_date_match.py\`
- Workflow: \`.github/workflows/eso-project-f-uves-lsf.yml\` (job \`qc1-date-match\`)
- Branch: \`eso-project-f-uves-lsf\`
- Successful expanded arc timestamp workflow: https://github.com/Prakash-codeMaker/hep-detector-signal-reconstruction/actions/runs/49803862245

For each requested day, the query selects \`mjd_obs\`, \`civil_date\`, \`resol_med\`, \`resol_rms\`, \`fwhm_med\`, \`nlin_sol\`, \`lambda_central\`, \`ins_mode\`, \`chip\`, \`bin\`, and \`slit_width\`. The original query URL for every date is retained in \`uves_qc1_query_log.csv\`.

## Aggregate result

| Metric | Result |
|---|---:|
| SQUAD Phase-3 spectra | 3 |
| Raw science exposures from provenance | 76 |
| Distinct provenance dates | 28 |
| QC1 dates queried | 28 |
| Dates with at least one QC1 row | 26 |
| Date-matched QC1 rows | 438 |
| HTTP or parse errors | 0 |

The two dates without returned QC1 records were retained as empty-query dates; they were not imputed or filled from neighboring observations.

### Per-SQUAD-product coverage

| SQUAD target | Provenance dates | Dates with QC1 rows | QC1 rows |
|---|---:|---:|---:|
| J000149-015939 | 4 | 3 | 17 |
| J003023-181956 | 22 | 21 | 398 |
| J010516-184642 | 2 | 2 | 23 |

## Standard QC reference configurations

The UVES full-history report describes three standard wavelength-calibration health-check settings: blue 437 nm, red lower chip at 580 nm, and red upper chip at 580 nm. The exact reference settings in these retrieved records are:
- Blue: 4370 Å, \`BLU\`, chip B, 1x1 binning, 0.4 arcsec slit.
- Red lower: 5800 Å, \`RED\`, chip L, 1x1 binning, 0.3 arcsec slit.
- Red upper: 5800 Å, \`RED\`, chip U, 1x1 binning, 0.3 arcsec slit.

The date-matched sample contains the following summary for these configurations:

| QC1 configuration | Rows | Dates | Median R | Min–max R | Median FWHM (pixels) |
|---|---:|---:|---:|---:|---:|
| Blue 4370 Å, chip B | 31 | 24 | 80,334 | 60,351–88,082 | 2.452 |
| Red 5800 Å, chip L | 32 | 24 | 111,761 | 70,447–120,501 | 2.234 |
| Red 5800 Å, chip U | 32 | 24 | 101,026 | 48,557–114,501 | 2.427 |

These are medians over the date-matched QC1 rows for each exact setup; they are not medians over a common science spectrum or a common epoch. The wide ranges include multiple QC records on a date, including low-resolution or unusual rows on some dates. The original row-level table must be checked before interpreting any particular outlier.

## Selected date-by-date reference rows

For compact comparison, the table below lists the standard BLUE 4370/B and RED 5800/L,U configurations when present on the same provenance dates. Each cell is \`resol_med (FWHM pixels)\`.

| Date | BLUE 4370 B | RED 5800 L | RED 5800 U |
|---|---:|---:|---:|
| 2000-10-20 | 43,556 (2.1) | 42,995 (2.8) | 42,707 (2.8) |
| 2000-10-21 | 43,195 (2.1) | 43,186 (2.8) | 42,632 (2.8) |
| 2001-10-01 | 87,317 (2.00) | 113,731 (1.89) | 91,230 (2.48) |
| 2001-10-17 | 86,925 (2.01) | 114,403 (1.91) | 91,811 (2.49) |
| 2003-11-02 | 87,261 (1.986) | 115,976 (1.867) | 94,158 (2.409) |
| 2004-09-17 | 87,865 (1.967) | 114,049 (1.898) | 93,606 (2.406) |
| 2004-10-09 | 87,973 (1.984) | 114,101 (1.917) | 93,259 (2.433) |
| 2010-07-13 | 87,108 (2.240) | 118,519 (2.096) | 114,501 (2.146) |
| 2010-08-09 | 83,851 (2.371) | 111,466 (2.238) | 109,153 (2.266) |
| 2010-10-05 | 84,033 (2.377) | 114,373 (2.174) | 108,284 (2.288) |
| 2011-10-31 | 78,007 (2.537) | 105,805 (2.376) | 105,426 (2.336) |
| 2011-11-03 | 78,471 (2.530) | 106,037 (2.370) | 105,404 (2.329) |
| 2012-07-16 | 80,684 (2.430) | 108,761 (2.281) | 99,293 (2.515) |
| 2012-07-25 | 79,421 (2.452) | 108,979 (2.294) | 100,606 (2.492) |
| 2012-08-14 | 79,318 (2.458) | 116,041 (2.130) | 102,037 (2.462) |
| 2012-08-22 | 78,490 (2.487) | 116,449 (2.121) | 102,082 (2.461) |

The 2000-10-20/21 rows are not the same setup as the later health-check reference configurations: those rows are DI1/DI2 observations with 2x2 binning and a 1.0 arcsec slit. This is an important example of why the setup columns must remain attached to every resolution statistic.

## Interpretation

The date-matched QC1 results establish that:
1. UVES arc-lamp resolving-power and FWHM diagnostics are available for most dates represented in the SQUAD provenance.
2. The measured values vary by central wavelength, arm/chip, mode, slit width, and binning. A single scalar nominal resolving power cannot represent all these records.
3. The standard reference configurations show time variation across the 2001–2012 period.
4. QC1 table values are instrumental calibration diagnostics. The \`uves_wave\` table is not the exact calibration provenance chain for every science exposure; date coincidence is not calibration identity.

They do **not** establish an empirical \(R(\lambda)\) function for the six science/coadd products, nor do they supply the full line profile, non-Gaussian wings, asymmetric kernel, or effective LSF after SQUAD extraction and coaddition. ESO's SQUAD release documentation cautions that arc-derived resolving power is a lower-limit proxy for the science spectrum because slit illumination and seeing affect the effective science resolution. Therefore the QC1 values are a useful external calibration cross-check and configuration-history diagnostic, not a replacement for the missing science-associated \`LINE_TABLE\` or an independently measured effective science LSF.

## Follow-up: provenance-linked raw-arc timestamp matching

The initial 28-date extraction above is retained as a science-provenance-date diagnostic. A subsequent run expanded the QC1 query to civil dates adjacent to the UTC dates of the 209 raw arc DP.IDs in the CalSelector associations. This uncovered an important date-label detail: QC1 civil_date commonly falls one day before the UTC date derived from mjd_obs. Therefore, the raw-arc matcher uses the MJD timestamp and expected detector chip rather than civil_date equality.

The follow-up retrieved 1,225 additional QC1 rows from 74 civil-date queries (71 returned rows; no fetch or parse errors) and used 1,662 unique QC1 rows after deduplication. Of the 209 raw arc IDs, 82 meet a high-precision timestamp/chip criterion (time difference <=0.02 seconds and QC1 MJD quantization <=0.1 seconds), 13 are within 60 seconds but do not meet the precision criterion, 70 are within five minutes, and 44 are same-date/chip matches only. These are timestamp evidence classes, not direct archive DP.ID joins: the selected QC1 fields do not expose the DP.ID.

Full criteria, category breakdowns, per-arc rows, instrument configurations and limitations are in [ESO_SQUAD_UVES_QC1_ARC_TIMESTAMP_MATCH_RESULTS.md](ESO_SQUAD_UVES_QC1_ARC_TIMESTAMP_MATCH_RESULTS.md). The result improves traceability to the raw arc observation times, but it still does not establish the exact processed calibration product used in the science reduction or measure the final SQUAD coadd LSF.

## Outputs

The workflow artifact \`eso-uves-qc1-date-matched-diagnostics\` contains:
- \`uves_qc1_date_matched_summary.json\`: provenance-date coverage, per-target and per-setup summaries, limitations.
- \`uves_qc1_date_matched_rows.csv\`: all 438 QC1 calibration records with setup metadata and exact source query URLs.
- \`uves_qc1_setup_summary.csv\`: medians, min/max, FWHM and counts by exact setup.
- \`uves_qc1_query_log.csv\`: one original query URL and response status for every provenance date.

Official references:
- UVES wavelength calibration and resolution QC: https://www.eso.org/observing/dfo/quality/UVES/qc/wave_qc1.html
- UVES full-history resolution monitoring report: https://www.eso.org/observing/dfo/quality/UVES/reports/FULL/trend_report_ECH_RESOLUTION_FULL.html
- QC1 browser guide: https://www.eso.org/observing/dfo/quality/QC1_database/qc1browser.html
- ESO archive programmatic access and DataLink: https://archive.eso.org/cms/eso-data/programmatic-access.html
- ESO SQUAD Phase-3 release description: https://eso.org/rm/api/v1/public/releaseDescriptions/163
