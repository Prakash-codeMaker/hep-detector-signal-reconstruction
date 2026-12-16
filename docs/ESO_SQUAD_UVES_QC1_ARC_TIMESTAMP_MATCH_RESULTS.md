# ESO UVES QC1 raw-arc timestamp matching results

## Purpose and scope

The three selected SQUAD Phase-3 products contain 76 raw science exposures. Their ESO CalSelector association records contain 303 arc-lamp association entries, corresponding to 209 unique raw arc DP.IDs after deduplication. The earlier QC1 extraction matched only the 28 science-exposure provenance dates. This follow-up expands the retrieval to the observing dates of the associated raw arcs and compares each archive DP.ID timestamp with QC1 uves_wave timestamps.

This is a stronger association check than matching by calendar date alone. It is **not** a direct DP.ID database join: the selected QC1 fields do not expose the archive raw-arc DP.ID. The result is timestamp-and-detector compatibility evidence, not proof of which processed calibration product was ultimately applied by the science reduction.

## Retrieval and matching procedure

1. Read the 209 unique raw arc DP.IDs from the actual calibration DP.ID basenames recorded in the DataLink access_url values.
2. Parse the UTC timestamp embedded in each UVES.YYYY-MM-DDThh:mm:ss.sss DP.ID.
3. Query the ESO public uves_wave QC1 ASCII endpoint for the arc UTC date and the preceding civil date. The civil_date field is an observing-night label; in the retrieved history it commonly differs by one day from the UTC date represented by mjd_obs.
4. Convert QC1 mjd_obs to UTC and match on the MJD-derived UTC date plus expected detector chip: blue-arm raw arcs to chip B; red-arm raw arcs to chip L or U.
5. Select the nearest timestamp among chip-compatible QC1 rows on that UTC date. Retain its mode, central wavelength, binning, slit width, chip, resolving power, FWHM and source civil-date label in the per-arc CSV.
6. Apply a precision guard before classifying a high-precision coincidence. A QC1 MJD value is considered sufficiently resolved only when its printed decimal precision corresponds to no worse than 0.1 seconds of quantization.

The matching classes are mutually exclusive and are assigned per unique raw arc DP.ID:

| Class | Rule | Interpretation |
|---|---|---|
| timestamp_chip_coincident | Absolute DP.ID–MJD difference ≤0.02 s **and** MJD quantization ≤0.1 s | High-precision timestamp and chip coincidence |
| within_60_seconds_chip_compatible | Same MJD-derived UTC date and expected chip; difference ≤60 s, but fails the high-precision rule | Close temporal candidate; MJD precision may be too coarse for identity |
| within_5_minutes_chip_compatible | Same MJD-derived UTC date and expected chip; difference >60 s and ≤300 s | Proximity match only |
| same_date_chip_compatible_only | Same MJD-derived UTC date and expected chip; difference >300 s | Date/setup context only; not a close timestamp match |

The MJD quantization is important: a value printed to three decimal places represents a step of 86.4 seconds. Such a row cannot establish sub-minute identity even if its rounded timestamp appears nearby.

## Retrieval coverage

| Metric | Result |
|---|---:|
| Unique raw arc DP.IDs | 209 |
| Distinct raw-arc UTC dates | 61 |
| Additional QC1 civil dates queried for arc coverage | 74 |
| Additional QC1 dates with rows | 71 |
| Additional QC1 rows retrieved | 1,225 |
| Unique QC1 rows used by the matcher after deduplication | 1,662 |
| Fetch or parse errors | 0 |

The 1,662 matcher rows combine the earlier science-provenance-date retrieval with the expanded arc-date retrieval, with duplicate QC1 records removed before matching.

## Aggregate matching result

| Match class | Arc IDs | Share of 209 |
|---|---:|---:|
| High-precision timestamp/chip coincidence | 82 | 39.2% |
| Within 60 seconds, chip-compatible | 13 | 6.2% |
| Within 5 minutes, chip-compatible | 70 | 33.5% |
| Same date and chip only (>5 minutes) | 44 | 21.1% |
| **Total** | **209** | **100%** |

The 82 high-precision coincidences have a median absolute time difference of 0.00204 seconds (range 0–0.0046 s). This is a high-precision timestamp/chip coincidence, not a literal DP.ID equality.

The 13 within-60-second matches have a median absolute time difference of 20.338 seconds. They do not meet the high-precision rule, commonly because the QC1 MJD value has coarse decimal precision.

The 70 within-five-minute matches have a median absolute time difference of 199.004 seconds. The 44 date-only matches have a median nearest-row difference of 645.110 seconds (range 327.413–6,194.205 seconds); these should be treated as date/setup context only.

## Results by raw arc category

| Raw arc category | Unique arcs | High-precision coincidence | Within 60 s | Within 5 min | Same date/chip only |
|---|---:|---:|---:|---:|---:|
| ARC_LAMP_BLUE | 53 | 41 | 7 | 0 | 5 |
| ARC_LAMP_RED | 53 | 41 | 6 | 0 | 6 |
| ARC_LAMP_FORM_BLUE | 52 | 0 | 0 | 35 | 17 |
| ARC_LAMP_FORM_RED | 51 | 0 | 0 | 35 | 16 |
| **Total** | **209** | **82** | **13** | **70** | **44** |

The formal-arc categories have QC1 rows that are temporally close at the five-minute level, but their MJD precision does not support the strict sub-0.02-second coincidence class. The ordinary blue/red arc categories contain the 82 high-precision matches. This is an observational matching result; it should not be interpreted as a statement that formal arcs lack a QC1 record or that the closest row is certainly the exact calibration used downstream.

## Instrument-setup caveat

The nearest QC1 row's configuration is retained in arc_qc1_timestamp_matches.csv. The matched rows span different instrument modes, central wavelengths, binning and slit widths. For example, the first 2000-era candidate is DI1 at 3460 Å, 2x2 binning and 1.0 arcsec slit; the high-precision example from 2003 is DI2 at 4370 Å, 1x1 and 1.0 arcsec slit. Consequently, resolving-power and FWHM values across the 209 rows must not be pooled as if they described one common instrumental setup.

A red-arm raw arc is chip-compatible with QC1 chip L or U. The export contains the selected nearest compatible chip row; it does not establish a one-to-one calibration dependency for each chip or identify the complete calibration cascade.

## Scientific interpretation and limits

The 82 high-precision matches strongly support that the corresponding QC1 rows refer to the raw arc observations named by the DP.ID timestamps. They materially improve traceability over a date-only match. The other 83 near-time matches are useful temporal candidates with weaker timestamp resolution, and the remaining 44 are not close-time matches.

These results **do not** produce an empirical effective LSF for the SQUAD science coadds. The earlier CalSelector retrieval returned Raw2Raw associations and no dynamic LINE_TABLE products, so there are still zero wavelength-resolved per-line R points from those science-associated products. QC1 resol_med and fwhm_med are arc-lamp diagnostics; slit illumination, seeing, extraction, wavelength resampling and coaddition can change the effective science-spectrum response. The QC1 summary fields also do not provide the full non-Gaussian line profile.

A defensible science-coadd LSF still requires the exact processed calibration line tables or a reproducible UVES calibration reduction using the relevant raw arcs and required master/reference calibrations, followed by validation against the science extraction and coaddition history.

## Reproduction and outputs

- Repository: Prakash-codeMaker/hep-detector-signal-reconstruction
- Branch: eso-project-f-uves-lsf
- Workflow: .github/workflows/eso-project-f-uves-lsf.yml
- Retrieval: scripts/eso_uves_qc1_arc_date_match.py
- Timestamp matcher: scripts/eso_uves_arc_qc1_timestamp_match.py
- Successful workflow run: https://github.com/Prakash-codeMaker/hep-detector-signal-reconstruction/actions/runs/49803862245

The eso-uves-qc1-date-matched-diagnostics artifact contains:
- qc1_arc_results/arc_qc1_timestamp_match_summary.json: match classes, criteria, category counts and limitations.
- qc1_arc_results/arc_qc1_timestamp_matches.csv: one row per unique raw arc DP.ID, including timestamp difference and the selected QC1 setup/diagnostics.
- qc1_arc_results/uves_qc1_arc_date_match_summary.json: expanded date retrieval coverage and per-query log.
- qc1_arc_results/uves_qc1_arc_date_matched_rows.csv: QC1 records retrieved for the additional arc-related civil dates.
- qc1_arc_results/uves_qc1_arc_date_query_log.csv: query URLs, counts and HTTP/parse outcomes.
- qc1_results/: original science-provenance-date QC1 extraction.

Official context:
- UVES wavelength-calibration QC1 diagnostics: https://www.eso.org/observing/dfo/quality/UVES/qc/wave_qc1.html
- QC1 browser guide: https://www.eso.org/observing/dfo/quality/QC1_database/qc1browser.html
- UVES full-history resolution monitoring: https://www.eso.org/observing/dfo/quality/UVES/reports/FULL/trend_report_ECH_RESOLUTION_FULL.html
- ESO SQUAD Phase-3 release description: https://eso.org/rm/api/v1/public/releaseDescriptions/163
