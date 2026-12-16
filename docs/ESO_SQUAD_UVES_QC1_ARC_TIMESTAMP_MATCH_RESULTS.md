# ESO UVES QC1 raw-arc timestamp matching results

## Purpose and scope

The three selected SQUAD Phase-3 products contain 76 raw science exposures. Their ESO CalSelector association records contain 303 arc-lamp association entries, corresponding to 209 unique raw arc DP.IDs after deduplication. The earlier QC1 extraction matched only the 28 science-exposure provenance dates. This follow-up expands the retrieval to the observing dates of the associated raw arcs and compares each archive DP.ID timestamp with QC1 uves_wave timestamps.

The QC1 export does not expose a separate DP.ID column, but many rows populate `arcfile`. The matcher normalizes that filename (removing a trailing `.fits` or `.fits.fz`) and joins it directly to the archive DP.ID, while checking the expected detector chip. For rows without a compatible populated `arcfile` match, it falls back to MJD-derived UTC date, expected chip and nearest timestamp. These two evidence types are reported separately. Neither alone proves which processed calibration product was ultimately applied by the science reduction.

## Retrieval and matching procedure

1. Read the 209 unique raw arc DP.IDs from the actual calibration DP.ID basenames recorded in the DataLink access_url values.
2. Parse the UTC timestamp embedded in each UVES.YYYY-MM-DDThh:mm:ss.sss DP.ID.
3. Query the ESO public uves_wave QC1 ASCII endpoint for the arc UTC date and the preceding civil date. The civil_date field is an observing-night label; in the retrieved history it commonly differs by one day from the UTC date represented by mjd_obs.
4. First normalize populated QC1 `arcfile` basenames and join them directly to raw archive DP.IDs. Require chip B for blue arcs, or chip L/U for red arcs. This identifies direct QC1 file-identity matches.
5. For the remaining raw arcs, convert QC1 `mjd_obs` to UTC and match on the MJD-derived UTC date plus expected detector chip. Select the nearest chip-compatible QC1 timestamp on that UTC date, retaining mode, central wavelength, binning, slit width, chip, resolving power, FWHM and source civil-date label.
6. Apply a precision guard to timestamp fallbacks. A QC1 MJD value is considered sufficiently resolved only when its printed decimal precision corresponds to no worse than 0.1 seconds of quantization.

The timestamp match classes below apply to the 127 raw arcs remaining after the direct `arcfile` join. They are mutually exclusive and assigned per unique fallback arc DP.ID. The matcher separates timestamp proximity from the reporting precision of the MJD value:

| Class | Rule | Interpretation |
|---|---|---|
| `timestamp_chip_coincident` | Absolute DP.ID–MJD difference ≤0.02 s and MJD quantization ≤0.1 s | High-precision timestamp/chip coincidence |
| `precision_resolved_within_5_minutes_chip_compatible` | Difference >0.02 s and ≤300 s, with MJD quantization ≤0.1 s | Time-resolved proximity candidate, not an identity match |
| `coarse_mjd_nominal_under_60_seconds_chip_compatible` | Printed-MJD central-value difference ≤60 s, but quantization >0.1 s | Nominally close; not sub-minute-resolved |
| `coarse_mjd_nominal_within_5_minutes_chip_compatible` | Printed-MJD central-value difference ≤300 s, but quantization >0.1 s | Nominal proximity only; time bin is too coarse for a precise five-minute claim |
| `same_date_chip_compatible_only` | Same MJD-derived UTC date and expected chip, but reported difference >300 s | Date/setup context only |
| `same_date_but_no_expected_chip` / `no_qc1_row_on_arc_utc_date` | No expected-chip row / no date row | No compatible QC1 row |

No fallback row in this run met the `timestamp_chip_coincident` rule; the 82 sub-millisecond-scale cases were resolved by the prior direct `arcfile` join. The MJD quantization is inferred from the decimal places in the returned value, not from a formal QC1 uncertainty. A value printed to three decimal places has an 86.4-second step; a rounded central-value gap below 60 seconds therefore does **not** establish a sub-minute match.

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

| Evidence class | Arc IDs | Share of 209 |
|---|---:|---:|
| Exact normalized QC1 `arcfile` join + expected chip | 82 | 39.2% |
| Timestamp-resolved fallback candidate ≤5 min | 57 | 27.3% |
| Coarse-MJD nominal difference ≤60 s | 13 | 6.2% |
| Coarse-MJD nominal difference ≤5 min | 13 | 6.2% |
| Same UTC date and expected chip only (>5 min) | 44 | 21.1% |
| **Total** | **209** | **100%** |

The 82 direct joins comprise 41 blue-arm arcs on chip B and 41 red-arm arcs with separate L and U QC1 rows (123 chip rows total). Their absolute QC1 MJD offsets have a median of **0.00208 seconds** (range 0–0.0046 s). The QC1 `arcfile` basename matches the raw archive DP.ID after suffix normalization; these are direct file-identity matches, not nearest-time guesses.

A further 57 rows have a reported difference between 0.02 and 300 seconds with MJD quantization ≤0.1 seconds (median difference **199.63 s**, range 64.57–237.61 s). These are time-resolved proximity candidates, not exact calibration-ID joins.

The 13 nominally-under-60-second rows all have an 86.4-second MJD quantization step, so the printed central-value differences (6.21–40.23 s) are not sub-minute-resolved. A further 13 nominally-under-five-minute rows have 86.4-second quantization for 12 records and 864 seconds for one record; these are also coarse proximity indicators only. The remaining 44 date/chip-only matches have a median nearest-row difference of 645.110 seconds (range 327.413–6,194.205 s).

## Results by raw arc category

| Raw arc category | Unique arcs | High-precision coincidence | Time-resolved ≤5 min | Coarse nominal <60 s | Coarse nominal ≤5 min | Same date/chip only |
|---|---:|---:|---:|---:|---:|---:|
| ARC_LAMP_BLUE | 53 | 41 | 0 | 7 | 0 | 5 |
| ARC_LAMP_RED | 53 | 41 | 0 | 6 | 0 | 6 |
| ARC_LAMP_FORM_BLUE | 52 | 0 | 29 | 0 | 6 | 17 |
| ARC_LAMP_FORM_RED | 51 | 0 | 28 | 0 | 7 | 16 |
| **Total** | **209** | **82** | **57** | **13** | **13** | **44** |

The ordinary `ARC_LAMP_BLUE/RED` categories contain all 82 exact normalized `arcfile` joins. The `ARC_LAMP_FORM_*` categories contribute 57 time-resolved proximity candidates and 13 coarse-MJD nominal matches; the MJD decimal precision for the latter does not support precise sub-five-minute claims. This remains an observational timestamp/chip result, not a statement that a formal arc lacks a QC1 record or that the nearest row is certainly the exact processed calibration used downstream.

## Instrument-setup caveat

The nearest QC1 row's configuration is retained in arc_qc1_timestamp_matches.csv. The matched rows span different instrument modes, central wavelengths, binning and slit widths. For example, the first 2000-era candidate is DI1 at 3460 Å, 2x2 binning and 1.0 arcsec slit; the high-precision example from 2003 is DI2 at 4370 Å, 1x1 and 1.0 arcsec slit. Consequently, resolving-power and FWHM values across the 209 rows must not be pooled as if they described one common instrumental setup.

A red-arm raw arc is chip-compatible with QC1 chip L or U. The export contains the selected nearest compatible chip row; it does not establish a one-to-one calibration dependency for each chip or identify the complete calibration cascade.

## Scientific interpretation and limits

The 82 exact normalized `arcfile` joins identify QC1 rows for those raw arc DP.IDs and pass the expected-chip check. They materially improve traceability over date-only matching, but do not show that the science reduction consumed those same QC1 products. The 57 additional precision-resolved proximity matches are weaker temporal candidates; the 26 coarse-MJD nominal cases must not be described as accurately resolved sub-minute/five-minute matches; the remaining 44 are date/setup context only.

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
