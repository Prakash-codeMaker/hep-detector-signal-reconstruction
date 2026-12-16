# ESO UVES SQUAD provenance-linked LSF calibration

## Motivation

The SQUAD fitting prototype currently approximates the UVES line-spread function (LSF) with a Gaussian derived from a single nominal resolving-power value. This experiment traces the Phase-3 coadds back to their contributing raw science exposures, retrieves their associated UVES calibration records, and investigates whether line-by-line arc-lamp widths can support a wavelength-dependent instrumental-resolution model.

ESO's UVES calibration documentation describes the dynamic \`LINE_TABLE\` product produced by \`uves_cal_wavecal\`. The line table has three extraction-window extensions (\`WIN1\`, \`WIN2\`, \`WIN3\`); the optimum-extraction path uses \`WIN2\`. The line-table measurements include line wavelength (\`WaveC\`), fitted Gaussian sigma (\`XWidth\`, detector pixels), local dispersion (\`Pixel\`, Å/pixel), an identification flag (\`Select\`), and an accepted-fit flag (\`NLinSol\`). The parser prioritizes \`NLinSol=1\` for the resolution sample; it falls back to \`Select=1\` only when \`NLinSol\` is absent. A Gaussian-equivalent resolving power can be estimated from

\[
  \mathrm{FWHM}_{\mathring{A}} =
  2\sqrt{2\ln 2}\; \mathrm{XWidth}\;|\mathrm{Pixel}|,
  \qquad
  R(\lambda) = \frac{\mathrm{WaveC}}{\mathrm{FWHM}_{\mathring{A}}}.
\]

This is a per-arc-line width diagnostic, not a full non-Gaussian LSF kernel.

## Data flow

1. Download each selected SQUAD Phase-3 FITS product.
2. Read raw exposure identifiers from the Phase-3 \`PROVn\` keywords or \`PHASE3PROVENANCE\` extension.
3. For every unique raw science DP.ID, request the ESO CalSelector \`calSelector_raw2master\` DataLink association.
4. Record the service's reported mode, certification/completeness flags, calibration categories, raw arc exposure identifiers, and any association errors.
5. Download associated \`LINE_TABLE\` products when the service provides them; inspect their HDUs, table columns, and QC header keywords.
6. Derive wavelength-resolved Gaussian-equivalent resolving-power points only when line-table columns support a physically defined conversion. Do not fabricate a curve from a single scalar QC value.
7. Export JSON/CSV inventories for review and subsequent empirical LSF modelling.

### DataLink identifier semantics

In ESO DataLink calibration rows, the \`ID\` field remains the parent science dataset identifier. The actual calibration product DP.ID is encoded in the basename of that row's \`access_url\`. The inventory script uses the access URL to recover the true raw arc identifier. The earlier inventory revision repeated the parent science ID in the arc-ID field; this was corrected and re-run.

## Findings from the archive run

The corrected inventory workflow completed successfully on 16 December 2026:

- Three SQUAD Phase-3 products were inspected.
- Their provenance metadata identified 76 unique raw UVES science exposures.
- CalSelector associations were queried for all 76 exposures.
- All 76 association responses reported \`mode="Raw2Raw"\`, even though the request asked for \`Raw2Master\`.
- All 76 responses reported \`complete="true"\`; 63 reported \`certified="true"\` and 13 reported \`certified="false"\`.
- The 76 associations contained 303 arc-lamp calibration association entries, corresponding to 209 unique raw arc exposure DP.IDs after deduplicating the actual \`access_url\` basenames.
- The association records included raw blue/red arc-lamp exposures and static/reference categories such as \`LINE_REFER_TABLE\` and \`LINE_INTMON_TABLE\`.
- No dynamic \`LINE_TABLE\` product was returned through this association path. Consequently, the inventory produced zero wavelength-resolved \(R(\lambda)\) points.

One inspected example was science exposure \`UVES.2000-10-20T23:58:24.243\`. Its association included the raw red-arm arc \`UVES.2000-10-21T10:15:41.720\`. Querying that arc exposure itself through the Raw2Master association returned the message that this file type is not supported as an association starting point. Thus, the raw arc identifier alone does not yield a processed line table through that route.

The result is a provenance and calibration-association inventory, not an LSF measurement. The successful workflow means those archive queries and exports ran; it does not mean a new instrumental response curve was measured.

## QC1 alternative: date-matched historical arc diagnostics

ESO's UVES QC1 database has a dedicated \`uves_wave\` table for arc-lamp wavelength-calibration records. Its documented diagnostics include:
- \`resol_med\`: median resolving power of selected lines;
- \`resol_rms\`: scatter in resolving power;
- \`fwhm_med\` and \`fwhm_rms\`: median and scatter of line FWHM in detector X;
- \`nlin_sol\`: number of lines used in the wavelength solution.

A reproducible extraction was added at \`scripts/eso_uves_qc1_date_match.py\`. It reads the actual Phase-3 provenance dates for all three spectra and queries ESO's public ASCII QC1 endpoint once per date. The successful extraction returned 438 QC1 rows over 28 distinct provenance dates; 26 dates had rows and there were no fetch or parse errors. The results are summarized by target and exact setup in \`docs/ESO_SQUAD_UVES_QC1_DATE_MATCHED_RESULTS.md\`.

The date-matched QC1 values show strong configuration/time dependence. For the standard health-check reference settings, the matched sample medians are R=80,334 for blue 4370 Å/chip B, R=111,761 for red 5800 Å/chip L, and R=101,026 for red 5800 Å/chip U. The standard settings also show broad historical ranges. These are statistics over the date-matched QC1 records only; they must not be interpreted as the actual effective resolving power of the SQUAD coadds.

A follow-up expanded QC1 retrieval to the dates of all 209 provenance-associated raw arc DP.IDs. The QC1 `civil_date` field is an observing-night label and commonly differs by one day from the UTC date derived from MJD, so timestamp fallback matching uses MJD-derived UTC dates. The completed run retrieved 1,225 additional QC1 rows from 74 adjacent/arc-related civil dates (71 with rows; zero fetch or parse errors); 1,662 unique QC1 rows were used after deduplication.

The matcher first normalizes populated QC1 `arcfile` basenames and joins them directly to raw archive DP.IDs, while checking the expected detector chip (blue to B; red to L or U). This gives **82 exact file-identity joins** (41 blue and 41 red), represented by 123 chip-specific QC1 rows because each matched red arc has separate L and U records. Their absolute MJD offsets have a median of 0.00208 seconds (range 0–0.0046 s). For the remaining 127 arc IDs without a direct compatible `arcfile` join, the matcher uses nearest QC1 MJD timestamp on the same MJD-derived UTC date and expected chip. Of those fallbacks, 57 are time-resolved proximity candidates within five minutes with MJD quantization ≤0.1 seconds; 26 have only coarse-MJD nominal proximity (13 nominally ≤60 s; 13 nominally ≤5 min, but quantization is too coarse for precise claims); the remaining 44 are same-date/chip context only. The 57 fallback candidates are not exact calibration-ID joins. Per-arc setups and precision-aware timestamp differences are documented in [ESO_SQUAD_UVES_QC1_ARC_TIMESTAMP_MATCH_RESULTS.md](ESO_SQUAD_UVES_QC1_ARC_TIMESTAMP_MATCH_RESULTS.md).

Even exact QC1 `arcfile` joins do not prove which processed calibration product was applied in the science reduction. QC1 aggregate statistics cannot reconstruct the full wavelength-dependent response, non-Gaussian kernel, or the final science LSF after slit illumination, extraction, resampling and coaddition. The QC1 table remains an independent calibration cross-check, not a substitute for the missing science-associated LINE_TABLE.

## Scientific limits

- A Phase-3 SQUAD product may combine multiple science exposures. Its provenance list, not target name or nearest date, determines the raw exposures to inspect.
- A CalSelector response that reports \`Raw2Raw\` is not evidence that the requested processed masters were delivered.
- ThAr arc-line Gaussian widths are instrumental diagnostics, but may not exactly equal the effective LSF of a resampled/coadded SQUAD 1D spectrum. Slit illumination, extraction, detector sampling, wavelength resampling, and coaddition can alter the effective response.
- The \`XWidth\`-based estimate describes a Gaussian-equivalent width; it does not recover non-Gaussian wings or asymmetry of the full instrumental kernel.
- The current evidence does not establish an empirical, wavelength-dependent LSF for the SQUAD coadds. The existing nominal-\(R\) Gaussian remains an approximation.
- A defensible final LSF requires retrieving the exact processed \`LINE_TABLE\` products or reproducing the UVES calibration cascade from the associated raw arc and required master/reference calibrations. It should then be checked against the extraction window and coaddition history and independently validated against unresolved or intrinsically narrow features where appropriate.

## Reproduction

Source: \`scripts/eso_uves_lsf_inventory.py\`

Workflow: \`.github/workflows/eso-project-f-uves-lsf.yml\`

Branch: \`eso-project-f-uves-lsf\`

Latest successful provenance/QC1 extraction and arc timestamp match: https://github.com/Prakash-codeMaker/hep-detector-signal-reconstruction/actions/runs/49803862245

Date-matched QC1 results: `docs/ESO_SQUAD_UVES_QC1_DATE_MATCHED_RESULTS.md`\n\nRaw-arc timestamp matching results: `docs/ESO_SQUAD_UVES_QC1_ARC_TIMESTAMP_MATCH_RESULTS.md`

Useful ESO documentation:
- UVES wavelength-solution QC1 diagnostics: https://www.eso.org/observing/dfo/quality/UVES/qc/wave_qc1.html
- QC1 browser guide: https://www.eso.org/observing/dfo/quality/QC1_database/qc1browser.html
- QC1 database technical guide: https://www.eso.org/observing/dfo/quality/QC1_database/technical.html
- ESO archive DataLink / CalSelector programmatic access: https://archive.eso.org/cms/eso-data/programmatic-access.html
