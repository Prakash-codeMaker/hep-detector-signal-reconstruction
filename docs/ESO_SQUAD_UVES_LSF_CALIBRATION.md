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

## Original SQUAD reduction archive and final-coadd cross-check

A second archive route resolved the missing processed products without relying on CalSelector. ESO's Phase-3 file catalogue lists the SQUAD DR1 reduction bundle for \`J003023-181956\` as ancillary file \`ADP.2019-03-12T05:26:43.870\` (parent spectrum \`ADP.2019-03-12T05:26:43.868\`). The final-spectrum bundle is \`ADP.2019-03-12T05:26:43.869\`. The official ESO Data Portal downloads are used by \`scripts/eso_uves_squad_archive_probe.py\`.

The original reduction bundles for all three selected DR1 targets contain the historical CPL products. The analysis identified **114 WPol/LINE_TABLE files** and **53,401 accepted line measurements** across the three targets. These line tables retain the original exposure-specific wavelength solution and calibration-line metadata. The resolution analysis uses the optimum-extraction \`WIN2\` rows, accepting \`NLinSol=1\` lines, and computes

\[
  \mathrm{FWHM}_{\mathring{A}} =
  2.354820045\;\mathrm{XWidth}\;|\mathrm{Pixel}|,
  \qquad R(\lambda)=\frac{\mathrm{WaveC}}{\mathrm{FWHM}_{\mathring{A}}}.
\]

The resulting per-exposure arc-line samples are exported by \`scripts/eso_uves_squad_line_table_analysis.py\`. The latest successful original line-table extraction is [workflow run #75](https://github.com/Prakash-codeMaker/hep-detector-signal-reconstruction/actions/runs/49872929854).

### The published coadd retains its own resolution metadata

The final \`J003023-181956.fits\` contains the UVES_popler \`CombinedSpecInfo\`, \`WavelengthCoverage\`, and \`ExposureInfo\` tables. Its header reports \`UP_NEXP=28\`, \`UP_TEXP=155272.0507 s\`; its \`ExposureInfo\` table has 84 extracted-spectrum entries. The associated \`J003023-181956.upl\` file lists 84 input spectra and retains the coaddition and clipping settings. It records UVES_popler version 0.72, dispersion 1.3 km/s, emission redshift 2.55, \`combmeth=0\`, \`clipsig=3.0\`, \`scalmeth=1\`, \`scalclip=3.0\`, and \`nscalclip=5\`. These are preserved as the release's recorded settings; no additional meaning is inferred here for numeric method codes.

The \`ExposureInfo\` records include the science \`ArchiveFileName\`, the calibration \`WavcalArchiveFileName\`, slit width, seeing at extraction, arc-line count, wavelength-solution RMS, and \`WavcalArcFWHM\` in km/s. Therefore, the per-exposure median arc-line resolving-power diagnostic can be calculated directly as

\[
  R_{\rm arc,exposure}=\frac{299792.458\;\mathrm{km\,s^{-1}}}
  {\mathrm{WavcalArcFWHM}\;[\mathrm{km\,s^{-1}}]}.
\]

### Direct validation against the original LINE_TABLE measurements

For the two 564-nm red-arm science exposures on 4 November 2011, the final coadd's exposure records independently identify the ThAr calibration timestamps for both red chips. Science-archive timestamps and line-table science timestamps agree within 1 ms. Where the line-table summary exposes the chip-local ThAr timestamp, it also agrees with the final-coadd exposure record within 1 ms. The arc-FWHM-derived \(R\) agrees with the median \(R\) from the original \`WIN2\` line table to within **0.128 ppm** across all four science-exposure/chip pairs.

| Science DP.ID | Chip | Archived ThAr timestamp in final FITS | LINE_TABLE median \(R\) | \(299792.458/\mathrm{WavcalArcFWHM}\) |
|---|---:|---|---:|---:|
| \`UVES.2011-11-04T00:36:20.079\` | L | 02:29:47.258 | 54,605.889618 | 54,605.889617 |
| \`UVES.2011-11-04T00:36:20.079\` | U | 02:29:47.258 | 54,171.105947 | 54,171.099015 |
| \`UVES.2011-11-04T02:33:19.646\` | L | 04:27:56.490 | 54,375.640172 | 54,375.638049 |
| \`UVES.2011-11-04T02:33:19.646\` | U | 04:27:56.490 | 54,158.671690 | 54,158.669823 |

This is a strong numerical cross-check that the archived \`LINE_TABLE\` analysis and the per-exposure arc-width diagnostic written into the final SQUAD coadd are describing the same historical calibrations. It also recovers the U-chip arc timestamp from \`ExposureInfo\`, where the U-chip line-table header pairing was not recovered by the separate association-header parser.

### Interpretation of CombinedSpecInfo

\`CombinedSpecInfo\` contains 391 coarse wavelength bins. UVES_popler's source defines the grid as **1,000 km/s** per bin (not 10 Å). Its two resolution columns are different statistics:

- \`NomResolPower\` is the median nominal slit-width/arm/binning resolution estimate using the hard-coded UVES nominal-resolution polynomial.
- \`ArcResolPower\` is the median of \(c/\mathrm{arcfwhm}\) across input spectra whose first and last usable orders bracket the coarse-bin centre. The implementation explicitly treats this as a simple wavelength-coverage test; it is not pixel-weighted by the final coadd contribution.

Across the wavelength intervals of the November 2011 target's two \`LINE_TABLE\` chips, the published coadd reports:

| Diagnostic interval | Median nominal \(R\) | Median coarse arc \(R\) |
|---|---:|---:|
| L-chip line-table span, 4624.3–5597.5 Å | 50,571.625 | 59,693.124 |
| U-chip line-table span, 5673.8–6605.4 Å | 50,571.625 | 55,055.676 |

These numbers are coadd-level coarse coverage summaries over the input spectra, not the resolving power of the two November exposures alone and not the effective final coadd LSF. Their difference from the two exposure-specific \`LINE_TABLE\` values is expected because the coarse statistic takes a median across all input spectra that pass the source-code coverage test.

The interpretation above was checked against the published UVES_popler implementation:
- [\`UVES_cspec_stats.c\`](https://github.com/MTMurphy77/UVES_popler/blob/master/UVES_cspec_stats.c), which calculates the coarse-grid medians;
- [\`UVES_wFITSfile.c\`](https://github.com/MTMurphy77/UVES_popler/blob/master/UVES_wFITSfile.c), which writes the FITS tables and names their fields;
- [\`UVES_popler.h\`](https://github.com/MTMurphy77/UVES_popler/blob/master/UVES_popler.h), which defines the nominal-resolution coefficients and 1,000 km/s grid.

The reproducible extraction is \`scripts/eso_uves_squad_coadd_lsf_analysis.py\`. It writes the full 391-bin curve, all 84 exposure-level arc-width records, exposure-to-LINE_TABLE cross-checks, and the wavelength-coverage map. Its workflow job is \`squad-coadd-lsf-analysis\`; the generated artifact is \`eso-uves-squad-coadd-lsf-analysis\`. The successful corrected end-to-end validation is [workflow run #80](https://github.com/Prakash-codeMaker/hep-detector-signal-reconstruction/actions/runs/49973817618); the UPL parser was fixed to trim leading whitespace from settings lines before parsing. The corrected outputs and numerical cross-check are documented in [ESO_SQUAD_UVES_COADD_LSF_RUN80.md](ESO_SQUAD_UVES_COADD_LSF_RUN80.md). The workflow artifact is `eso-uves-squad-coadd-lsf-analysis` (run #80, artifact ID `17080410802`); a checksummed ZIP package is attached to the research record in the conversation.

**Current state:** the per-exposure, wavelength-resolved Gaussian-equivalent arc-line diagnostics are recovered and cross-checked against the final coadd's exposure metadata. A native-pixel forward-propagated empirical ThAr response has been reconstructed using the instrumented UVES_popler overlap fractions and final accepted order weights, with 25 Å reference spacing over 3300–3800 Å and 100 Å elsewhere. The full-spectrum response is sampled at reference wavelengths rather than every output pixel. The 2007/2013 literature exposure overlap has been audited: both cited datasets overlap programme groups represented in the coadd, so their intrinsic-width constraints are not independent validation. Two disjoint epoch subsets have now also been independently re-reduced with UVES_popler, recalculating order scaling, clipping, continuum fitting, redispersion and final accepted weights separately. Their H₂ fits do not show a reproducible advantage for the empirical profile over a same-FWHM Gaussian: one-component preferences differ by epoch, while two-component fits slightly favour the Gaussian in both. This is strong cross-checking of the pipeline, but not definitive science-object LSF validation; ThAr-versus-science slit illumination and external high-resolution validation remain open. See `docs/ESO_SQUAD_UVES_WEIGHTED_EMPIRICAL_COADD_LSF.md`, `docs/ESO_SQUAD_UVES_H2_LSF_VALIDATION.md` and `docs/ESO_SQUAD_UVES_DISJOINT_EPOCH_H2_VALIDATION.md`.

## Scientific limits

- A Phase-3 SQUAD product may combine multiple science exposures. Its provenance list, not target name or nearest date, determines the raw exposures to inspect.
- A CalSelector response that reports \`Raw2Raw\` is not evidence that the requested processed masters were delivered.
- ThAr arc-line Gaussian widths are instrumental diagnostics, but may not exactly equal the effective LSF of a resampled/coadded SQUAD 1D spectrum. Slit illumination, extraction, detector sampling, wavelength resampling, and coaddition can alter the effective response.
- The \`XWidth\`-based estimate describes a Gaussian-equivalent width; it does not recover non-Gaussian wings or asymmetry of the full instrumental kernel.
- The original SQUAD reduction archives now provide wavelength-resolved, per-exposure Gaussian-equivalent arc-line resolution diagnostics from `LINE_TABLE` products. These measurements are not the same as a full non-Gaussian effective LSF kernel for the final coadded spectrum.
- The empirical coadd response is propagated through the native-pixel fractional-overlap redispersion operator and combined with final accepted UVES_popler weights, using 25 Å reference spacing in the H₂ interval and 100 Å elsewhere. The literature exposure overlap is resolved, and separate 2003–2004 and 2010–2012 subset UPLs have been independently reduced. The independent H₂ comparison is model-dependent: one-component empirical-versus-Gaussian ΔBIC is −3.605 in the archive epoch and +5.386 in the recent epoch; two-component ΔBIC is +1.786 and +1.226, respectively, slightly favouring the Gaussian. These tests do not establish a non-Gaussian science-object LSF advantage. The remaining boundary is the difference between ThAr calibration illumination and science-object slit illumination, plus the need for external high-resolution feature validation. See `docs/ESO_SQUAD_UVES_WEIGHTED_EMPIRICAL_COADD_LSF.md`, `docs/ESO_SQUAD_UVES_H2_LSF_VALIDATION.md` and `docs/ESO_SQUAD_UVES_DISJOINT_EPOCH_H2_VALIDATION.md`.

## Reproduction

Source: \`scripts/eso_uves_lsf_inventory.py\`

Workflow: \`.github/workflows/eso-project-f-uves-lsf.yml\`

Branch: \`eso-project-f-uves-lsf\`

Latest successful provenance/QC1 extraction and arc timestamp match: https://github.com/Prakash-codeMaker/hep-detector-signal-reconstruction/actions/runs/49803862245

Date-matched QC1 results: `docs/ESO_SQUAD_UVES_QC1_DATE_MATCHED_RESULTS.md`\n\nRaw-arc timestamp matching results: `docs/ESO_SQUAD_UVES_QC1_ARC_TIMESTAMP_MATCH_RESULTS.md`
\nWeighted empirical coadd LSF reconstruction: `docs/ESO_SQUAD_UVES_WEIGHTED_EMPIRICAL_COADD_LSF.md`\n\nIndependent epoch-specific coadd/H₂ validation: `docs/ESO_SQUAD_UVES_DISJOINT_EPOCH_H2_VALIDATION.md`

Useful ESO documentation:
- UVES wavelength-solution QC1 diagnostics: https://www.eso.org/observing/dfo/quality/UVES/qc/wave_qc1.html
- QC1 browser guide: https://www.eso.org/observing/dfo/quality/QC1_database/qc1browser.html
- QC1 database technical guide: https://www.eso.org/observing/dfo/quality/QC1_database/technical.html
- ESO archive DataLink / CalSelector programmatic access: https://archive.eso.org/cms/eso-data/programmatic-access.html
