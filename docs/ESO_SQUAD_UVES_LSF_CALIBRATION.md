# ESO UVES SQUAD provenance-linked LSF calibration

## Motivation

The SQUAD fitting prototype currently approximates the UVES line-spread function (LSF) with a Gaussian derived from a single nominal resolving-power value. This experiment traces the Phase-3 coadds back to their contributing raw science exposures, retrieves their associated UVES calibration records, and investigates whether line-by-line arc-lamp widths can support a wavelength-dependent instrumental-resolution model.

ESO's UVES calibration documentation describes the dynamic \`LINE_TABLE\` product produced by \`uves_cal_wavecal\`. The line table has three extraction-window extensions (\`WIN1\`, \`WIN2\`, \`WIN3\)); the optimum-extraction path uses \`WIN2\`. The line-table measurements include line wavelength (\`WaveC\`), fitted Gaussian sigma (\`XWidth\`, detector pixels), local dispersion (\`Pixel\`, Å/pixel), and a selection flag (\`Select\`). A Gaussian-equivalent resolving power can be estimated from

\[
  \mathrm{FWHM}_{\mathring{A}} =
  2\sqrt{2\ln 2}\; \mathrm{XWidth}\;|\mathrm{Pixel}|,
  \qquad
  R(\lambda) = \frac{\mathrm{WaveC}}{\mathrm{FWHM}_{\mathring{A}}}.
\]

This is a per-arc-line width diagnostic, not a full non-Gaussian LSF kernel.

## Data flow

1. Download each selected SQUAD Phase-3 FITS product.
2. Read raw exposure identifiers from the Phase-3 \`PROVn\` keywords or \`PHASE3PROVENANCE\` extension, preserving the original provenance metadata in the inventory.
3. For every unique raw science DP.ID, request the ESO CalSelector \`calSelector_raw2master\` DataLink association.
4. Record the service's reported mode, certification/completeness flags, calibration categories, raw arc exposure identifiers, and any association errors.
5. Download associated \`LINE_TABLE\` products when the service provides them; inspect their HDUs, table columns, and QC header keywords.
6. Derive wavelength-resolved Gaussian-equivalent resolving-power points only when line-table columns support a physically defined conversion. Do not fabricate a curve from a single scalar QC value.
7. Export JSON/CSV inventories for review and subsequent empirical LSF modelling.

## Findings from the archive run

The inventory workflow completed successfully on 16 December 2026:

- Three SQUAD Phase-3 products were inspected.
- Their provenance metadata identified 76 unique raw UVES science exposures.
- CalSelector associations were queried for all 76 exposures.
- The requested \`Raw2Master\` association returned no dynamic \`LINE_TABLE\` products for these records.
- The association records instead reported \`mode="Raw2Raw"\`, with raw calibration exposures such as \`ARC_LAMP_RED\` and \`ARC_LAMP_FORM_RED\`, as well as static/reference categories including \`LINE_REFER_TABLE\` and \`LINE_INTMON_TABLE\`.
- Consequently, the run produced zero wavelength-resolved \`R(\lambda)\` points. The successful workflow means the provenance and association inventory ran; it does not mean a new LSF was measured.

One inspected example was raw science exposure \`UVES.2000-10-20T23:58:24.243\`. Its association included the raw red-arm arc \`UVES.2000-10-21T10:15:41.720\`. Querying that arc exposure itself through the Raw2Master association returned the message that this file type is not supported as an association starting point. This explains why the raw arc identifier alone did not yield a processed line table through that route.

This behaviour is consistent with ESO's DataLink/CalSelector distinction between raw-to-raw and raw-to-master associations. When the archive cannot provide a processed master-calibration association, the service may return raw calibration inputs with the mode recorded in the response. The returned mode and completeness flags therefore need to be preserved and interpreted rather than inferred from the requested URL.

## QC1 alternative

ESO's UVES QC1 database has a dedicated \`uves_wave\` table for arc-lamp wavelength-calibration records. Its documented diagnostics include median and RMS resolving power, median FWHM, and the number of identified lines used in the wavelength solution. The QC documentation also describes plots of measured resolving power per selected line versus detector coordinates.

These QC1 metrics are a promising independent cross-check and may provide a historical, setting-specific resolving-power distribution. They are not a substitute for the original line table: aggregate median/RMS values cannot reconstruct the complete wavelength-dependent response, and detector-coordinate trends are not automatically a one-dimensional \(R(\lambda)\) curve. The historical QC1 query has not yet been run for the exact 76 exposure dates and settings.

## Scientific limits

- A Phase-3 SQUAD product may combine multiple science exposures. Its provenance list, not target name or nearest date, determines the raw exposures to inspect.
- A CalSelector response that reports \`Raw2Raw\` is not evidence that the requested processed masters were delivered.
- ThAr arc-line Gaussian widths are instrumental diagnostics, but may not exactly equal the effective LSF of a resampled/coadded SQUAD 1D spectrum. Slit illumination, extraction, detector sampling, wavelength resampling, and coaddition can alter the effective response.
- The \`XWidth\`-based estimate describes a Gaussian-equivalent width; it does not recover non-Gaussian wings or asymmetry of the full instrumental kernel.
- The current evidence does not establish an empirical, wavelength-dependent LSF for the SQUAD coadds. The existing nominal-\(R\) Gaussian remains an approximation.
- A defensible final LSF requires either retrieving the exact processed \`LINE_TABLE\` products or reproducing the UVES calibration cascade from the associated raw arc and required master/reference calibrations. It should then be checked against the extraction window and coaddition history, and independently validated against unresolved or intrinsically narrow features where appropriate.

## Reproduction

Source: \`scripts/eso_uves_lsf_inventory.py\`

Workflow: \`.github/workflows/eso-project-f-uves-lsf.yml\`

Branch: \`eso-project-f-uves-lsf\`

Successful inventory workflow: https://github.com/Prakash-codeMaker/hep-detector-signal-reconstruction/actions/runs/49795421127

Useful ESO documentation:
- UVES calibration-product naming and dynamic \`PLIN\` / \`LINE_TABLE\` products: https://www.eso.org/observing/dfo/quality/UVES/pipeline/product_codes.html
- UVES calibration cascade and calibration recipes: https://www.eso.org/observing/dfo/quality/UVES/pipeline/pipe_calib.html
- UVES wavelength-solution QC1 diagnostics: https://www.eso.org/observing/dfo/quality/UVES/qc/wave_qc1.html
- QC1 browser guide: https://www.eso.org/observing/dfo/quality/QC1_database/qc1browser.html
- ESO archive DataLink / CalSelector programmatic access: https://archive.eso.org/cms/eso-data/programmatic-access.html
