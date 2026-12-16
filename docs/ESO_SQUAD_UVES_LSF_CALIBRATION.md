# ESO UVES SQUAD provenance-linked LSF calibration

## Motivation

The SQUAD fitting prototype currently approximates the UVES line-spread function (LSF) with a Gaussian derived from a single nominal resolving-power value. The next validation step is to identify the raw science exposures contributing to each Phase-3 SQUAD coadd, retrieve their associated UVES wavelength-calibration products, and inspect their empirical arc-line widths and resolving-power diagnostics.

ESO's UVES calibration documentation states that the \`uves_cal_wavecal\` recipe produces a \`LINE_TABLE\` with three slit sub-window extensions (\`WIN1\`, \`WIN2\`, \`WIN3\)); for optimum extraction, \`WIN2\` is used. The pipeline records median and mean resolving power and FWHM of identified lines, and the wavelength calibration diagnostics include resolving power and FWHM versus wavelength.

## Data flow

1. Download each selected SQUAD Phase-3 FITS product.
2. Read raw exposure identifiers from the Phase-3 \`PROVn\` keywords or \`PHASE3PROVENANCE\` extension, preserving the original provenance metadata in the inventory.
3. For every unique raw science DP.ID, request the ESO CalSelector \`calSelector_raw2master\` DataLink association.
4. Record association completeness/certification descriptions, calibration categories and any association errors.
5. Download associated \`LINE_TABLE\` products and inspect their HDUs, table columns and QC header keywords.
6. Derive wavelength-resolved resolving-power points only when line-table columns support a physically defined conversion. No curve is fabricated from a single scalar QC value.
7. Export JSON/CSV inventories for review and subsequent empirical LSF modelling.

## Scientific limits

- The Phase-3 SQUAD product may have been created from several observations. The provenance list, not target name or nearest date, determines which raw frames are relevant.
- A calibration association may be incomplete or use extended/uncertified matches. Those flags must be reviewed.
- ThAr arc-line FWHM is an instrumental calibration diagnostic, not necessarily an exact description of the final 1D coadd's LSF. Slit illumination, extraction, resampling, and coaddition can alter the effective response.
- The current script inventories line tables and known QC data; it does not yet claim a validated science-spectrum LSF. If the calibration product lacks per-line wavelength/FWHM measurements, only the available QC metadata will be reported.
- Final LSF construction requires validating line-width units and coordinate systems, matching the extraction slit window, and checking the result against unresolved/weak astrophysical lines or other independent diagnostics.

## Reproduction

Source: \`scripts/eso_uves_lsf_inventory.py\`

Workflow: \`.github/workflows/eso-project-f-uves-lsf.yml\`

Branch: \`eso-project-f-uves-lsf\`
