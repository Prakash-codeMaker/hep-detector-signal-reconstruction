# Independent UVES asteroid / solar-reference LSF validation

## Objective

Validate the ThAr-derived, native-pixel-forward-propagated UVES coadd LSF against independent science observations containing dense solar absorption features. The validation is independent of the HE 0027-1836 H2 line pixels and does not use H2 intrinsic Doppler-width priors.

## Published dataset and correction to the initial plan

Rahmani et al. (2013, MNRAS 435, 861–878, DOI 10.1093/mnras/stt1356), Section 3.2 and Table 2, identify UVES asteroid observations of IRIS, CERES and EROS. The paper states that these were selected in the 390-nm blue setting, reduced with attached-mode ThAr, and compared against a Kurucz solar reference. Table 2 lists:

- IRIS: 2006-12-19 through 2006-12-26 (0.6-arcsec slit); 2012-03-29 through 2012-04-01 (0.8 arcsec).
- CERES: 2010-10-30, 2010-11-01, 2010-11-03 (0.7–0.8 arcsec); 2011-10-31 and 2011-11-01 (0.8 arcsec).
- EROS: 2012-03-27 through 2012-03-31 (0.8 arcsec).

The earlier conversational shorthand describing all asteroid data as March 2012 was incomplete: the 2006 IRIS and 2010/2011 CERES epochs are essential controls and must be included.

## Stage 1 — archive identity discovery

Query ESO's current TAP service, table `dbo.raw`, for UVES raw observations in the published date windows. First introspect `TAP_SCHEMA.columns`; do not assume the archive schema. Export all candidate UVES rows and a separate target-name match list. Target-name text is only a candidate selector: accept an exposure only after matching DP.ID timestamp, target, exposure time, instrument setup and slit metadata to Table 2 and FITS headers.

Workflow: `.github/workflows/eso-uves-asteroid-lsf-inventory.yml`
Script: `scripts/eso_uves_asteroid_archive_inventory.py`

## Stage 2 — calibration and spectra retrieval

For each confirmed asteroid science DP.ID:
1. Resolve its ESO DataLink Raw2Raw and Raw2Master associations.
2. Retrieve the science frame and attached ThAr frame identifiers; preserve the association graph and original FITS headers.
3. Prefer original extracted, unrebinned CPL order spectra when available. Otherwise run the matching UVES CPL reduction with recorded recipe/version/settings.
4. Retain the original order-level spectra; do not merge or resample before line-profile modelling.

Do not assume that a date-nearest QC1 arc is the attached calibration. Use direct association edges and header provenance.

## Stage 3 — solar reference and forward model

Use a documented, high-resolution solar atlas/reference with its wavelength convention, absolute wavelength accuracy, instrumental profile and gravitational-redshift treatment explicitly recorded. The 2013 paper used a Kurucz solar template, corrected for tellurics and gravitational redshift, and restricted its absolute line comparison to wavelengths where blending permits it (notably >=4000 Å). Match air/vacuum convention before correlation.

Model each observed asteroid order as the solar reference convolved with:
- the empirical ThAr kernel, propagated through the relevant extraction/resampling steps; and
- a same-FWHM Gaussian control.

Allow a nuisance global velocity offset per exposure and low-order continuum terms. Do not allow an unconstrained wavelength-dependent polynomial to absorb the LSF signature. Mask tellurics, solar blends, cosmic rays, detector defects and asteroid-specific contamination.

## Stage 4 — decision criteria

Report per-exposure and per-order:
- wavelength-dependent velocity residuals (separately from profile-width residuals);
- empirical and Gaussian fit likelihood / BIC on identical pixels;
- FWHM, second moment, wing area and asymmetry;
- bootstrap uncertainty over independent lines and orders;
- sensitivity to line masks, solar atlas choice, slit width, seeing and epoch.

A non-Gaussian LSF advantage is credible only if it is reproducible across independent asteroid epochs, survives leave-one-order/line-out tests, and is not explained by slit illumination, wavelength drift, solar-template mismatch or resampling. A wavelength-shift validation alone is not an LSF-width validation.

## Scientific limits

The asteroid observations are independent science data but not automatically an exact illumination match to the quasar observations. The asteroid exposures span different years, slit widths and seeing. The primary comparison should therefore stratify by setup and slit width; 0.6-arcsec IRIS 2006 is not directly pooled with the 0.8-arcsec data. The paper's published resolving powers are metadata/context, not measured line-profile kernels.

## References

- Rahmani et al. (2013), MNRAS 435, 861–878, DOI: 10.1093/mnras/stt1356.
- ESO TAP programmatic access: https://www.eso.org/cms/eso-data/programmatic-access.html
- ESO TAP examples: https://archive.eso.org/tap_obs/examples/
- ESO archive raw-data query: https://archive.eso.org/wdb/forms/eso/eso_archive_main.html
