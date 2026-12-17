# Empirical coadd LSF reconstruction: evidence probe

This stage tests whether the SQUAD DR1 final-coadd UPL inputs can be linked to pixel-level ThAr line profiles in the original CPL reduction archive.

The probe is deliberately limited to evidence collection:
- resolve every one of the 84 final UPL spectra to its archived flux, error, WPol, and same-stem ThAr products;
- inspect FITS HDU dimensions, product categories, provenance headers, and line-table column schemas;
- test whether the WPol line-table `X` / `Order` coordinates map unambiguously to the ThAr primary-image pixel arrays;
- retain sampled profiles and missing-product diagnostics so the profile extraction can be designed from actual structure.

This probe does **not** claim to reconstruct the final coadd LSF. An empirical mixture requires (i) a verified calibration-line-to-pixel mapping, (ii) correct calibration-to-science provenance for every contributing input, and (iii) the actual wavelength-dependent contribution weights or a validated reproduction of UVES_popler's combination algorithm.
