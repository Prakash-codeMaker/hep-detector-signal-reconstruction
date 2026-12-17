# H2 science-line consistency check of the UVES coadd LSF

**Target:** HE 0027-1836 / J003023-181956  
**Branch:** `eso-project-f-uves-lsf`  
**Current validation:** [corrected dual-prior workflow run #22](https://github.com/Prakash-codeMaker/hep-detector-signal-reconstruction/actions/runs/50051794043)  
**Validation artifact:** `eso-uves-h2-lsf-validation`, ID `17113853892`  
**Artifact SHA-256:** `41224d00319ae521fc269695a313b258ab1c998230a1579553db7daeeb403359`  
**Earlier pre-correction runs:** [fine-grid only #11](https://github.com/Prakash-codeMaker/hep-detector-signal-reconstruction/actions/runs/50049665995) and [dual-prior #14](https://github.com/Prakash-codeMaker/hep-detector-signal-reconstruction/actions/runs/50051084713); their BIC values included the prior penalty and are superseded by run #22.  
**Forward-model run:** [run #33](https://github.com/Prakash-codeMaker/hep-detector-signal-reconstruction/actions/runs/50048497189), artifact ID `17113956366`  
**Status:** fine-grid and dual-prior sensitivity checks completed; the empirical kernel has no robust preference over a same-FWHM Gaussian, and the inferred instrumental scale is strongly dependent on the assumed intrinsic H₂ width.

## Reference data and scope

Rahmani et al. (2013, MNRAS 435, 861–878, [doi:10.1093/mnras/stt1356](https://doi.org/10.1093/mnras/stt1356)) analyse the (z_{abs}\simeq2.4018) H\(_2\)-bearing DLA toward this quasar using VLT/UVES observations. Their Table 3 reports a single-component intrinsic Doppler parameter (b(J=3)=3.34\pm0.14\) km s\(^{-1}\). Their Fig. C1 explicitly labels six J=3 transitions as clean: L1P3, L2P3, L4P3, L5R3, W0Q3 and L10P3. The article describes 19 individual exposures taken over three years and discusses possible wavelength-dependent velocity drift in some 2012 data.

The SQUAD DR1 coadd used here is not the same exposure selection: its UPL has 28 science exposures represented by 84 extracted chip spectra. Consequently this is a literature-informed external consistency check on a related UVES dataset, not an independent calibration of the exact science exposure sample. The published intrinsic-width value is also used as a prior in the fit, so agreement with it is not an independent measurement of (b).

## Fit method

The validation script is `scripts/eso_uves_validate_h2_lsf.py`. It uses the reproduced UVES_popler coadd FITS and the native-pixel forward-propagated empirical ThAr kernels from the refined forward-model run.

For each clean transition, a 56 km s\(^{-1}\) window ((\pm28\) km s\(^{-1}\)) is fitted. The intrinsic absorption model is a single Doppler component convolved with a local instrumental kernel. Each line has its own optical depth, centroid offset and affine local continuum. The six lines share an intrinsic (b) with a Gaussian literature prior (3.34\pm0.14\) km s\(^{-1}\), and share an instrumental velocity-scale factor.

Two instrumental models are compared:
1. The empirical, native-pixel-forward-propagated ThAr kernel.
2. A Gaussian kernel with the same local FWHM as the empirical kernel.

The refined kernel sampling uses **25 Å reference spacing from 3300 to 3800 Å**, covering the six H\(_2\) transitions. The rest of the forward-model spectrum retains 100 Å reference spacing. Each H\(_2\) line is associated with the closest 25 Å sample centre, rather than selecting from a 100 Å grid. The model comparison uses the same data, per-line nuisance parameters and intrinsic-width prior for both LSF choices. The prior regularizes the optimizer but is **not counted as an observed spectral pixel**: spectral χ², reduced χ² and BIC use the 259 spectrum pixels only, with the prior penalty reported separately. Leave-one-line-out fits remove each transition in turn to check whether a preference is driven by one line.

## Refined-grid results

The full six-line fit contains 259 valid spectral pixels and 26 fitted parameters (one shared intrinsic (b), one shared instrumental scale, and four parameters per line).

| Quantity | Empirical forward LSF | Same-FWHM Gaussian |
|---|---:|---:|
| Intrinsic b (km/s) | 3.792 | 3.803 |
| Instrumental scale factor | 0.720 | 0.717 |
| Spectral reduced chi-square (prior excluded) | 1.71474 | 1.70808 |
| Spectral BIC (prior excluded) | 544.011 | 542.460 |

Here corrected spectral-only ΔBIC(empirical−Gaussian) = **+1.551**, a small, non-decisive shift toward the Gaussian comparator. The alternative-prior leave-one-line-out ΔBIC range is **−1.40 to +3.43**, and changes sign. The empirical and Gaussian profiles therefore remain indistinguishable for practical purposes.

The intrinsic-width prior has a much larger effect on the fitted instrumental scale than on the relative model comparison. Under the 2013 prior the empirical/Gaussian scales are 0.878/0.865; under the 2007 prior they become 0.720/0.717. This exposes a strong intrinsic-width–instrumental-width degeneracy. Neither prior supports a meaningful preference for the empirical kernel, and a sub-unity scale should not be treated as a measured correction to the UVES LSF.

The 2007 and 2013 published values differ by 0.43 km/s, about 2.8 combined quoted standard deviations if their uncertainties are treated as independent. That arithmetic is not a formal tension significance because their fit methods, line selections, wavelength calibration and possible data overlap differ. Resolving the exposure overlap is a prerequisite before using the two papers as independent priors or datasets.

## Conclusion and next steps

The six clean J=3 H\(_2\) profiles provide a useful science-spectrum cross-check where the native-pixel forward LSF has strong contributor coverage. On the finer 25 Å grid, neither the 2013 nor the alternative 2007 intrinsic-width prior produces a robust preference for the empirical non-Gaussian kernel over a same-FWHM Gaussian. The inferred instrumental scale changes substantially with the assumed intrinsic (b), and both fits retain reduced \(\chi^2\) above 1.7. This is **not a successful independent validation of the final science-object LSF**.

Recommended follow-on validation:
- Fit a fuller Voigt model including the absorber's known multi-component / weak satellite structure and propagate the published line-centre uncertainties.
- Model per-exposure wavelength offsets or recover the same exposure subset as the published H\(_2\) analysis.
- Seek a genuinely independent narrow atomic or molecular feature with an intrinsic-width constraint not derived from this same UVES programme.
- Where justified by the data, refine the LSF reference grid further or model wavelength variation continuously rather than using discrete reference centres.

## Reproduction

- Validation script: `scripts/eso_uves_validate_h2_lsf.py`.
- Workflow: `.github/workflows/eso-uves-h2-lsf-validation.yml`.
- Successful refined-grid validation: [run #11](https://github.com/Prakash-codeMaker/hep-detector-signal-reconstruction/actions/runs/50049665995).
- Corrected dual-prior validation run #22: [run](https://github.com/Prakash-codeMaker/hep-detector-signal-reconstruction/actions/runs/50051794043), artifact ID `17113853892`, SHA-256 `41224d00319ae521fc269695a313b258ab1c998230a1579553db7daeeb403359`. Spectral χ² and BIC exclude the prior penalty.
- Superseded pre-correction dual-prior run #14: [run](https://github.com/Prakash-codeMaker/hep-detector-signal-reconstruction/actions/runs/50051084713), artifact ID `17114472592`; its BIC included the prior penalty and is not used for current conclusions.
- Earlier fine-grid-only artifact: ID `17115430409`, SHA-256 `e1082185f9e27d6f26bbd9f916115b2ce2febfb4f5a18981bc1a6b1081d13ee7`.
- Refined native-pixel forward-model run: [run #33](https://github.com/Prakash-codeMaker/hep-detector-signal-reconstruction/actions/runs/50048497189), artifact ID `17113956366`, SHA-256 `d7249d72aea12c53fbafc04c4a2a3231681dacd2b3dd02d4868e9748510b3557`.
- Machine-readable outputs: `h2_lsf_validation_summary.json`, `h2_clean_line_fits.csv`, and `README.md` in the validation artifact.
- Working branch only: `eso-project-f-uves-lsf`; `master` was not modified.
