# H2 science-line consistency check of the UVES coadd LSF

**Target:** HE 0027-1836 / J003023-181956  
**Branch:** `eso-project-f-uves-lsf`  
**Validation run:** [GitHub Actions run #3](https://github.com/Prakash-codeMaker/hep-detector-signal-reconstruction/actions/runs/50047762212)  
**Artifact:** `eso-uves-h2-lsf-validation`, ID `17112616199`  
**Artifact SHA-256:** `d0be91ac0475c024b6e94e9a1582ee6ec89d44524cafeba0c3f9237678242a7a`  
**Status:** literature-informed consistency check completed; no decisive empirical-versus-Gaussian preference.

## Reference data

Rahmani et al. (2013, MNRAS 435, 861–878, [doi:10.1093/mnras/stt1356](https://doi.org/10.1093/mnras/stt1356)) analyse the (z_{abs}\simeq2.4018) H\(_2\)-bearing DLA toward this quasar using VLT/UVES observations. Their Table 3 reports a single-component intrinsic Doppler parameter (b(J=3)=3.34\pm0.14\) km s\(^{-1}\). Their Fig. C1 explicitly labels six J=3 transitions as clean: L1P3, L2P3, L4P3, L5R3, W0Q3 and L10P3. The article describes 19 individual exposures taken over three years and also discusses possible wavelength-dependent velocity drift in some 2012 data.

The SQUAD DR1 coadd used here is not the same exposure selection: its UPL has 28 science exposures represented by 84 extracted chip spectra. Consequently this is a literature-informed external consistency check on a related UVES dataset, not an independent calibration of the exact science exposure sample.

## Fit method

The validation script is `scripts/eso_uves_validate_h2_lsf.py`. It uses the reproduced coadd FITS and the native-pixel forward-propagated empirical kernels from workflow run #20.

For each clean transition, a 56 km s\(^{-1}\) window (\(\pm28\) km s\(^{-1}\)) is fitted. The intrinsic absorption model is a single Doppler component, convolved with a local instrumental kernel. Each line has its own optical depth, centroid offset and affine local continuum. The six lines share an intrinsic (b) with a Gaussian literature prior (3.34\pm0.14\) km s\(^{-1}\), and share an instrumental velocity-scale factor.

Two instrumental models are compared:
1. The empirical, native-pixel-forward-propagated ThAr kernel sampled at the nearest 100 Å reference wavelength.
2. A Gaussian kernel with the same local FWHM as the empirical kernel.

The model comparison uses the same data, per-line nuisance parameters and prior for both LSF choices. Leave-one-line-out fits remove each of the six lines in turn to test whether the preference is driven by one transition.

## Results

The full six-line fit contains 259 valid spectral pixels and 26 fitted parameters (one shared intrinsic (b), one shared instrumental scale, and four parameters per line).

| Quantity | Empirical forward LSF | Same-FWHM Gaussian |
|---|---:|---:|
| Intrinsic (b) (km s\(^{-1}\)) | 3.466 | 3.418 |
| Instrumental scale factor | 0.826 | 0.848 |
| Reduced \(\chi^2\) | 1.731 | 1.742 |
| BIC | 547.894 | 550.477 |

\(\Delta\mathrm{BIC}=\mathrm{BIC}_{empirical}-\mathrm{BIC}_{Gaussian}=-2.58\). This is only a modest preference for the empirical kernel and is not decisive. The fitted empirical (b) is 0.90 times the published (1\sigma) uncertainty above the reference value; the Gaussian fit is 0.56 times that uncertainty above it. Both are numerically consistent with the literature constraint, noting that this constraint is itself included as a prior in the fit.

The fitted instrumental scale factors are both substantially below one. The empirical model prefers a kernel compressed in velocity by about 17% relative to the forward-modelled ThAr kernel; the Gaussian comparator prefers about 15%. This should not be interpreted as a measured correction to the UVES LSF. It may reflect differences in ThAr versus science-object slit illumination, the distinct exposure selection, remaining wavelength-calibration shifts, the single-component approximation, or limitations of the 100 Å kernel sampling.

Both reduced \(\chi^2\) values are about 1.7, so the fit residuals are larger than expected from the quoted pixel errors under this simple model. The result is therefore a consistency check with visible model/data tension, not a high-quality absolute validation.

## Leave-one-line-out influence test

| Omitted transition | \(\Delta\mathrm{BIC}\), empirical − Gaussian |
|---|---:|
| L10P3 | −1.68 |
| W0Q3 | −1.06 |
| L5R3 | −4.29 |
| L4P3 | −1.69 |
| L2P3 | −7.45 |
| L1P3 | +3.38 |

The range is **−7.45 to +3.38**, and the sign reverses when L1P3 is omitted. The modest full-sample preference is therefore not robust to the line selection. This is the principal reason not to claim that the empirical non-Gaussian kernel has been validated over the Gaussian comparator.

The local kernels used for the six transitions had 20–46 distinct input/order contributors and essentially complete reported profile-weight coverage (mean values 0.993–1.000; 10th-percentile output-pixel coverage 1.0). Their reference wavelengths were 3350, 3450, 3550, 3550, 3650 and 3750 Å. The L4P3 observed line centre is about 3594 Å but uses the 3550 Å reference kernel; that is a 100 Å-grid locality limitation to retain in mind.

## Conclusion and next steps

The six clean J=3 H\(_2\) profiles provide a useful science-spectrum cross-check in the wavelength interval where the native-pixel forward LSF has strong contributor coverage. Both instrumental models recover an intrinsic width close to the published (b(J=3)). The available test does **not** establish a decisive preference for the non-Gaussian empirical kernel: the BIC difference is small and changes sign in leave-one-out tests. The sub-unity instrumental scale and elevated reduced \(\chi^2\) also show that the current forward model is not yet a complete account of the science-line profile.

Recommended follow-on validation:
- Fit a fuller Voigt model including the absorber's known multi-component / weak satellite structure and propagate the published line-centre uncertainties.
- Repeat with a denser local LSF wavelength grid around 3350–3800 Å rather than selecting the nearest 100 Å reference kernel.
- Model per-exposure wavelength offsets or use the same exposure subset as the published H\(_2\) analysis if recoverable.
- Seek a genuinely independent narrow atomic or molecular feature with an intrinsic-width constraint not derived from this same UVES programme.

## Reproduction

- Validation script: `scripts/eso_uves_validate_h2_lsf.py`.
- Workflow: `.github/workflows/eso-uves-h2-lsf-validation.yml`.
- Successful leave-one-line-out workflow: [run #3](https://github.com/Prakash-codeMaker/hep-detector-signal-reconstruction/actions/runs/50047762212).
- Machine-readable outputs: `h2_lsf_validation_summary.json`, `h2_clean_line_fits.csv`, and `README.md` in the workflow artifact.
- Native-pixel forward-model source artifact: workflow run #20, [50043601159](https://github.com/Prakash-codeMaker/hep-detector-signal-reconstruction/actions/runs/50043601159).
- Working branch only: `eso-project-f-uves-lsf`; `master` was not modified.
