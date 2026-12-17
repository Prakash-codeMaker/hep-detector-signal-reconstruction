# H₂ science-line consistency check of the UVES coadd LSF

**Target:** HE 0027-1836 / J003023-181956  
**Branch:** `eso-project-f-uves-lsf`  
**Current validation:** [corrected dual-prior workflow run #22](https://github.com/Prakash-codeMaker/hep-detector-signal-reconstruction/actions/runs/50051794043)  
**Validation artifact:** `eso-uves-h2-lsf-validation`, ID `17113853892`  
**Artifact SHA-256:** `41224d00319ae521fc269695a313b258ab1c998230a1579553db7daeeb403359`  
**Forward-model run:** [run #33](https://github.com/Prakash-codeMaker/hep-detector-signal-reconstruction/actions/runs/50048497189), artifact ID `17113956366`  
**Status:** refined-grid, dual-prior consistency checks completed; neither fit establishes a measurable advantage for the empirical non-Gaussian kernel over a same-FWHM Gaussian.

## Reference data and scope

Rahmani et al. (2013, MNRAS 435, 861–878, [doi:10.1093/mnras/stt1356](https://doi.org/10.1093/mnras/stt1356)) analyse the H₂-bearing DLA at approximately z_abs = 2.4018 toward this quasar using VLT/UVES observations. Their Table 3 reports a single-component intrinsic Doppler parameter b(J=3) = 3.34 ± 0.14 km/s. Their Fig. C1 explicitly labels six J=3 transitions as clean: L1P3, L2P3, L4P3, L5R3, W0Q3 and L10P3. The article describes 19 individual exposures taken over three years and discusses possible wavelength-dependent velocity drift in some 2012 data.

The SQUAD DR1 coadd UPL has 28 science exposures represented by 84 extracted chip spectra. A dedicated provenance audit matched **all 19 of 19** UTC exposure start times in Rahmani et al. (2013) Table 1 to distinct archive DPs in the coadd ExposureInfo table, under programme 185.A-0745. The H₂ pixels and the 2013 intrinsic-width result therefore come from the same observing programme/exposure set represented in this coadd. This is an **in-sample consistency check**, not independent science-feature validation. The b prior is also estimated from these same observations and must not be counted as an independent constraint. All 19 timestamps agree within 0.005 s at maximum. The 185.A-0745 programme has 38 archive DPs/18 OBIDs in the coadd. See [the literature exposure-overlap audit](ESO_SQUAD_UVES_LITERATURE_EXPOSURE_OVERLAP.md) and its [successful workflow run #5](https://github.com/Prakash-codeMaker/hep-detector-signal-reconstruction/actions/runs/50054990111).

## Fit method

The validation script is `scripts/eso_uves_validate_h2_lsf.py`. It uses the reproduced UVES_popler coadd FITS and the native-pixel forward-propagated empirical ThAr kernels from the refined forward-model run.

For each clean transition, a 56 km/s window (±28 km/s) is fitted. The intrinsic absorption model is a single Doppler component convolved with a local instrumental kernel. Each line has its own optical depth, centroid offset and affine local continuum. The six lines share an intrinsic b and a shared instrumental velocity-scale factor.

Two instrumental models are compared: (1) the empirical, native-pixel-forward-propagated ThAr kernel and (2) a Gaussian kernel with the same local FWHM as the empirical kernel.

The refined kernel sampling uses **25 Å reference spacing from 3300 to 3800 Å**, covering the six H₂ transitions. The rest of the forward-model spectrum retains 100 Å reference spacing. Each H₂ line is associated with the closest 25 Å sample centre. The optimizer is regularized by a Gaussian prior on the shared intrinsic b. **The prior penalty is excluded from the spectral chi-square, reduced chi-square and BIC**, because it is not an observed spectral pixel. The reported data-only statistics therefore use the 259 observed spectrum pixels. The prior penalty and total optimization objective remain available separately in the JSON artifact. Leave-one-line-out fits remove each transition in turn to test whether a profile preference is driven by one line.

## Refined-grid results: Rahmani et al. (2013) prior

Prior: b(J=3) = 3.34 ± 0.14 km/s.

The full six-line fit contains 259 valid spectral pixels, 26 fitted parameters and 233 degrees of freedom.

| Quantity | Empirical forward LSF | Same-FWHM Gaussian |
|---|---:|---:|
| Fitted intrinsic b (km/s) | 3.3768 | 3.4111 |
| Instrumental scale factor | 0.8778 | 0.8654 |
| Spectral chi-square (prior excluded) | 402.085 | 402.026 |
| Spectral reduced chi-square | 1.72569 | 1.72544 |
| Spectral BIC | 546.563 | 546.504 |

The corrected spectral-only ΔBIC(empirical − Gaussian) is **+0.059**. This difference is negligible and very slightly favours the Gaussian comparator; the fit does **not** distinguish the empirical kernel from a Gaussian with the same local FWHM. The fitted b values lie close to the literature constraint, but that constraint is used as a fit prior.

The empirical and Gaussian fits both prefer an instrumental scale factor below one. This is not a measured correction to UVES resolution. It may reflect ThAr-lamp versus science-object slit illumination, the different exposure selection, residual wavelength-calibration shifts, the single-component absorption model, or other model limitations. Both spectral reduced chi-square values are about 1.73, indicating residual tension with the quoted pixel uncertainties under this simple model.

### Leave-one-line-out influence test (2013 prior)

| Omitted transition | ΔBIC, empirical − Gaussian |
|---|---:|
| L10P3 | +0.32 |
| W0Q3 | +1.26 |
| L5R3 | −1.18 |
| L4P3 | −3.15 |
| L2P3 | +1.44 |
| L1P3 | +2.42 |

The corrected range is **−3.15 to +2.42**, and the sign changes depending on which transition is removed. There is no robust preference for either instrumental profile shape.

## Local kernel coverage and resolution

All six line centres lie within 7.5 Å of their associated fine-grid reference centre. Each local kernel has at least 10 distinct input/order contributors, mean profile-weight coverage above 99.5%, and 10th-percentile output-pixel coverage of 1.0.

| Transition | Observed centre (Å) | LSF reference (Å) | Order kernels | Local LSF FWHM (km/s) |
|---|---:|---:|---:|---:|
| L10P3 | 3360.243 | 3362.5 | 10 | 6.136 |
| W0Q3 | 3444.984 | 3437.5 | 25 | 6.012 |
| L5R3 | 3541.866 | 3537.5 | 24 | 6.091 |
| L4P3 | 3593.959 | 3587.5 | 24 | 6.298 |
| L2P3 | 3689.519 | 3687.5 | 45 | 5.916 |
| L1P3 | 3741.310 | 3737.5 | 25 | 6.086 |

The finer local sampling removes the earlier 100 Å-grid mismatch. It does not remove the physical and data-model limitations described here.

## Alternative intrinsic-width prior: Noterdaeme et al. (2007)

An earlier analysis of the same absorber reports a different J=3 Doppler width. Noterdaeme et al. (2007, A&A 474, 393–407, [doi:10.1051/0004-6361:20078021](https://doi.org/10.1051/0004-6361:20078021), Table 5) give b(J=3) = **3.77 ± 0.07 km/s**. Their Section 2 says HE 0027−1836 was observed in 2004 under programmes 073.A-0071 and 074.A-0201, with additional archive data from 072.A-0442. By contrast, the Rahmani et al. (2013) analysis reports 19 exposures from 2010–2012.

The completed ExposureInfo programme audit finds all three Noterdaeme programme roots—072.A-0442, 073.A-0071 and 074.A-0201—in the coadd, with 4, 10 and 4 unique science archive DPs, respectively (2, 3 and 2 OBIDs). The 2007 result is therefore also linked to observing programmes included in this coadd. It is only an **alternative-prior sensitivity test**, not an independent validation dataset. The full programme/DP listing is in [the overlap audit](ESO_SQUAD_UVES_LITERATURE_EXPOSURE_OVERLAP.md).

The follow-on exposure-disjoint test has now been strengthened by rerunning UVES_popler separately on the 27-input 2003–2004 and 57-input 2010–2012 subsets, with archived action history reset so order scaling, rejection/clipping, continuum fitting and native-pixel redispersion are recalculated independently. The successful workflow is [run #2](https://github.com/Prakash-codeMaker/hep-detector-signal-reconstruction/actions/runs/50062463835), artifact ID `17121271455`. No literature b prior is used in these independent subset H₂ fits. Their one-component empirical-versus-Gaussian preference differs between epochs (ΔBIC −3.605 versus +5.386); the two-component results slightly favour the Gaussian in both (+1.786 and +1.226). See [the independent disjoint-epoch report](ESO_SQUAD_UVES_DISJOINT_EPOCH_H2_VALIDATION.md).

The same six line windows, 25 Å LSF references, nuisance parameters and empirical-versus-Gaussian comparison were refitted using b(J=3) = 3.77 ± 0.07 km/s.

| Quantity | Empirical forward LSF | Same-FWHM Gaussian |
|---|---:|---:|
| Fitted intrinsic b (km/s) | 3.7923 | 3.8030 |
| Instrumental scale factor | 0.7203 | 0.7173 |
| Spectral chi-square (prior excluded) | 399.533 | 397.983 |
| Spectral reduced chi-square | 1.71474 | 1.70808 |
| Spectral BIC | 544.011 | 542.460 |

The corrected spectral-only ΔBIC(empirical − Gaussian) is **+1.551**, a small, non-decisive shift toward the Gaussian comparator. The alternative-prior leave-one-line-out ΔBIC range is **−1.40 to +3.43**, and changes sign. The empirical and Gaussian profiles remain indistinguishable for practical purposes.

### Leave-one-line-out influence test (2007 prior)

| Omitted transition | ΔBIC, empirical − Gaussian |
|---|---:|
| L10P3 | +1.42 |
| W0Q3 | +2.70 |
| L5R3 | +1.12 |
| L4P3 | −1.40 |
| L2P3 | +0.51 |
| L1P3 | +3.43 |

The intrinsic-width prior has a much larger effect on the fitted instrumental scale than on the relative model comparison. Under the 2013 prior the empirical/Gaussian scales are 0.878/0.865; under the 2007 prior they become 0.720/0.717. This exposes a strong intrinsic-width–instrumental-width degeneracy. Neither prior supports a meaningful preference for the empirical kernel, and a sub-unity scale should not be treated as a measured correction to the UVES LSF.

The 2007 and 2013 published values differ by 0.43 km/s. Their formal difference is not used as a tension significance because the fit methods, line selections and wavelength calibration differ. The exposure-overlap audit confirms that both cited observing programmes are represented in this coadd, so neither result is an independent prior or validation dataset for the full coadd.

## Conclusion and next steps

The six clean J=3 H₂ profiles provide a useful science-spectrum consistency check where the native-pixel forward LSF has strong contributor coverage. On the finer 25 Å grid, neither the 2013 nor the alternative 2007 intrinsic-width prior produces a robust preference for the empirical non-Gaussian kernel over a same-FWHM Gaussian. The inferred instrumental scale changes substantially with the assumed intrinsic b, and both fits retain spectral reduced chi-square above 1.7. This is **not a successful independent validation of the final science-object LSF**.

Recommended follow-on validation:
- The exposure-disjoint, independently re-reduced epoch test is now complete; its results do not show a robust empirical-kernel advantage over a same-FWHM Gaussian. See [the independent epoch report](ESO_SQUAD_UVES_DISJOINT_EPOCH_H2_VALIDATION.md).
- A fuller Voigt model including weak satellite structure and per-exposure velocity offsets remains a useful sensitivity test; the current two-component Doppler model is a compact diagnostic rather than a complete reproduction of the published absorber fit.
- Seek a genuinely independent high-resolution spectrum or narrow atomic/molecular feature with an intrinsic-width constraint not derived from this same UVES programme.
- Quantify or independently calibrate the transfer between ThAr-lamp and science-object slit illumination before interpreting the ThAr kernel as the definitive science-object LSF.

## Reproduction

- Validation script: `scripts/eso_uves_validate_h2_lsf.py`.
- Workflow: `.github/workflows/eso-uves-h2-lsf-validation.yml`.
- Corrected dual-prior validation run #22: [run](https://github.com/Prakash-codeMaker/hep-detector-signal-reconstruction/actions/runs/50051794043), artifact ID `17113853892`, SHA-256 `41224d00319ae521fc269695a313b258ab1c998230a1579553db7daeeb403359`. Spectral chi-square and BIC exclude the prior penalty.
- Superseded pre-correction dual-prior run #14: [run](https://github.com/Prakash-codeMaker/hep-detector-signal-reconstruction/actions/runs/50051084713), artifact ID `17114472592`; its BIC included the prior penalty and is not used for current conclusions.
- Refined native-pixel forward-model run #33: [run](https://github.com/Prakash-codeMaker/hep-detector-signal-reconstruction/actions/runs/50048497189), artifact ID `17113956366`, SHA-256 `d7249d72aea12c53fbafc04c4a2a3231681dacd2b3dd02d4868e9748510b3557`.
- Machine-readable outputs: `h2_lsf_validation_summary.json`, `h2_clean_line_fits.csv`, and `README.md` in the validation artifact.
- Literature overlap audit: [ESO_SQUAD_UVES_LITERATURE_EXPOSURE_OVERLAP.md](ESO_SQUAD_UVES_LITERATURE_EXPOSURE_OVERLAP.md); executable audit: `scripts/eso_uves_literature_exposure_overlap_audit.py`.
- Independent disjoint-epoch UVES_popler validation: [run #2](https://github.com/Prakash-codeMaker/hep-detector-signal-reconstruction/actions/runs/50062463835), artifact ID `17121271455`.
- Detailed disjoint-epoch H₂ results: [ESO_SQUAD_UVES_DISJOINT_EPOCH_H2_VALIDATION.md](ESO_SQUAD_UVES_DISJOINT_EPOCH_H2_VALIDATION.md).
- Working branch only: `eso-project-f-uves-lsf`; `master` was not modified.
