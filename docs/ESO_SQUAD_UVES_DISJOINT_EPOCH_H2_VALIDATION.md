# Disjoint-epoch H₂ LSF cross-validation

**Target:** HE 0027−1836 / J003023−181956  
**Branch:** `eso-project-f-uves-lsf`  
**Validation:** [workflow run #15](https://github.com/Prakash-codeMaker/hep-detector-signal-reconstruction/actions/runs/50061365008)  
**Artifact:** `eso-uves-epoch-split-h2-lsf-validation`, ID `17119962100`  
**Artifact SHA-256:** `baf657345396bca28ab5fd078c4894fefc6e495b3c35a77ae6199ae26f660cfd`  
**Status:** both inherited-weight and independently re-reduced disjoint-epoch tests completed; neither establishes a robust empirical-kernel advantage.

## Purpose and exposure split

Both intrinsic-width datasets used in the full-coadd H₂ consistency test overlap the SQUAD coadd. The provenance audit found all 19 Rahmani et al. (2013) exposure timestamps in programme 185.A-0745 and archive DPs from the three programmes cited by Noterdaeme et al. (2007): 072.A-0442, 073.A-0071 and 074.A-0201. The cross-epoch validation therefore separates the 2003–2004 and 2010–2012 exposure groups and uses the opposite epoch's published intrinsic-width estimate as a training constraint.

- **Archive epoch, 2003–2004:** 27 extracted flux inputs, from programmes 072.A-0442 (6), 073.A-0071 (15), and 074.A-0201 (6). The opposite-epoch intrinsic-width constraint is Rahmani et al. (2013), b(J=3) = 3.34 ± 0.14 km/s.
- **Recent epoch, 2010–2012:** 57 extracted flux inputs from programme 185.A-0745. The opposite-epoch constraint is Noterdaeme et al. (2007), b(J=3) = 3.77 ± 0.07 km/s.

The 2003–2004 and 2010–2012 H₂ pixels and the opposite-epoch literature constraints are non-overlapping by programme/time in this initial split fit. The spectral BIC excludes the Gaussian-prior penalty because it is not an observed spectrum pixel.

## Initial inherited-weight epoch split (historical diagnostic)

The first cross-epoch test reconstructed subset spectra from per-order redispersed fluxes and accepted inverse-variance contributions exported after the full 84-input coadd. It separated the science-exposure and intrinsic-width information, but it **inherited the original full-coadd per-order scales and large-error/sigma-clipping decisions**. It was therefore not an independent UVES_popler reduction. Its one-/two-component results below are retained as a historical diagnostic; the stronger independently re-reduced results follow in the next section.

Each epoch's empirical LSF is sampled on its native-pixel forward-propagated grid, and the comparison holds its own reconstructed LSF scale fixed at 1.0. The Gaussian control has the same local FWHM as the empirical profile.

## Single-component absorption model

A single Doppler component is fitted to the valid clean H₂ J=3 transitions. Each line has independent optical depth, velocity shift and local continuum; intrinsic (b) is shared within an epoch. The empirical profile is compared against a same-FWHM Gaussian.

| Quantity | 2003–2004: empirical | 2003–2004: Gaussian | 2010–2012: empirical | 2010–2012: Gaussian |
|---|---:|---:|---:|---:|
| Valid clean H₂ lines | 6 | 6 | 5 | 5 |
| Observed pixels | 259 | 259 | 213 | 213 |
| Intrinsic (b) (km/s) | 3.1169 | 3.1519 | 3.5531 | 3.5269 |
| Spectral reduced (chi^2) | 2.7548 | 2.7882 | 1.6154 | 1.6382 |
| Spectral BIC | 783.5478 | 791.3666 | 422.7399 | 427.1168 |

(Deltamathrm{BIC}=mathrm{BIC}_{empirical}-mathrm{BIC}_{Gaussian}) is **−7.819** for 2003–2004 and **−4.377** for 2010–2012. Negative values favour the empirical kernel in this one-component model.

The one-component leave-one-line-out range is **−10.409 to +1.613** for the older epoch, so its preference reverses when L2P3 is omitted. The newer epoch's five leave-one-line-out values remain negative, from **−4.566 to −2.889**. The older epoch also has elevated reduced (chi^2) (about 2.75), suggesting that a one-component absorber model does not adequately describe all the line structure.

## Two-component absorption sensitivity

The published Rahmani et al. (2013) analysis considered both one- and two-component Voigt models and reported that the two-component description was marginally favoured by its statistical indicators. This sensitivity check therefore fits two intrinsic Doppler components at a shared separation, with independent line optical depths, line shifts and local continua. No literature intrinsic-width prior is imposed; the instrumental scale remains fixed at 1.0.

| Quantity | 2003–2004: empirical | 2003–2004: Gaussian | 2010–2012: empirical | 2010–2012: Gaussian |
|---|---:|---:|---:|---:|
| Intrinsic (b_1) (km/s) | 1.2827 | 1.3976 | 1.2858 | 1.1593 |
| Intrinsic (b_2) (km/s) | 1.3422 | 1.6172 | 0.7554 | 0.7444 |
| Component separation (km/s) | 4.9906 | 5.0071 | 4.8601 | 4.7745 |
| Spectral reduced (chi^2) | 2.5874 | 2.5830 | 1.3999 | 1.3965 |
| Spectral BIC | 768.1217 | 767.1302 | 409.0910 | 408.4649 |

The two-component (Deltamathrm{BIC}) is **+0.992** for 2003–2004 and **+0.626** for 2010–2012. Both are small and slightly favour the same-FWHM Gaussian. The two-component leave-one-line-out range is **−1.245 to +3.641** for 2003–2004 (sign-changing) and **+0.034 to +0.713** for 2010–2012 (Gaussian favoured for all five omissions).

The kernel-shape preference therefore depends on the intrinsic absorber model: the apparent empirical advantage under the single-component assumption disappears when a second velocity component is allowed. This is evidence against claiming a robust non-Gaussian science-LSF advantage from these H₂ lines.


## Independent epoch-specific UVES_popler reductions

The follow-up experiment has now completed successfully in [workflow run #2](https://github.com/Prakash-codeMaker/hep-detector-signal-reconstruction/actions/runs/50062463835). It creates two **separate UVES_popler v1.00 reductions** rather than partitioning the full-coadd contributions. The subset UPLs retain the input settings but reset `Number_of_actions=0`: the archived action history refers to the original 84-spectrum indexing and caused a segmentation fault when replayed against compactly reindexed subsets. With the stale action history removed, UVES_popler recalculates each subset's own order scaling, large-error rejection, sigma clipping, continuum fitting, native-pixel redispersion and final accepted contribution weights.

**Run output:** artifact `eso-uves-independent-epoch-coadd-lsf-validation`, ID `17121271455`, SHA-256 `632969317c962d96f606f5024c2458fe29894edd358fdf420a115ba9235125c3`.

### Independent native-pixel LSF reconstruction

| Diagnostic | 2003–2004 archive subset | 2010–2012 recent subset |
|---|---:|---:|
| Input extracted spectra | 27 | 57 |
| Final accepted order-to-output-pixel weights | 1,440,553 | 3,656,265 |
| Native-pixel overlap rows exported | 74,727 | 239,336 |
| Native-pixel overlap rows used in kernels | 48,526 | 150,311 |
| Valid wavelength-reference kernels | 84 / 87 | 45 / 47 |
| Median FWHM across valid reference kernels (km/s) | 6.5921 | 6.0185 |
| 16th–84th percentile FWHM (km/s) | 6.3496–7.0286 | 5.8169–6.3760 |
| Median resolving power from FWHM | 45,478 | 49,812 |
| Median input/order kernels per reference wavelength | 6 | 19 |

The older subset's full-grid minimum mean profile-weight coverage is 0.9178 and its minimum 10th-percentile output-pixel coverage is 0.9113; the recent subset's corresponding minima are 0.9976 and 1.0. The older subset has fewer ThAr order kernels per wavelength, so its broader and more variable LSF estimates have visibly lower empirical-profile support. These epoch summaries should not be collapsed into a single instrumental constant or interpreted as a pure temporal change without accounting for their different exposures, order coverage and profile counts.

At the six clean H₂ line references, all local kernels pass the per-pixel coverage threshold. The local line widths are:

| H₂ line | Reference (Å) | 2003–2004 FWHM (km/s) | Older order kernels | 2010–2012 FWHM (km/s) | Recent order kernels |
|---|---:|---:|---:|---:|---:|
| L10P3 | 3362.5 | 6.1390 | 5 | 6.0185 | 18 |
| W0Q3 | 3437.5 | 6.0553 | 7 | 5.9227 | 19 |
| L5R3 | 3537.5 | 6.5052 | 6 | 5.9477 | 19 |
| L4P3 | 3587.5 | 6.7366 | 6 | 5.8187 | 19 |
| L2P3 | 3687.5 | 5.9813 | 11 | 5.7557 | 37 |
| L1P3 | 3737.5 | 6.6105 | 6 | 5.8397 | 19 |

The median H₂-reference FWHM is 6.3221 km/s (R≈47,420) in the older subset and 5.8812 km/s (R≈50,975) in the recent subset. All six recent reference kernels have 100% mean profile-weight coverage and 100% 10th-percentile output-pixel coverage. The older subset's six line references have mean profile-weight coverage between 0.9926 and 0.9978 and 10th-percentile output-pixel coverage of 1.0; its smaller kernel counts (5–11) remain a limitation.

### Science-feature fit with the independent subset spectra

The H₂ fits use the separately reduced subset spectra, the matching subset-specific forward LSFs, **no literature intrinsic-width prior**, and a fixed native instrumental scale of 1.0. The empirical profile is compared to a Gaussian with the same local FWHM. BIC is calculated from observed spectral pixels only.

| Epoch / model | Empirical BIC | Same-FWHM Gaussian BIC | ΔBIC (empirical − Gaussian) | Interpretation |
|---|---:|---:|---:|---|
| 2003–2004, one component | 514.455 | 518.061 | −3.605 | Empirical favoured modestly |
| 2010–2012, one component | 491.666 | 486.280 | +5.386 | Gaussian favoured |
| 2003–2004, two components | 541.509 | 539.723 | +1.786 | Gaussian favoured slightly |
| 2010–2012, two components | 506.640 | 505.414 | +1.226 | Gaussian favoured slightly |

The one-component result is inconsistent between epochs. Its leave-one-line-out ΔBIC range is −4.973 to +0.181 for 2003–2004, changing sign, while all six recent-epoch leave-one-line-out tests favour the Gaussian (ΔBIC +2.957 to +5.688). Allowing two velocity components removes the apparent empirical-kernel advantage in both independently reduced epochs. The two-component differences are small and should be described as slight Gaussian preferences, not strong evidence against all possible non-Gaussian structure.

The independent result therefore does **not** demonstrate a reproducible science-spectrum improvement from the non-Gaussian empirical kernel. It instead shows that the model preference depends on how the absorber's intrinsic velocity structure is represented. The independent reductions resolve the inherited-scaling/clipping limitation of the earlier split test, but they do not address the remaining same-instrument ThAr-versus-science slit-illumination systematic or provide an external sightline/instrument validation.


## Interpretation

1. The first split run removed overlap between the epoch's H₂ pixels and the opposite-epoch literature constraint, but inherited full-coadd scaling and clipping; it should be treated only as a diagnostic.
2. The follow-up separately re-reduced the 27-input and 57-input UPL subsets from scratch, recalculating order scaling, rejection/clipping, continuum, redispersion and final weights for each epoch.
3. In those independent reductions, the one-component model comparison is inconsistent between epochs and the older-epoch leave-one-line-out range changes sign.
4. With two velocity components, the same-FWHM Gaussian is slightly preferred in both independent epoch reductions (ΔBIC +1.786 and +1.226); this does not support a robust empirical non-Gaussian advantage.
5. Both epoch groups remain UVES observations of the same sightline. ThAr lamp illumination may differ from science-object slit illumination, and wavelength-dependent velocity shifts or other epoch-specific systematics remain possible.

**Conclusion:** the independent subset reductions are a stronger disjoint-exposure validation of the reduction pipeline, but the H₂ science-feature comparison does not establish that a non-Gaussian empirical kernel improves the science-spectrum fit over a same-FWHM Gaussian. External science-feature and slit-illumination validation are still required.

## Reproduction

- Split-epoch validation script: `scripts/eso_uves_epoch_split_h2_lsf_validation.py`.
- Workflow: `.github/workflows/eso-uves-epoch-split-validation.yml`.
- Successful run #15: [GitHub Actions](https://github.com/Prakash-codeMaker/hep-detector-signal-reconstruction/actions/runs/50061365008); artifact ID `17119962100`; SHA-256 `baf657345396bca28ab5fd078c4894fefc6e495b3c35a77ae6199ae26f660cfd`.
- The script reporting typo was fixed in commit `26f2d9d34b34fdb54e0e11f7018ceeb8662d7aa7`; run #14 succeeded.
- Independent subset-reduction script: `scripts/eso_uves_independent_epoch_coadd_validation.py`.
- Independent subset-reduction workflow: `.github/workflows/eso-uves-independent-epoch-coadd-validation.yml`; successful run #2: [GitHub Actions](https://github.com/Prakash-codeMaker/hep-detector-signal-reconstruction/actions/runs/50062463835), artifact ID `17121271455`, SHA-256 `632969317c962d96f606f5024c2458fe29894edd358fdf420a115ba9235125c3`.
- Literature reference: Rahmani et al. (2013), [MNRAS 435, 861–878](https://doi.org/10.1093/mnras/stt1356).
- Working branch only: `eso-project-f-uves-lsf`; `master` was not modified.
