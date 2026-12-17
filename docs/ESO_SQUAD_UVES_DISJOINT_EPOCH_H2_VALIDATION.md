# Disjoint-epoch H₂ LSF cross-validation

**Target:** HE 0027−1836 / J003023−181956  
**Branch:** `eso-project-f-uves-lsf`  
**Validation:** [workflow run #15](https://github.com/Prakash-codeMaker/hep-detector-signal-reconstruction/actions/runs/50061365008)  
**Artifact:** `eso-uves-epoch-split-h2-lsf-validation`, ID `17119962100`  
**Artifact SHA-256:** `baf657345396bca28ab5fd078c4894fefc6e495b3c35a77ae6199ae26f660cfd`  
**Status:** disjoint-exposure cross-validation completed; model-choice sensitivity shows no robust empirical-kernel advantage.

## Purpose and exposure split

Both intrinsic-width datasets used in the full-coadd H₂ consistency test overlap the SQUAD coadd. The provenance audit found all 19 Rahmani et al. (2013) exposure timestamps in programme 185.A-0745 and archive DPs from the three programmes cited by Noterdaeme et al. (2007): 072.A-0442, 073.A-0071 and 074.A-0201. The cross-epoch validation therefore separates the 2003–2004 and 2010–2012 exposure groups and uses the opposite epoch's published intrinsic-width estimate as a training constraint.

- **Archive epoch, 2003–2004:** 27 extracted flux inputs, from programmes 072.A-0442 (6), 073.A-0071 (15), and 074.A-0201 (6). The opposite-epoch intrinsic-width constraint is Rahmani et al. (2013), (b(J=3)=3.34pm0.14) km/s.
- **Recent epoch, 2010–2012:** 57 extracted flux inputs from programme 185.A-0745. The opposite-epoch constraint is Noterdaeme et al. (2007), (b(J=3)=3.77pm0.07) km/s.

The 2003–2004 and 2010–2012 H₂ pixels and the opposite-epoch literature constraints are non-overlapping by programme/time. The spectral BIC excludes the Gaussian-prior penalty because it is not an observed spectrum pixel.

## Important reduction limitation

This run reconstructs the epoch spectra from per-order redispersed fluxes and accepted inverse-variance contributions exported after the full 84-input coadd. It therefore separates the science-exposure and intrinsic-width information, but it **inherits the original full-coadd per-order scales and large-error/sigma-clipping decisions**. It is not yet an independent UVES_popler reduction of each epoch. That distinction matters for a rigorous LSF validation.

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

## Interpretation

1. The data split removes direct overlap between the epoch's H₂ pixels and the opposite-epoch published (b) constraint.
2. It does not remove the inherited full-coadd scale/clipping decisions, because these spectra were reconstructed from the full-run accepted order contributions.
3. The one-component fit favours the empirical profile, but this result is not robust in the older epoch under leave-one-line-out testing.
4. The two-component fit removes that apparent advantage in both epochs; the same-FWHM Gaussian is slightly preferred.
5. Both epoch groups use UVES observations of the same sightline. ThAr lamp illumination may still differ from the science-object slit illumination, and wavelength-dependent velocity shifts or other epoch-specific systematics remain possible.

**Conclusion:** this is a useful disjoint-exposure model-sensitivity check, not final independent validation. It does not establish that a non-Gaussian empirical kernel improves the science-spectrum fit over a same-FWHM Gaussian.

## Reproduction

- Split-epoch validation script: `scripts/eso_uves_epoch_split_h2_lsf_validation.py`.
- Workflow: `.github/workflows/eso-uves-epoch-split-validation.yml`.
- Successful run #15: [GitHub Actions](https://github.com/Prakash-codeMaker/hep-detector-signal-reconstruction/actions/runs/50061365008); artifact ID `17119962100`; SHA-256 `baf657345396bca28ab5fd078c4894fefc6e495b3c35a77ae6199ae26f660cfd`.
- The script reporting typo was fixed in commit `26f2d9d34b34fdb54e0e11f7018ceeb8662d7aa7`; run #14 succeeded.
- Stronger follow-up: `scripts/eso_uves_independent_epoch_coadd_validation.py` and `.github/workflows/eso-uves-independent-epoch-coadd-validation.yml` independently rerun the two subset UPLs with action history reset, recalculating per-order scales, clipping, continuum and native overlap weights. That workflow is still being validated; no results from it are included here.
- Literature reference: Rahmani et al. (2013), [MNRAS 435, 861–878](https://doi.org/10.1093/mnras/stt1356).
- Working branch only: `eso-project-f-uves-lsf`; `master` was not modified.
