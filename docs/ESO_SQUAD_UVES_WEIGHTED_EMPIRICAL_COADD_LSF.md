# Weighted empirical coadd LSF reconstruction

**Target:** J003023-181956 (SQUAD DR1 archive target label: he0027m1836)  
**Working branch:** `eso-project-f-uves-lsf`  
**Run date:** 2026-12-17  
**Status:** native-pixel forward-propagated empirical ThAr response reconstructed on a 25 Å grid over 3300–3800 Å (100 Å elsewhere); independent epoch-specific UVES_popler subset reductions and H₂ model-sensitivity checks are complete. No reproducible science-spectrum advantage over a same-FWHM Gaussian has been established. External science-feature and slit-illumination validation remain open.

## What was reconstructed

The original final-spectrum UPL identifies 84 input spectra. The archived reduction products provide the matching flux, error, WPol and ThAr products, including pixel-level extracted arc spectra and fitted line tables.

The full coadd was rerun with the upstream [UVES_popler v1.00 source](https://github.com/MTMurphy77/UVES_popler/tree/v1.00), pinned at commit `ce6da538b8ca5fcc1b6f272b606b9e86cb2b05d9`. The relevant code path for this UPL is:

`UVES_redispers` → `UVES_combine_region` → `UVES_combine_nocont`

The contribution exporter was inserted after all continuous regions had been combined. It records only order pixels that remain accepted after the reducer's order scaling, large-error filtering and sigma clipping. Each accepted contribution has inverse-variance weight

`w = 1 / rder^2`

where `rder` is the final redispersed statistical error for that order pixel. The per-output-pixel fractions are normalized by the sum of accepted weights at that output pixel.

## Pixel-profile extraction and order identity

All 84 UPL inputs have complete flux/error/WPol/ThAr products. The expanded-profile run extracted 41,357 line profiles with valid image coordinates; 33,034 passed the isolation, signal-to-noise and width criteria. This is 11,991 B-chip, 12,339 L-chip and 8,704 U-chip profiles.

The profile extraction uses:
- WPol detector image coordinates `X-1` and `Y-1` to sample the corresponding ThAr image.
- A separate reducer-order mapping from the physical WPol `ORDER` field using the wavelength-product `FABSORD` and `LABSORD` history values:
  `order_index = (round(ORDER) - FABSORD) * sign(LABSORD - FABSORD)`.
- A ±12-pixel profile window, background samples beginning at |pixel offset| = 9.5, minimum nearest-line separation of 14 pixels, S/N ≥ 10, and empirical FWHM between 0.6 and 8 pixels.
- Velocity-space resampling on −50 to +50 km/s in 0.5 km/s steps; profiles are grouped by input, chip, reducer order and 100 Å wavelength band.

The physical-order mapping was checked for all 41,357 diagnostics: **zero mismatches** between the formula-derived UVES_popler order index and the sampled detector row index in this dataset. They are retained as distinct fields in the output; their equality is an observed property of these products, not an assumed identity.

The measured empirical-to-WPol Gaussian-equivalent FWHM ratio differs by chip:
- B: median 1.112 (16th–84th percentile: 1.035–1.187).
- L: median 1.237 (1.153–1.325).
- U: median 1.210 (1.122–1.307).

Thus the empirical pixel profiles are not being forced to match WPol's Gaussian width parameter.

## Final order weights and coadd reproduction

The successful instrumented run exported **4,426,266 accepted order-to-output-pixel contribution records** covering **280,144 output pixels**.

- The maximum absolute residual of the normalized contribution fractions from one is **2.20 × 10⁻¹²**.
- Median contributors per output pixel: 11; maximum: 54.
- Distinct input/order/100 Å weight groups: 3,151.

The reproduced FITS has the same HDU structure and dimensions as the archived coadd. The 391-row `CombinedSpecInfo` columns `Wavelength`, `NomResolPower` and `ArcResolPower` match exactly. The seven wavelength-coverage intervals differ by at most 3.64 × 10⁻¹² Å. The 84-row `ExposureInfo` archive IDs, wavelength-calibration archive IDs and input filenames match exactly; the only exact text-field difference is the local staged `FilePathEnd`. The primary numerical spectrum array is not bitwise identical (maximum absolute difference 0.006658 over 2,555,118 values), so this is a close numerical reproduction, not a claim of byte-for-byte identity.

## Weight-aware empirical mixture

For each 100 Å band, each order's median empirical ThAr profile is normalized and mixed using that order's accumulated normalized contribution weight from the output pixels in that band. Bands are reported only when at least 90% of the band's accepted order-weight mass has a matching empirical order kernel.

**71 of 75 weighted wavelength bands** meet that coverage threshold. Their represented kernel-weight coverage ranges from 0.9105 to 1.0 (median 1.0). Four bands are excluded for insufficient profile-weight coverage: 8400–8500 Å (0.819), 8500–8600 Å (0.783), 10000–10100 Å (0.881), and 10200–10300 Å (0.575).

Across the 71 reported bands:
- FWHM: median **6.333 km/s**, 16th–84th percentile **6.041–6.588 km/s**.
- FWHM-derived resolving power: median **47,335**, 16th–84th percentile **45,508–49,627**.
- Velocity-profile standard deviation: median **2.760 km/s**, 16th–84th percentile **2.385–3.804 km/s**.
- Integrated profile area at |v| ≥ 10 km/s: median **0.645%**, 16th–84th percentile **0.222–2.749%**.

The wing statistic is sensitive to sparse bands. For the 37 bands with at least 100 accepted line profiles and at least 10 order kernels, median FWHM is 6.285 km/s (16th–84th percentile 5.831–6.353 km/s), and median |v| ≥ 10 km/s area is 0.448% (0.154–1.197%). In contrast, the 10300–10400 Å band has one order kernel based on one line and a 28.1% wing fraction; 10400–10500 Å is also based on a single order/line. These sparse bands should not be interpreted as reliable broad-wing measurements.

Compared with the earlier ±6-pixel extraction, the common-band median FWHM is stable (6.370 → 6.333 km/s; less than 1% change), while the median |v| ≥ 10 km/s fraction increases from 0.050% to 0.645%. This supports the concern that the narrower extraction window understated the empirical wings.

## Baseline native-pixel forward propagation (100 Å reference grid)

The first weight-aware product above mixed the empirical order kernels after aggregating order weights over 100 Å bands. That was a useful intermediate result, but it did not yet apply the redispersion operator to each empirical profile.

The follow-on run instruments the upstream `UVES_redispers.c` loop itself. For every contributing native science pixel, it exports the exact overlap fraction `fr = 1 - sfr - efr` used by UVES_popler, together with its native wavelength and pre-order-scale error. The forward model evaluates the appropriate input/chip/order empirical ThAr kernel at each native-pixel wavelength and forms the within-order redispersed response with the same `fr / error²` coefficients used by the reducer. It then combines those order responses with the final accepted, post-scaling and post-clipping order weights exported from `UVES_combine_region`.

The resulting profiles are sampled on the released coadd pixel grid over ±50 km/s around each 100 Å reference centre. This is a native-pixel forward-propagated empirical response at those reference wavelengths; it is not a different kernel for every coadd pixel across the full spectrum.

The successful forward-model run exported 217,755 native-pixel overlap records, used 130,989 of them in profiles with matching empirical kernels, and covered 5,539 output pixels across 72 reference wavelengths. Of the 72 reference wavelengths, 69 passed the automated coverage and grid-continuity checks; 5750, 6750 and 8450 Å were rejected for insufficient empirical-profile weight coverage.

For a conservative summary, restrict the 69 accepted samples to those with at least 10 distinct input/order kernel contributors and at least 90% minimum output-pixel profile-weight coverage. This leaves 20 wavelengths from 3350 to 6650 Å. Across these 20 samples:
- FWHM: median **6.368 km/s**, 16th–84th percentile **5.942–6.446 km/s**.
- FWHM-derived resolving power: median **47,075**, 16th–84th percentile **46,505–50,454**.
- Velocity-profile standard deviation: median **2.373 km/s**, 16th–84th percentile **2.305–2.509 km/s**.
- Integrated area in the separate blue and red wings beyond |v − centroid| = 10 km/s: median **0.103%**, 16th–84th percentile **0.031–0.149%**.

The conservative selection intentionally excludes bands whose numerical kernel has too few empirical input/order kernels, even when the coadd itself has good output-pixel weight coverage. On the 20 wavelengths shared with the earlier 100 Å weight-only mixture, the forward-propagated median FWHM is 6.368 km/s versus 6.309 km/s for the band-weighted mixture, a median increase of approximately 1.84%. This modest difference is the measured effect of passing the empirical profile samples through the native-pixel redispersion operator before final mixing. Many redder wavelengths have only three or fewer independent input/order profile kernels; their widths and particularly their wing fractions should be treated as exploratory, not as equally well constrained. The full per-wavelength table and sampled profiles are retained in the workflow artifact.

## Fine wavelength sampling around the H₂ features

The H₂ science-line test initially used 100 Å reference centres. To avoid assigning a local LSF tens of Å away from an absorption line, the native-pixel exporter and Python weight grouping were extended to use **25 Å reference spacing from 3300 to 3800 Å** while retaining the original 100 Å spacing elsewhere. The reference centre is calculated from the coadd output wavelength in both the C overlap exporter and the Python contribution-weight grouping, so the selected samples remain aligned to the actual UVES_popler output pixels.

The successful refined forward-model run is [workflow run #33](https://github.com/Prakash-codeMaker/hep-detector-signal-reconstruction/actions/runs/50048497189), artifact ID `17113956366`, SHA-256 `d7249d72aea12c53fbafc04c4a2a3231681dacd2b3dd02d4868e9748510b3557`. It exported **314,103 native-pixel overlap records**, used **163,826** with matching empirical order kernels, and covered **6,695 output pixels** across **87 reference wavelengths**. **83 of 87** references passed the automated forward-kernel, coverage and grid-continuity checks; four were rejected. The reproduced FITS completed its structural/numerical comparison with the archived coadd.

Within 3300–3800 Å there are 20 fine-grid references; 19 have valid forward kernels. Restricting to samples with at least 10 distinct input/order kernels and at least 90% 10th-percentile output-pixel profile-weight coverage leaves **18 well-supported wavelength samples**. Their summary is:

- FWHM: median **6.164 km/s**, 16th–84th percentile **5.966–6.375 km/s**.
- FWHM-derived resolving power: median **48,633**, 16th–84th percentile **47,023–50,251**.
- Velocity-profile standard deviation: median **2.990 km/s**, 16th–84th percentile **2.776–3.523 km/s**.
- Integrated area in the separate blue and red wings beyond |v − centroid| = 10 km/s: median **0.698%**, 16th–84th percentile **0.328–1.425%**.
- Median mean native-profile weight coverage is **0.9985**; the 10th-percentile output-pixel coverage is **1.0** for all 18 selected samples.

The six H₂ line centres now use local reference wavelengths between 2.0 and 7.5 Å from each line centre, rather than the previous up-to-44 Å separation on the 100 Å grid. Their local kernels have 10–45 distinct input/order contributors, mean coverage from 0.9956 to 0.9988, and 10th-percentile output-pixel coverage of 1.0. Individual line references, local FWHM values and contributor counts are recorded in [ESO_SQUAD_UVES_H2_LSF_VALIDATION.md](ESO_SQUAD_UVES_H2_LSF_VALIDATION.md).

The finer-grid H₂ fit uses 259 observed spectral pixels and 26 fitted parameters. The literature intrinsic-width value regularizes the fit, but its penalty is excluded from spectral chi-square, reduced chi-square and BIC because it is not an observed spectral pixel.

With the Rahmani et al. (2013) prior b(J=3) = 3.34 ± 0.14 km/s, the empirical fit gives b = 3.3768 km/s, instrumental scale 0.8778, spectral reduced chi-square 1.72569 and spectral BIC 546.563. The same-FWHM Gaussian gives b = 3.4111 km/s, scale 0.8654, reduced chi-square 1.72544 and BIC 546.504. The corrected data-only ΔBIC(empirical − Gaussian) is **+0.059**, effectively zero and very slightly favouring the Gaussian comparator. Leave-one-line-out ΔBIC ranges from **−3.15 to +2.42** and changes sign.

An alternative-prior sensitivity fit uses Noterdaeme et al. (2007), Table 5, b(J=3) = 3.77 ± 0.07 km/s. Under this prior, the empirical fit gives b = 3.7923 km/s, instrumental scale 0.7203, spectral reduced chi-square 1.71474 and BIC 544.011; the Gaussian fit gives b = 3.8030 km/s, scale 0.7173, reduced chi-square 1.70808 and BIC 542.460. The corrected data-only ΔBIC is **+1.551**, a small, non-decisive shift toward the Gaussian comparator. Leave-one-line-out ΔBIC ranges from **−1.40 to +3.43** and changes sign. The instrumental scale changes markedly between the 2013 and 2007 priors, demonstrating strong coupling to the assumed intrinsic H₂ width.

The exact literature-provenance audit is now complete. All 19 Rahmani et al. (2013) Table 1 exposure start times match distinct archive DPs in the coadd under programme 185.A-0745. The coadd also contains archive DPs from all three programmes cited by Noterdaeme et al. (2007): 072.A-0442, 073.A-0071 and 074.A-0201. Therefore neither published intrinsic-width result is an independent prior for this coadd. Neither fit comparison gives a meaningful empirical-kernel advantage. The 19 timestamp matches agree within 0.005 s, and the complete audit is [workflow run #5](https://github.com/Prakash-codeMaker/hep-detector-signal-reconstruction/actions/runs/50054990111), artifact ID `17116997953`. See [ESO_SQUAD_UVES_H2_LSF_VALIDATION.md](ESO_SQUAD_UVES_H2_LSF_VALIDATION.md) and [ESO_SQUAD_UVES_LITERATURE_EXPOSURE_OVERLAP.md](ESO_SQUAD_UVES_LITERATURE_EXPOSURE_OVERLAP.md) for the full provenance and fit results.

A disjoint-epoch H₂ test was then run using 2003–2004 and 2010–2012 programme groups with opposite-epoch intrinsic-width constraints. The apparent empirical-kernel preference in the one-component fits (ΔBIC −7.82 and −4.38) disappears when a two-component absorber model is used (ΔBIC +0.99 and +0.63, slightly favouring the Gaussian control). The older-epoch one-component leave-one-line-out result also changes sign. These split spectra still inherit scale and clipping decisions from the full coadd, so this is a model-sensitivity check rather than an independent reduction. Full values and limitations are documented in [ESO_SQUAD_UVES_DISJOINT_EPOCH_H2_VALIDATION.md](ESO_SQUAD_UVES_DISJOINT_EPOCH_H2_VALIDATION.md).

## Interpretation and limitations

This is a **weight-aware mixture of empirical extracted ThAr profiles**, tied to the actual final accepted UVES_popler order-level contribution weights. It is substantially more informative than averaging exposure resolving powers or using the scalar `ArcResolPower` field.

It is not yet the exact effective LSF of the final science coadd:
1. The native-pixel overlap and inverse-variance redispersion coefficients are included explicitly. The H₂ interval is sampled at 25 Å reference centres, while the rest of the spectrum remains at 100 Å. The response is still not calculated at every output pixel across the full spectrum.
2. ThAr lamp illumination and science-object illumination of the slit/extraction can differ.
3. Sparse bands, particularly at the reddest edge, have low line/order counts even when their normalized order-weight coverage is high.
4. The full-coadd literature-prior H₂ checks are in-sample because both cited papers overlap the coadd. The independent epoch-specific subset reductions provide a stronger disjoint-exposure check, but the one-component ΔBIC changes sign between epochs and the two-component fits slightly favour the Gaussian in both. Thus there is no robust empirical-kernel advantage. External science-feature and science-versus-ThAr slit-illumination validation are still required.

The literature-informed check uses the six J=3 H₂ transitions marked CLEAN by Rahmani et al. (2013). Their published single-component analysis gives b(J=3) = 3.34 ± 0.14 km/s. On the refined 25 Å grid, the 259-pixel fit gives b = 3.3768 km/s with the empirical forward LSF and b = 3.4111 km/s with the Gaussian comparator. With the 2007 alternative prior, the corresponding fits give b = 3.7923 and 3.8030 km/s. In both cases the spectral-only ΔBIC is small (+0.059 and +1.551, respectively), and leave-one-line-out results change sign. Spectral reduced chi-square remains about 1.71–1.73, and the inferred instrumental scale is prior-dependent. This is a useful consistency check, **not an independent validation of a non-Gaussian LSF advantage**. The two literature values and their possible exposure overlap are discussed in [ESO_SQUAD_UVES_H2_LSF_VALIDATION.md](ESO_SQUAD_UVES_H2_LSF_VALIDATION.md).

The inherited-weight epoch-split test is complete, and the stronger independent reduction experiment has also succeeded: [workflow run #2](https://github.com/Prakash-codeMaker/hep-detector-signal-reconstruction/actions/runs/50062463835), artifact ID `17121271455`. The 2003–2004 and 2010–2012 subset UPLs were separately rerun with archived action history reset, so each recalculates its own order scaling, large-error rejection, sigma clipping, continuum fit, native redispersion and final accepted order weights. On the six H₂ lines, the median local FWHM is 6.322 km/s in the archive subset and 5.881 km/s in the recent subset; the older subset has fewer empirical order kernels per line. In no-prior science fits, one-component ΔBIC(empirical−Gaussian) is −3.605 for the older epoch but +5.386 for the recent epoch, while two-component ΔBIC is +1.786 and +1.226 respectively. The one-component preference is therefore epoch/model dependent, and the two-component comparison slightly favours the Gaussian in both subsets. Full results are in [ESO_SQUAD_UVES_DISJOINT_EPOCH_H2_VALIDATION.md](ESO_SQUAD_UVES_DISJOINT_EPOCH_H2_VALIDATION.md). These are same-instrument/same-sightline subset tests; independent high-resolution data or a defensible science-versus-ThAr slit-illumination transfer is still required before claiming a validated science-object LSF.

## Reproduction references

- Profile extraction workflow run #19: https://github.com/Prakash-codeMaker/hep-detector-signal-reconstruction/actions/runs/49999963962  
  Artifact ID: `17090966164`; SHA-256: `f2c0af56d6340b9244a806c6d18af45063e358983706b2b444c73cb70c537b7f`.
- Baseline 100 Å native-pixel forward-model workflow run #20: https://github.com/Prakash-codeMaker/hep-detector-signal-reconstruction/actions/runs/50043601159
  Artifact ID: `17110518352`; SHA-256: `6686d6ff990bedf3022cfd7290182845c754cdb35431c4d8f29784013abe1f1a`.
- Refined native-pixel forward-model workflow run #33: https://github.com/Prakash-codeMaker/hep-detector-signal-reconstruction/actions/runs/50048497189
  Artifact ID: `17113956366`; SHA-256: `d7249d72aea12c53fbafc04c4a2a3231681dacd2b3dd02d4868e9748510b3557`.
- Fine-grid H₂ consistency validation run #11: https://github.com/Prakash-codeMaker/hep-detector-signal-reconstruction/actions/runs/50049665995
  Artifact ID: `17115430409`; SHA-256: `e1082185f9e27d6f26bbd9f916115b2ce2febfb4f5a18981bc1a6b1081d13ee7`.
- Corrected dual-prior H₂ validation run #22: https://github.com/Prakash-codeMaker/hep-detector-signal-reconstruction/actions/runs/50051794043
  Artifact ID: `17113853892`; SHA-256: `41224d00319ae521fc269695a313b258ab1c998230a1579553db7daeeb403359`. BIC and reduced chi-square use spectral pixels only; the prior penalty is excluded.
- Superseded pre-correction dual-prior run #14: https://github.com/Prakash-codeMaker/hep-detector-signal-reconstruction/actions/runs/50051084713
  Artifact ID: `17114472592`; BIC included the prior penalty and is not used for current conclusions.
- Weighted coadd workflow run #15: https://github.com/Prakash-codeMaker/hep-detector-signal-reconstruction/actions/runs/50000510430  
  Artifact ID: `17091806069`; SHA-256: `bd3d8adbd0fd6b727a3119b8e7ddb47a662900e9262f4c322dc4f13609f863aa`.
- Main profile script: `scripts/eso_uves_empirical_lsf_profiles.py`.
- Weighted reproduction script: `scripts/eso_uves_reproduce_weighted_coadd.py`.
- Weighted workflow: `.github/workflows/eso-uves-weighted-coadd-reproduction.yml`.
- Literature provenance audit: [ESO_SQUAD_UVES_LITERATURE_EXPOSURE_OVERLAP.md](ESO_SQUAD_UVES_LITERATURE_EXPOSURE_OVERLAP.md); executable audit: `scripts/eso_uves_literature_exposure_overlap_audit.py`.
- Independent epoch-reduction workflow run #2: [GitHub Actions](https://github.com/Prakash-codeMaker/hep-detector-signal-reconstruction/actions/runs/50062463835), artifact ID `17121271455`, SHA-256 `632969317c962d96f606f5024c2458fe29894edd358fdf420a115ba9235125c3`.
- Independent epoch validation report: [ESO_SQUAD_UVES_DISJOINT_EPOCH_H2_VALIDATION.md](ESO_SQUAD_UVES_DISJOINT_EPOCH_H2_VALIDATION.md).
- The work remains on `eso-project-f-uves-lsf`; `master` was not modified.
