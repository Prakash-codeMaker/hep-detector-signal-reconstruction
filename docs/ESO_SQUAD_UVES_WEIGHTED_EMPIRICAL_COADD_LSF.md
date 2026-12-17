# Weighted empirical coadd LSF reconstruction

**Target:** J003023-181956 (SQUAD DR1 archive target label: he0027m1836)  
**Working branch:** `eso-project-f-uves-lsf`  
**Run date:** 2026-12-17  
**Status:** weight-aware empirical ThAr mixture reproduced; exact final coadd response remains a forward-modelling task.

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

## Interpretation and limitations

This is a **weight-aware mixture of empirical extracted ThAr profiles**, tied to the actual final accepted UVES_popler order-level contribution weights. It is substantially more informative than averaging exposure resolving powers or using the scalar `ArcResolPower` field.

It is not yet the exact effective LSF of the final science coadd:
1. The empirical profile has not yet been forward-convolved through the full native-pixel integration and fractional pixel-overlap redispersion operator on the output wavelength grid. The current mixture accumulates order weights across 100 Å bands rather than constructing a separate kernel at every output pixel.
2. ThAr lamp illumination and science-object illumination of the slit/extraction can differ.
3. Sparse bands, particularly at the reddest edge, have low line/order counts even when their normalized order-weight coverage is high.
4. Independent validation against unresolved or intrinsically narrow science features is still required.

The next scientific milestone is to propagate each empirical native-pixel profile through the exact UVES_popler redispersion operator, combine those propagated profiles with the output-pixel contributor weights and clipping state, and test the resulting kernel against independent narrow science features.

## Reproduction references

- Profile extraction workflow run #19: https://github.com/Prakash-codeMaker/hep-detector-signal-reconstruction/actions/runs/49999963962  
  Artifact ID: `17090966164`; SHA-256: `f2c0af56d6340b9244a806c6d18af45063e358983706b2b444c73cb70c537b7f`.
- Weighted coadd workflow run #15: https://github.com/Prakash-codeMaker/hep-detector-signal-reconstruction/actions/runs/50000510430  
  Artifact ID: `17091806069`; SHA-256: `bd3d8adbd0fd6b727a3119b8e7ddb47a662900e9262f4c322dc4f13609f863aa`.
- Main profile script: `scripts/eso_uves_empirical_lsf_profiles.py`.
- Weighted reproduction script: `scripts/eso_uves_reproduce_weighted_coadd.py`.
- Weighted workflow: `.github/workflows/eso-uves-weighted-coadd-reproduction.yml`.
- The work remains on `eso-project-f-uves-lsf`; `master` was not modified.
