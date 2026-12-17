# Literature exposure-overlap audit for the UVES coadd

**Target:** HE 0027-1836 / J003023-181956  
**Branch:** `eso-project-f-uves-lsf`  
**Purpose:** determine whether literature H2 intrinsic-width constraints used in the coadd LSF check are independent of the coadd's input exposures.

## Result

The H2 literature comparisons are **not independent validation** of this coadd.

### Rahmani et al. (2013)

The audit matches all **19 of 19** UTC exposure start times in Table 1 to distinct archive DPs listed in the coadd's `ExposureInfo` table. The matched archive records belong to programme **185.A-0745** and carry a 390-nm central wavelength. The maximum absolute time difference is **0.005 s** (the audit tolerance is 0.02 s); individual matches and OBIDs are in `rahmani2013_exposure_matches.csv`. The full 185.A-0745 programme contributes 38 unique science DPs across 18 OBIDs to this coadd.

Rahmani et al. describe 19 UVES exposures obtained in 2010–2012 under programme 185.A-0745, using the 390+580 nm setup. The exact archive timestamp match establishes that the H2 spectrum used in the consistency fit is drawn from the same observing programme and exposure set represented in the SQUAD coadd.

### Noterdaeme et al. (2007)

Noterdaeme et al. report observations of HE 0027-1836 under programmes **073.A-0071** and **074.A-0201**, supplemented by archival programme **072.A-0442**. All three programme roots are present in the coadd's `ExposureInfo` table:

| Programme | Unique science DPs in coadd | Unique OBIDs |
|---|---:|---:|
| 072.A-0442 | 4 | 2 |
| 073.A-0071 | 10 | 3 |
| 074.A-0201 | 4 | 2 |
| 185.A-0745 | 38 | 18 |

The programme-level provenance match means the 2007 J=3 Doppler-width result must also be treated as an **in-sample prior/sensitivity constraint**, not as an independent validation of this coadd's LSF.

## Consequence for the LSF claim

The existing fine-grid H2 comparison remains useful as a model-consistency exercise: it asks whether an empirical native-pixel-forward-propagated kernel and a same-FWHM Gaussian produce distinguishable fits to the observed H2 absorption. It does not constitute independent validation because both literature constraints are tied to observing programmes already included in the coadd. The comparisons also do not find a robust preference for the empirical non-Gaussian profile.

Do not describe the present H2 work as external or independent validation. The defensible status is:

- **Completed:** empirical ThAr profile extraction; actual UVES_popler order weights and clipping; native-pixel redispersion propagation; H2 fit sensitivity checks; exact literature-programme overlap audit.
- **Not established:** independent science-object LSF validation; a statistically robust non-Gaussian advantage; or a universal slit-illumination correction.
- **Next evidence needed:** a genuinely independent high-resolution spectrum/exposure set for the same narrow feature with a defensible intrinsic-profile constraint, or a strictly disjoint epoch analysis with independent training/validation data and explicit exposure provenance.

## Reproduction

- Audit script: `scripts/eso_uves_literature_exposure_overlap_audit.py`
- Automated workflow: `.github/workflows/eso-uves-literature-overlap-audit.yml` (downloads the refined coadd FITS and regenerates the overlap tables/JSON).
- Workflow: `.github/workflows/eso-uves-literature-overlap-audit.yml`
- FITS source: `weighted_coadd_run/reproduced.fits` from the refined native-pixel workflow.
- Outputs: `rahmani2013_exposure_matches.csv`, `literature_program_overlap_summary.csv`, and `literature_exposure_overlap_audit_summary.json`.
- Successful automated audit: [GitHub Actions run #5](https://github.com/Prakash-codeMaker/hep-detector-signal-reconstruction/actions/runs/50054990111), artifact ID `17116997953`, SHA-256 `ab49b8278d074db8ac4341afafd2849a066cf8ed09ad062ced571fc8d4f0b0f5`.
- This audit is read-only with respect to the source FITS and changes no production data.

## References

- Rahmani et al. (2013), *MNRAS* 435, 861–878, DOI: https://doi.org/10.1093/mnras/stt1356
- Noterdaeme et al. (2007), *A&A* 474, 393–407, DOI: https://doi.org/10.1051/0004-6361:20078021
