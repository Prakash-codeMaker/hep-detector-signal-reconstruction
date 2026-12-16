#!/usr/bin/env python3
"""Independent Astropy QA of ESO SQUAD Phase-3 and ancillary spectrum arrays."""
from __future__ import annotations
import json
from pathlib import Path
import numpy as np
from astropy.io import fits

ROOT = Path(".")
P3 = ROOT / "uves_products/J003023-181956.fits"
ANC = ROOT / "uves_products/J003023-181956/J003023-181956.fits"
OUT = ROOT / "astropy_flux_qa.json"
Z = 2.402
C = 299792.458
LINES = {"CIV": [1548.1949, 1550.7700], "MgII": [2796.3552, 2803.5325]}

with fits.open(P3, memmap=True) as hdus:
    tab = next(h for h in hdus if getattr(getattr(h, "data", None), "names", None)
               and {"WAVE", "FLUX", "ERR"}.issubset(set(h.data.names)))
    column_names = column_names
    row = tab.data[0]
    wave = np.asarray(row["WAVE"]).squeeze().astype(float)
    p3_flux = np.asarray(row["FLUX"]).squeeze().astype(float)
    p3_err = np.asarray(row["ERR"]).squeeze().astype(float)
    p3_cont = np.asarray(row["CONTINUUM"]).squeeze().astype(float)
    p3_status = np.asarray(row["STATUS"]).squeeze()
    p3_npclip = np.asarray(row["NPACLIP"] if "NPACLIP" in tab.data.names else row["NPACLiP"] if "NPACLiP" in tab.data.names else row["NPBCLIP"]).squeeze()
    p3_header = dict(hdus[0].header)
    resolving_power = float(hdus[0].header.get("SPEC_RES", 54935.86278551532))

with fits.open(ANC, memmap=True) as hdus:
    anc = np.asarray(hdus[0].data).squeeze().astype(float)
    hdr = hdus[0].header
    if anc.ndim != 2:
        raise RuntimeError(f"Ancillary primary array is not 2-D: {anc.shape}")
    if anc.shape[0] == 9:
        planes = anc
    elif anc.shape[1] == 9:
        planes = anc.T
    else:
        raise RuntimeError(f"Cannot identify nine UP_ARR arrays in shape {anc.shape}")
    expected = planes[2]
    anc_flux = planes[0]
    anc_err = planes[1]
    anc_status = planes[4]
    anc_np_after = planes[6]
    ancillary_wave = 10 ** (float(hdr["CRVAL1"]) + np.arange(anc.shape[1]) * float(hdr["CD1_1"]))

if not (len(wave) == len(p3_flux) == len(anc_flux) == len(ancillary_wave)):
    raise RuntimeError("Array lengths are inconsistent")
finite_pair = np.isfinite(p3_flux) & np.isfinite(anc_flux)
diff = p3_flux[finite_pair] - anc_flux[finite_pair]
corr = float(np.corrcoef(p3_flux[finite_pair], anc_flux[finite_pair])[0, 1])
metrics = {
    "phase3_file_bytes": P3.stat().st_size,
    "ancillary_file_bytes": ANC.stat().st_size,
    "phase3_hdu_table_columns": list(tab.data.names),
    "phase3_n_pixels": int(len(wave)),
    "ancillary_shape": list(anc.shape),
    "wavelength_max_abs_difference_A": float(np.nanmax(np.abs(wave - ancillary_wave))),
    "phase3_flux_median": float(np.nanmedian(p3_flux)),
    "ancillary_flux_median": float(np.nanmedian(anc_flux)),
    "phase3_flux_ancillary_flux_median_abs_difference": float(np.nanmedian(np.abs(diff))),
    "phase3_flux_ancillary_flux_mean_abs_difference": float(np.nanmean(np.abs(diff))),
    "phase3_flux_ancillary_flux_pearson_r": corr,
    "phase3_flux_ancillary_flux_fraction_equal_1e-8": float(np.mean(np.abs(diff) < 1e-8)),
    "phase3_err_median": float(np.nanmedian(p3_err)),
    "ancillary_formal_err_median": float(np.nanmedian(anc_err)),
    "ancillary_expected_fluctuation_median": float(np.nanmedian(expected)),
    "phase3_status_value_counts": {str(int(k)): int(v) for k, v in zip(*np.unique(p3_status, return_counts=True))},
    "ancillary_status_value_counts": {str(int(k)): int(v) for k, v in zip(*np.unique(anc_status, return_counts=True))},
    "nominal_resolving_power": resolving_power,
    "transitions": {},
}
valid_p3 = (p3_status == 1) & (p3_npclip > 0) & np.isfinite(p3_flux) & np.isfinite(p3_err) & (p3_err > 0)
valid_anc = (anc_status == 1) & (anc_np_after > 0) & np.isfinite(anc_flux) & np.isfinite(expected) & (expected > 0)
for ion, rests in LINES.items():
    centres = [r * (1 + Z) for r in rests]
    midpoint = sum(centres) / 2
    ion_report = []
    for j, (rest, centre) in enumerate(zip(rests, centres)):
        lo = centre * (1 - 300 / C)
        hi = centre * (1 + 300 / C)
        if j == 0:
            hi = min(hi, midpoint)
        else:
            lo = max(lo, midpoint)
        m = (wave >= lo) & (wave <= hi)
        def ew_for(flux, valid):
            mm = m & valid & np.isfinite(flux)
            if mm.sum() < 3:
                return {"n": int(mm.sum()), "EW_rest_A": None}
            ew = float(np.trapz(1 - flux[mm], wave[mm]) / (1 + Z))
            return {"n": int(mm.sum()), "EW_rest_A": ew,
                    "median_flux": float(np.nanmedian(flux[mm]))}
        ion_report.append({
            "rest_wavelength_A": rest,
            "observed_centre_A": centre,
            "window_A": [float(lo), float(hi)],
            "phase3_flux": ew_for(p3_flux, valid_p3),
            "ancillary_flux": ew_for(anc_flux, valid_anc),
            "median_phase3_ERR": float(np.nanmedian(p3_err[m & valid_p3])),
            "median_ancillary_expected_fluctuation": float(np.nanmedian(expected[m & valid_anc])),
        })
    metrics["transitions"][ion] = ion_report
OUT.write_text(json.dumps(metrics, indent=2, allow_nan=False))
print("ASTROPY_SQUAD_FLUX_QA=" + json.dumps(metrics, allow_nan=False))
