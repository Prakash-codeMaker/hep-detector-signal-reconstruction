# ESO Project F UVES SQUAD Voigt experiment

This isolated branch contains a reproducible validation path for the public SQUAD DR1
spectrum of J003023-181956.

- `scripts/eso_astropy_flux_qa.py` checks Phase 3 versus ancillary flux and error arrays.
- `scripts/eso_voigt_joint_fit.py` fits C IV and Mg II doublets jointly with tied
  component kinematics and a Gaussian instrumental line-spread kernel.
- `.github/workflows/eso-project-f-astropy-flux-qa.yml` downloads the ESO products,
  runs provenance QA and executes the fitter.

The experiment is targeted at the published absorber redshift z_abs = 2.402.
Direct equivalent widths are the comparison baseline. Component column densities,
component counts and parameter uncertainties remain exploratory because the fitted
residuals are correlated and the tested profile models are not fully adequate.
