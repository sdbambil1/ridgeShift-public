# Synthetic example data

Generated specifically for ridgeShift 0.2.0.

Source sample: 60 synthetic observations.
Target sample: 40 synthetic observations.

Predictors x1 and x2 are independent standard normals.
The outcome y is continuous.

Source conditional mean: 1 + x1 - 0.5*x2.
Target conditional mean: 1.3 + x1 - 0.5*x2.
Independent normal residuals have mean 0 and SD 0.5.

Source and target observations use independent draws.
Seed: 2001.
RNG: L'Ecuyer-CMRG, Inversion, Rejection.

The generator is installed under
reproducibility/generate-example-data.R.

These examples demonstrate an intercept shift.
They are not independent empirical evidence of superiority.

No external dataset was used.
License: MIT, consistent with the package LICENSE.
