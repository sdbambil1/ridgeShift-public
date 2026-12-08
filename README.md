# ridgeShift 0.4.2

`ridgeShift` compares Gaussian and binary logistic prediction-model updating strategies when labeled target observations are limited. It makes the adaptation--validation allocation explicit, records candidate eligibility and validation losses, and separates candidate construction, selection, and assessment.

## Start here

- [Install the 0.4.2 source package](publication/ridgeShift_0.4.2_RJournal/ridgeShift_0.4.2.tar.gz)
- [Read the manuscript source](publication/ridgeShift_0.4.2_RJournal/ridgeShift_revised_v042_current_scope.Rmd)
- [Read the rendered manuscript](publication/ridgeShift_0.4.2_RJournal/ridgeShift-current-scope-preview-workflowfit.pdf)
- [Browse the publication materials](publication/ridgeShift_0.4.2_RJournal/)

## Installation

Clone this repository and install the supplied 0.4.2 source archive:

```sh
git clone https://github.com/sdbambil1/ridgeShift-public.git
cd ridgeShift-public
R CMD INSTALL publication/ridgeShift_0.4.2_RJournal/ridgeShift_0.4.2.tar.gz
```

Alternatively, use the source archive linked above with
`install.packages(..., repos = NULL, type = "source")`.
The optional LASSO and Elastic Net methods require `glmnet`.

## Example

The following synthetic Gaussian example is also included in the
[rs_update help page](man/rs_update.Rd).

```r
library(ridgeShift)
set.seed(2001)
sx <- cbind(x1 = sin((1:40)/5), x2 = cos((1:40)/7))
tx <- cbind(x1 = sin((1:40)/6), x2 = cos((1:40)/8))
sy <- 1 + sx[, 1] - 0.3 * sx[, 2] + sin(1:40)/5
ty <- 1.4 + 0.8 * tx[, 1] - 0.3 * tx[, 2] + cos(1:40)/5
fit <- rs_update(sx, sy, tx, ty, allocation = 0.5,
                 lambda = c(0.001, 0.01, 0.1, 1),
                 target_order = 1:40)
summary(fit)
predict(fit, tx[1:3, , drop = FALSE], rule = "G")
```

This illustrates the interface using synthetic observations, not an
independent evaluation on held-out external data.

For further examples, see the [vignettes](vignettes/), [function
documentation](man/) and [version history](NEWS.md).

## Scope

The package supports Gaussian and binary logistic ridge updating, five candidate strategies, fixed adaptation--validation allocations, ordinary and chronological workflows, source-information restrictions, assessment records, and optional fixed-alpha LASSO or Elastic Net estimation through `glmnet`. Count, Gamma, survival, quantile, mixed-effects, tree-based, neural-network, causal, and unlabeled-adaptation workflows are outside the supported scope.

Candidate eligibility depends on the supplied source representation. Missing information and estimation failures are reported explicitly. Rule F selects the smallest validation loss. Rule G is a conservative predictive heuristic: it replaces the source predictor only when the paired validation improvement exceeds its conventional standard error. It is not a significance test or confidence guarantee.

## Reproducibility

The manuscript and package release are versioned together at 0.4.2. The publication directory contains the article source, rendered PDF, bibliography, figures, and supporting materials. The checked package source is also included in the project submission archive.

## License

MIT.