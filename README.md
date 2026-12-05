# ridgeShift 0.4.2

`ridgeShift` compares Gaussian and binary logistic prediction-model updating strategies when labeled target observations are limited. It makes the adaptation--validation allocation explicit, records candidate eligibility and validation losses, and separates candidate construction, selection, and assessment.

## Start here

- [Install the 0.4.2 source package](publication/ridgeShift_0.4.2_RJournal/ridgeShift_0.4.2.tar.gz)
- [Read the manuscript source](publication/ridgeShift_0.4.2_RJournal/ridgeShift_revised_v042_current_scope.Rmd)
- [Read the rendered manuscript](publication/ridgeShift_0.4.2_RJournal/ridgeShift-current-scope-preview-workflowfit.pdf)
- [Browse the publication materials](publication/ridgeShift_0.4.2_RJournal/)

## Install locally

```r
install.packages("/path/to/ridgeShift_0.4.2.tar.gz", repos = NULL, type = "source")
library(ridgeShift)
```

## Scope

The package supports Gaussian and binary logistic ridge updating, five candidate strategies, fixed adaptation--validation allocations, ordinary and chronological workflows, source-information restrictions, assessment records, and optional fixed-alpha LASSO or Elastic Net estimation through `glmnet`. Count, Gamma, survival, quantile, mixed-effects, tree-based, neural-network, causal, and unlabeled-adaptation workflows are outside the supported scope.

Candidate eligibility depends on the supplied source representation. Missing information and estimation failures are reported explicitly. Rule F selects the smallest validation loss. Rule G is a conservative predictive heuristic: it replaces the source predictor only when the paired validation improvement exceeds its conventional standard error. It is not a significance test or confidence guarantee.

## Reproducibility

The manuscript and package release are versioned together at 0.4.2. The publication directory contains the article source, rendered PDF, bibliography, figures, and supporting materials. The checked package source is also included in the project submission archive.

## License

MIT.