# ridgeShift 0.4.0 development extension

`rs_update()`, `rs_sensitivity()`, `rs_source_model()` and `rs_source_path()` accept one fixed `alpha`: zero (native ridge), one (LASSO) or an intermediate value (Elastic Net). Positive alpha uses glmnet, with original-unit certification. See `help("ridgeShift-regularization")` for the exact objective, source restrictions and limitations. The examples below describe the established ridge workflows unless explicitly stated otherwise. Positive-alpha sequential maintenance and joint tuning are deferred.

# ridgeShift

Ridge regression model updating under distribution shift.

ridgeShift compares updating strategies for Gaussian and binary logistic prediction models when labeled target observations are limited.
The source and target must have compatible numeric predictors, consistent measurement units and compatible outcome definitions.
Gaussian and binary logistic ridge are supported; count, Gamma, survival, quantile, mixed-effects, tree-based and neural-network models are outside the supported scope. Causal inference and unlabeled adaptation are not implemented.

Source information may consist of raw observations, external regression coefficients, compatible fitted lm or binomial glm models, supported ridge glmnet models, compatible source regularization paths, Gaussian sufficient statistics, or stored predictions. Use rs_source_model to construct an external source representation. Adapter restrictions, coefficient coordinates and provenance must be respected.

Candidate A requires a usable retained prediction function or aligned stored predictions. Candidate B additionally requires labeled adaptation observations and, for binary outcomes, finite usable source link predictions and an identifiable intercept. Candidate C requires a compatible source coefficient path or information sufficient to construct it. Candidate D requires individual source and target adaptation observations and supported pooled tuning. Gaussian sufficient statistics alone do not provide pooled cross-validation. Candidate E requires sufficient labeled target adaptation observations and valid tuning. Not every source representation supports every candidate. Missing information and estimation failures are reported explicitly.

Use rs_sensitivity for adaptation-validation allocation comparisons, rs_stability for descriptive selection stability and materiality, and rs_shift for distribution diagnostics. Use rs_maintain for fixed, rolling or expanding chronological maintenance with declared predictor and outcome availability, including delayed responses and independent assessment. Binary outcomes use numeric 0/1 coding with event 1, and selection uses log loss or Brier score. Gaussian analytical population risk is not applicable to binary outcomes. Policy G is a predictive heuristic, not a significance test or confidence guarantee.
Fixed polynomial terms, interactions and other externally constructed numeric basis functions can be used when their definitions agree across domains.
Normally distributed observations are not required merely to calculate squared-error ridge predictions. Additional assumptions are needed for population-risk and inferential interpretations.

## Updating strategies

The following worked example and detailed MSE interpretation concern Gaussian ridge updating. For binary logistic updating, A retains the source probability function, B estimates an intercept offset, C retunes a compatible source path, and D and E use pooled and target-only logistic ridge respectively. Eligible binary candidates use the same declared proper loss for validation. See ridgeShift-binomial for the family-specific objective and safeguards.

A (retain): select the source penalty by source-domain validation and retain its source-fitted intercept and slopes.
B (recalibrate): retain the selected source slopes and replace the intercept by the adaptation-sample mean of outcome minus the retained slope prediction.
C (retune): evaluate the source-fitted penalty path on target adaptation observations and select the path member with minimum adaptation MSE. No target observations are used to refit that source path.
D (pool): combine source and target adaptation observations; select a penalty using the pooled tuning plan and fit ridge on the pooled sample.
E (target only): select a penalty on target adaptation observations and fit ridge using only those observations.
A protects the established model from unnecessary changes; B addresses an intercept shift; C changes shrinkage along the source path; D uses additional source information; E avoids transferring historical coefficients or observations.
Each strategy can perform poorly under incompatible shifts or insufficient information. No strategy is universally preferable.

## Selection and validation

All candidates are compared on the same held-out selection-validation sample within an allocation.
F selects the smallest candidate validation MSE. Exact ties are resolved by the first candidate in A-E order.
G first selects the best updating alternative in B-E order. For each validation observation, improvement is the squared loss of A minus the squared loss of that alternative.
G switches only when the mean paired improvement strictly exceeds its conventional standard error, calculated as the sample standard deviation divided by the square root of the validation sample size. Otherwise G retains A.
Equality at the threshold leads to retention. Exact ties are not replaced by a numerical tolerance.
G is a predictive selection heuristic, not a significance test, confidence procedure or guarantee of beneficial updating. Choosing the empirically best alternative creates selection uncertainty and possible optimism.

Ordinary, explicit, chronological and grouped
validation are supported.
Allocation registries and the established paired-loss
covariance diagnostics retain their Gaussian scope.

Binary updating uses the stabilized-floor adaptation count. Without an explicit partition record, the first adaptation-count entries of target_order form the adaptation set and the remaining entries form the selection-validation set. When target_order is omitted, ordinary and grouped binary workflows use supplied row order; chronological binary workflows order by declared observation time. All applicable group, identity and information-availability restrictions still apply. Explicit partitions must have the required sizes. Ordinary binary tuning assigns fold identities cyclically in the supplied fitting-set order, using five folds by default or fewer when required by sample size. The default fold count is min(5, n); explicit ordinary specifications may choose a supported fold count. Determinism establishes repeatability, not statistical representativeness. Outcome-, risk-score- or subgroup-ordered observations can produce unsuitable partitions or folds. For exchangeable observations, a scientifically justified random ordering or explicit fold assignment may be supplied. Do not indiscriminately shuffle temporal or dependent data. Use compatible chronological or grouped validation plans where appropriate and respect all declared information availability restrictions. Binary allocation RNG registries are unsupported.

## Installation

Version 0.3.0 consolidates the completed D1-D5 development implementation and subsequent E1R/E2R maintenance. The previously frozen version 0.2.0 release artifact is separate and remains unchanged. Public submission and external platform qualification remain deferred. Install only from an authorized local source directory or an independently verified source archive.

## Example

```r
library(ridgeShift)
set.seed(2001)
sx <- cbind(x1 = sin((1:40)/5), x2 = cos((1:40)/7))
tx <- cbind(x1 = sin((1:40)/6), x2 = cos((1:40)/8))
sy <- 1 + sx[, 1] - 0.3 * sx[, 2] + sin(1:40)/5
ty <- 1.4 + 0.8 * tx[, 1] - 0.3 * tx[, 2] + cos(1:40)/5
penalties <- c(0.001, 0.01, 0.1, 1)
fit <- rs_update(sx, sy, tx, ty, allocation = 0.5,
                 lambda = penalties, target_order = 1:40)
summary(fit)
predict(fit, tx[1:3, , drop = FALSE], rule = 'G')
profile <- rs_sensitivity(sx, sy, tx, ty,
                          allocations = c(0.5, 0.75),
                          target_order = 1:40,
                          lambda = penalties)
rs_report(fit = fit, profile = profile,
          display = FALSE, plots = FALSE)
```

## Documentation

- `?rs_source_model`: source representations and eligibility.
- `?ridgeShift-binomial`: binary updating and assessment.
- `?rs_stability`: selection stability and materiality.
- `?rs_shift`: source-reference distribution diagnostics.
- `?rs_maintain`: chronological maintenance.

- `?rs_update`: model construction and selection.
- `?rs_validation`: validation configurations.
- `?rs_allocation_registry`: reproducible randomization.
- `?rs_uncertainty`: covariance diagnostics.
- `?rs_target_risk`: population-risk assumptions.
- `?rs_compare_risk`: paired replication comparisons.

Vignettes cover introductory use, advanced validation, uncertainty and retrospective applications.

## Limitations

Predictors must be numeric matrices or all-numeric data frames with matching definitions. Use explicit consistent coding for categorical variables.
Source and target predictor columns must agree in identity and order at fitting. Prediction checks the fitted names and aligns named new-data columns.
Ordinary fitting requires finite predictors and responses. Diagnostic and maintenance workflows have explicit restrictions for unavailable predictors, missing assessment outcomes and pending responses. Pending binary outcomes are not recoded as non-events. Handle other missingness outside the package using a scientifically justified preprocessing plan.
Fit data-dependent transformations only using information available to the relevant training stage. Do not estimate scaling, imputation or feature-selection transformations using held-out external outcomes or unavailable predictors.
The ordinary raw-data fitting workflow requires at least five source rows, five adaptation rows and two validation rows. External source representations have information-dependent requirements. Individual validation configurations may impose stronger restrictions. Computational admissibility is not statistical adequacy.
Raw-data updating requires source and labeled target observations. Supported canonical source representations may be used without individual historical source rows. Labeled target information is still required for adaptation and selection. Eligibility depends on the representation and the authorized validation design.

External evaluation using observations held out from fitting and selection remains necessary. The package does not guarantee beneficial updating or superior predictive performance.

## Citation

Use citation('ridgeShift') to obtain the citation associated with the installed package.

## Synthetic examples

The bundled source and target datasets contain 60 and 40 independently generated synthetic observations.
They demonstrate a constructed intercept shift of 0.3. The complete generator and provenance documentation are included.

## Numerical scope

The following numerical cautions describe the

established Gaussian implementation. Binary

logistic optimization uses internal parameter

scaling while preserving the original-coordinate

penalized objective.

Extremely small positive penalties combined with badly scaled or nearly dependent predictors can produce substantial coefficient sensitivity.
Prediction and objective agreement do not necessarily establish coefficient accuracy.
Floating-point cancellation and nonfinite intermediate calculations may make some mathematically admissible inputs numerically unsupported.
Numerical covariance certification cannot resolve arbitrarily small spectral discrepancies.
No automatic rescaling, penalty modification, coefficient clipping or solver switching is performed.
