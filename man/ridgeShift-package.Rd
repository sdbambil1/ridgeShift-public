\name{ridgeShift-package}
\alias{ridgeShift-package}
\docType{package}
\title{Statistical model updating and maintenance under distribution shift}
\description{
ridgeShift compares updating strategies for Gaussian and binary logistic prediction models when labeled target observations are limited.
}
\details{
ridgeShift compares updating strategies for Gaussian and binary logistic prediction models when labeled target observations are limited.

The source and target must have compatible numeric predictors, consistent measurement units and compatible outcome definitions.

Gaussian and binary logistic ridge are supported; count, Gamma, survival, quantile, mixed-effects, tree-based and neural-network models are outside the supported scope. Causal inference and unlabeled adaptation are not implemented.

Source information may consist of raw observations, external regression coefficients, compatible fitted lm or binomial glm models, supported ridge glmnet models, compatible source regularization paths, Gaussian sufficient statistics, or stored predictions. Use rs_source_model to construct an external source representation. Adapter restrictions, coefficient coordinates and provenance must be respected.

Candidate A requires a usable retained prediction function or aligned stored predictions. Candidate B additionally requires labeled adaptation observations and, for binary outcomes, finite usable source link predictions and an identifiable intercept. Candidate C requires a compatible source coefficient path or information sufficient to construct it. Candidate D requires individual source and target adaptation observations and supported pooled tuning. Gaussian sufficient statistics alone do not provide pooled cross-validation. Candidate E requires sufficient labeled target adaptation observations and valid tuning. Not every source representation supports every candidate. Missing information and estimation failures are reported explicitly.

Use rs_sensitivity for adaptation-validation allocation comparisons, rs_stability for descriptive selection stability and materiality, and rs_shift for distribution diagnostics. Use rs_maintain for fixed, rolling or expanding chronological maintenance with declared predictor and outcome availability, including delayed responses and independent assessment. Binary outcomes use numeric 0/1 coding with event 1, and selection uses log loss or Brier score. Gaussian analytical population risk is not applicable to binary outcomes. Policy G is a predictive heuristic, not a significance test or confidence guarantee.

Fixed polynomial terms, interactions and other externally constructed numeric basis functions can be used when their definitions agree across domains.

Normally distributed observations are not required merely to calculate squared-error ridge predictions. Additional assumptions are needed for population-risk and inferential interpretations.
Start with rs_read_data and rs_validate_data when importing data. Use rs_update for a single allocation and rs_sensitivity for an allocation comparison.
Configure validation using rs_validation. Allocation registries and paired-loss covariance diagnostics retain their documented Gaussian scope. Binary updating uses deterministic ordinary folds or compatible explicit validation plans.
Use predict for F/G predictions, rs_report for statistical tables and rs_audit for available audit information.
Use rs_target_risk only for supported Gaussian population-risk calculations with the required population parameters. Use rs_compare_risk for genuine supported paired replication-level risk comparisons.
Predictors must be numeric matrices or all-numeric data frames with matching definitions. Use explicit consistent coding for categorical variables.

Source and target predictor columns must agree in identity and order at fitting. Prediction checks the fitted names and aligns named new-data columns.

Ordinary fitting requires finite predictors and responses. Diagnostic and maintenance workflows have explicit restrictions for unavailable predictors, missing assessment outcomes and pending responses. Pending binary outcomes are not recoded as non-events. Handle other missingness outside the package using a scientifically justified preprocessing plan.

Fit data-dependent transformations only using information available to the relevant training stage. Do not estimate scaling, imputation or feature-selection transformations using held-out external outcomes or unavailable predictors.

The ordinary raw-data fitting workflow requires at least five source rows, five adaptation rows and two validation rows. External source representations have information-dependent requirements. Individual validation configurations may impose stronger restrictions. Computational admissibility is not statistical adequacy.

Raw-data updating requires source and labeled target observations. Supported canonical source representations may be used without individual historical source rows. Labeled target information is still required for adaptation and selection. Eligibility depends on the representation and the authorized validation design.
}
\seealso{
\code{\link{rs_update}}, \code{\link{rs_sensitivity}}, \code{\link{rs_target_risk}}, \code{\link{rs_compare_risk}}, \code{\link{rs_read_data}}, \code{\link{rs_validate_data}}, \code{\link{rs_report}}, \code{\link{rs_audit}}, \code{\link{rs_validation}}, \code{\link{rs_allocation_registry}}, \code{\link{rs_uncertainty}}
}
\keyword{package}
\examples{
set.seed(2001)
sx <- cbind(x1 = sin((1:20)/5),
            x2 = cos((1:20)/7))
tx <- sx + 0.1
sy <- 1 + sx[, 1] - sx[, 2]
ty <- 1.3 + tx[, 1] - tx[, 2]
fit <- rs_update(sx, sy, tx, ty,
                 target_order = 1:20,
                 lambda = c(0.01, 0.1, 1))
summary(fit)
predict(fit, tx[1:2, , drop = FALSE], rule = 'G')
}
