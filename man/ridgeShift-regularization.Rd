\name{ridgeShift-regularization}
\alias{ridgeShift-regularization}
\title{Fixed-alpha Gaussian and binary regularization}
\description{Optional fixed-alpha LASSO and Elastic Net estimation for cross-sectional model updating.}
\details{
Use \code{alpha = 0} (the default) for the existing native ridge solvers,
\code{alpha = 1} for LASSO, or a single value strictly between zero and one
for Elastic Net. Joint tuning of alpha and lambda is not supported.
Positive alpha requires glmnet. No automatic predictor standardization is
performed. Gaussian sparse updating requires named compatible predictors.
Use a grid of at least two distinct positive lambda values for updating.
The existing response families, loss definitions, candidate meanings and
selection policies remain in force.

For Gaussian estimation the objective is mean squared residual loss divided
by two, plus lambda times the sum of alpha times the L1 slope norm and
(1-alpha)/2 times the squared L2 slope norm. For binomial estimation use
mean Bernoulli negative log likelihood in place of half MSE. The intercept
is unpenalized. All penalties refer to original design units.

Gaussian response normalization is fitted separately within each permitted
training sample. If the response standard deviation (denominator n) is s,
let f = (1-alpha)+alpha/s. The backend uses alpha/s/f and lambda*f on the
normalized response, then transforms coefficients back. Original-unit KKT
residuals are checked at every requested penalty. Constant-response and
all-constant-predictor cases use exact solutions. Failed folds invalidate
that penalty. No missing backend path member is interpolated. Warnings,
backend penalty mappings and certificates are recorded in tuning records.

For raw Gaussian input, the validated Q7 partition planner and external
source candidate engine are reused. The source path is fitted once per
allocation profile. A required incomplete Gaussian source path makes C
unavailable; an invalid mandatory Gaussian retention or target-only fit
stops the workflow. Binary structural and numerical unavailability follows
its existing rules. Nonordinary Gaussian tuning plans must match the
requested outer restriction.

A tagged source object supplies its fixed positive alpha when omitted from
subsequent updating and path calls. Explicitly conflicting alpha is rejected.
Coefficient-only sources may retain an externally estimated model without
claiming knowledge of its historical penalty. A declared source path must
have matching coefficient names, penalty grid and objective identifier:
\code{ridgeShift_mean_half_mse_elastic_net_unpenalized_intercept} (Gaussian)
or \code{ridgeShift_mean_bernoulli_nll_elastic_net_unpenalized_intercept}
(binomial). With source rows, declared paths are checked by KKT conditions.
Without rows they remain caller-declared. No sufficient-statistics-only
sparse solver is provided. A compatible external glmnet fit must have
literal matching positive alpha, standardize=FALSE, unweighted unpenalized
intercept, no offset or additional coefficient restrictions, exact selected
backend penalty and predictor verification data. Prediction equivalence is
not proof of canonical penalty equivalence. External penalties are labeled
in their original backend units. Source-row provenance remains declared.

Candidate A retains the original prediction function, B recalibrates its
intercept, C scores the compatible fixed-alpha source path on adaptation
rows, and D/E fit pooled/target-only regularized models. Zero coefficients
are retained in the full predictor universe. Support counts are descriptive,
not causal or inferential. LASSO coefficients need not be unique.
F and G use the original held-out selection rule, not an adjusted test.
Exact Gaussian population risk is supported under the existing target-model
assumptions. Binary analytical risk and inferential intervals remain
unsupported. Sequential integration for positive alpha is intentionally
unavailable and rejected. The qualified native ridge path is unchanged.
}
\seealso{\code{\link{rs_update}}, \code{\link{rs_sensitivity}}, \code{\link{rs_source_model}}, \code{\link{rs_target_risk}}}
