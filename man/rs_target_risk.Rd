\name{rs_target_risk}
\alias{rs_target_risk}
\title{Evaluate specified target population risk}
\description{
ridgeShift compares updating strategies for Gaussian and binary logistic prediction models when labeled target observations are limited.
Evaluate specified target population risk
}
\usage{
rs_target_risk(fit,
  target_parameters)
}
\arguments{
\item{fit}{A fitted ridge_shift object, ordinarily from rs_update() or a sensitivity fit. Optional for reporting and auditing when other supported results are provided.}
\item{target_parameters}{Optional list of population intercept, beta, covariance, error_variance and optional mean in fitted predictor order. Required when requesting exact population risk.}
}
\details{
For a target linear conditional-mean model with zero conditional error mean and supplied residual variance, the squared-error population risk is residual variance plus squared mean prediction bias plus the predictor-covariance quadratic form.

Writing coefficient errors as delta_alpha and delta_beta, risk is sigma2 + (delta_alpha + mu' delta_beta)^2 + delta_beta' Sigma delta_beta.

Supply target intercept, slopes, predictor covariance, error variance and optionally predictor means. All quantities must use the fitted predictor ordering and consistent units.

Covariance inputs must be finite, exactly symmetric and positive semidefinite within the package's stated certification rules. Zero and valid singular covariance matrices are supported subject to numerical resolution.

The supplied covariance is not projected, automatically symmetrized or regularized. Numerically supported boundary cases can generate qualifications; unresolved or materially invalid inputs are rejected.

Exact population risk requires population parameters, not merely plug-in sample estimates. Validation MSE and external empirical MSE are separate quantities.

The candidate-set oracle is the smallest population risk among the fitted A-E candidates. Selection regret is selected risk minus that oracle risk. It is not regret relative to a globally optimal predictor.
}
\value{
A list of candidate and selected population risks, candidate-set oracle risk, selection regret and associated risk contrasts.
Observed return class: list.
}
\seealso{
\code{\link{rs_update}}, \code{\link{rs_sensitivity}}, \code{\link{rs_compare_risk}}, \code{\link{rs_read_data}}, \code{\link{rs_validate_data}}, \code{\link{rs_report}}, \code{\link{rs_audit}}, \code{\link{rs_validation}}, \code{\link{rs_allocation_registry}}, \code{\link{rs_uncertainty}}
}
\examples{
set.seed(2001)
sx <- cbind(x1 = sin((1:40)/5), x2 = cos((1:40)/7))
tx <- cbind(x1 = sin((1:40)/6), x2 = cos((1:40)/8))
sy <- 1 + sx[, 1] - 0.3 * sx[, 2] + sin(1:40)/5
ty <- 1.4 + 0.8 * tx[, 1] - 0.3 * tx[, 2] + cos(1:40)/5
penalties <- c(0.001, 0.01, 0.1, 1)
fit <- rs_update(sx, sy, tx, ty, allocation = 0.5,
                 lambda = penalties, target_order = 1:40)
truth <- list(intercept = 1.4, beta = c(0.8, -0.3),
              covariance = diag(2), mean = c(0, 0),
              error_variance = 0.04)
rs_target_risk(fit, truth)
}
\keyword{models}
\section{Restricted candidate sets}{
External-source risk is evaluated over eligible fitted
candidates. The oracle_scope identifies that candidate set.
Prediction-only source population risk is unsupported.
}

 
\section{Binary logistic extension}{
See \code{\link{ridgeShift-binomial}} for supported binary model
representations, the exact penalized Bernoulli objective, proper-loss
selection, eligibility and assessment restrictions. Existing Gaussian
behavior is unchanged. Gaussian analytical population-risk and oracle
formulas are not applied to binary logistic objects.
}
 
