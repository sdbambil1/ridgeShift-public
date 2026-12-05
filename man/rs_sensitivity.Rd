\name{rs_sensitivity}
\alias{rs_sensitivity}
\title{Evaluate adaptation allocation sensitivity}
\description{
ridgeShift compares updating strategies for Gaussian and binary logistic prediction models when labeled target observations are limited.
Evaluate adaptation allocation sensitivity
}
\usage{
rs_sensitivity(source_x,
  source_y = NULL,
  target_x,
  target_y,
  allocations = c(0.5, 0.8),
  target_order = NULL,
  lambda = 10^seq(-4, 2, length.out = 25L),
  target_parameters = NULL,
  validation = NULL,
  uncertainty = NULL,
  family = c("gaussian", "binomial"),
  loss = c("log_loss", "brier"), alpha = 0)
}
\arguments{
\item{alpha}{One fixed mixing parameter in [0,1]. Zero preserves native ridge. One specifies LASSO; intermediate values specify Elastic Net. See \code{\link{ridgeShift-regularization}}.}

\item{family}{Model family. Gaussian remains the raw-data default.
A supported binary source representation determines binomial dispatch.}
\item{loss}{Proper scoring rule for binary updating: Bernoulli log loss
or Brier score.}


\item{source_x}{Numeric source predictors or an object from \code{\link{rs_source_model}}.}
\item{source_y}{Source responses for ordinary data; NULL for canonical source models.}
\item{target_x}{Finite numeric target predictor matrix or all-numeric data frame with matching predictor definitions and ordering.}
\item{target_y}{Finite numeric labeled target response vector, aligned with target_x.}
\item{allocations}{Distinct finite adaptation fractions strictly between zero and one. For risk comparison, exactly two increasing fractions.}
\item{target_order}{NULL or a complete permutation of target
row indices. Gaussian nonordinary validation retains its established
ordering requirements. Binary ordinary and grouped defaults use
supplied row order; binary chronological defaults order by declared
observation time. Explicit compatible partition records may be used.
All applicable identity, temporal and group restrictions remain
in force.}
\item{lambda}{Nonempty numeric vector of distinct finite strictly positive ridge penalties.}
\item{target_parameters}{Optional list of population intercept, beta, covariance, error_variance and optional mean in fitted predictor order. Required when requesting exact population risk.}
\item{validation}{NULL for legacy validation, or a configuration returned by rs_validation().}
\item{uncertainty}{NULL or a configuration returned by rs_uncertainty().}
}
\details{
The following MSE and allocation-registry conventions describe
the established Gaussian workflow. Binary allocation sensitivity
uses the selected proper loss and deterministic binary partitioning,
as documented in \code{\link{ridgeShift-binomial}}.

A (retain): select the source penalty by source-domain validation and retain its source-fitted intercept and slopes.

B (recalibrate): retain the selected source slopes and replace the intercept by the adaptation-sample mean of outcome minus the retained slope prediction.

C (retune): evaluate the source-fitted penalty path on target adaptation observations and select the path member with minimum adaptation MSE. No target observations are used to refit that source path.

D (pool): combine source and target adaptation observations; select a penalty using the pooled tuning plan and fit ridge on the pooled sample.

E (target only): select a penalty on target adaptation observations and fit ridge using only those observations.

A protects the established model from unnecessary changes; B addresses an intercept shift; C changes shrinkage along the source path; D uses additional source information; E avoids transferring historical coefficients or observations.

Each strategy can perform poorly under incompatible shifts or insufficient information. No strategy is universally preferable.

All candidates are compared on the same held-out selection-validation sample within an allocation.

F selects the smallest candidate validation MSE. Exact ties are resolved by the first candidate in A-E order.

G first selects the best updating alternative in B-E order. For each validation observation, improvement is the squared loss of A minus the squared loss of that alternative.

G switches only when the mean paired improvement strictly exceeds its conventional standard error, calculated as the sample standard deviation divided by the square root of the validation sample size. Otherwise G retains A.

Equality at the threshold leads to retention. Exact ties are not replaced by a numerical tolerance.

G is a predictive selection heuristic, not a significance test, confidence procedure or guarantee of beneficial updating. Choosing the empirically best alternative creates selection uncertainty and possible optimism.

In Gaussian workflows, default sequential randomization consumes RNG draws in execution order. Equal initial seeds do not imply equal realized folds when the fitting sequence changes.

A retained allocation registry uses L'Ecuyer-CMRG streams for source tuning and allocation-specific operations.

Within a compatible retained registry, allocation reordering or removal preserves registered stream identities. Extension preserves existing assignments when the registry itself is retained.

Independently regenerating a registry with a changed allocation set need not preserve the same mapping. Newly registered adjacent floating-point allocation identities are rejected when extending an existing registry.

Explicit folds do not require random fold construction. Registry construction restores caller RNG state; legacy sequential fitting can consume RNG draws. Failed Q7 fitting restores its initial RNG state.

The registry is a reproducibility mechanism, not a production parallel-fitting interface.

Allocations can have different selection-validation observations. Direct comparisons of their validation MSE need not measure performance on a common evaluation population.

The source calculations are reused across the compatible sensitivity workflow.

Sensitivity results describe allocation-dependent behavior rather than automatically identifying an optimal allocation.
}
\value{
Ordinary Gaussian sensitivity returns a ridge_sensitivity object.
Supported external Gaussian sensitivity workflows can return a
ridge_d2_profile object inheriting from ridge_sensitivity.
Binary sensitivity returns a ridge_logistic_profile object.

Results retain the applicable allocation decisions, fitted
objects and family-specific loss information. Binary profiles
use their declared proper loss rather than Gaussian MSE or
Gaussian population risk.
}
\seealso{
\code{\link{rs_update}}, \code{\link{rs_target_risk}}, \code{\link{rs_compare_risk}}, \code{\link{rs_read_data}}, \code{\link{rs_validate_data}}, \code{\link{rs_report}}, \code{\link{rs_audit}}, \code{\link{rs_validation}}, \code{\link{rs_allocation_registry}}, \code{\link{rs_uncertainty}}
}
\section{Display dimensions}{
Allocation-sensitivity graphics require sufficient space for labels
and legends. When the graphics method reports insufficient figure
dimensions, enlarge the existing graphics pane and render the
retained sensitivity object again. Statistical refitting is
unnecessary. Comfortable review dimensions depend on the device
and graphical contents; a particular assessment-pane width is not
a universal package requirement. Sequential maintenance plots may
also benefit from a wider graphics pane.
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
profile <- rs_sensitivity(sx, sy, tx, ty,
                          allocations = c(0.5, 0.75),
                          target_order = 1:40,
                          lambda = penalties)
profile$decisions
}
\keyword{models}
\section{External source models}{
See \code{\link{rs_source_model}} for source-information
requirements and candidate eligibility. External retention
is fixed. Unavailable candidates have missing losses.
All eligible candidates use the same validation rows.
}

 
\section{Binary logistic extension}{
Binary updating uses the stabilized-floor adaptation count. Without an explicit partition record, the first adaptation-count entries of target_order form the adaptation set and the remaining entries form the selection-validation set. When target_order is omitted, ordinary and grouped binary workflows use supplied row order; chronological binary workflows order by declared observation time. All applicable group, identity and information-availability restrictions still apply. Explicit partitions must have the required sizes. Ordinary binary tuning assigns fold identities cyclically in the supplied fitting-set order, using five folds by default or fewer when required by sample size. The default fold count is min(5, n); explicit ordinary specifications may choose a supported fold count. Determinism establishes repeatability, not statistical representativeness. Outcome-, risk-score- or subgroup-ordered observations can produce unsuitable partitions or folds. For exchangeable observations, a scientifically justified random ordering or explicit fold assignment may be supplied. Do not indiscriminately shuffle temporal or dependent data. Use compatible chronological or grouped validation plans where appropriate and respect all declared information availability restrictions. Binary allocation RNG registries are unsupported.
See \code{\link{ridgeShift-binomial}} for supported binary model
representations, the exact penalized Bernoulli objective, proper-loss
selection, eligibility and assessment restrictions. Existing Gaussian
behavior is unchanged. Gaussian analytical population-risk and oracle
formulas are not applied to binary logistic objects.
}
 
