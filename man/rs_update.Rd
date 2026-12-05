\name{rs_update}
\alias{rs_update}
\title{Fit and compare ridge updating candidates}
\description{
ridgeShift compares updating strategies for Gaussian and binary logistic prediction models when labeled target observations are limited.
Fit and compare ridge updating candidates
}
\usage{
rs_update(source_x,
  source_y = NULL,
  target_x,
  target_y,
  allocation = 0.5,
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
\item{target_y}{Finite numeric labeled target responses aligned
with target_x. Binary responses must use numeric 0/1 coding,
with 1 identifying the event.}
\item{allocation}{One adaptation fraction strictly between zero and one. The realized adaptation count follows the package allocation-size convention.}
\item{target_order}{NULL or a complete permutation of target
row indices. Gaussian nonordinary validation retains its established
ordering requirements. Binary ordinary and grouped defaults use
supplied row order; binary chronological defaults order by declared
observation time. Explicit compatible partition records may be used.
All applicable identity, temporal and group restrictions remain
in force.}
\item{lambda}{Numeric vector of distinct finite strictly
positive ridge penalties. Binary updating requires at least
two penalties.}
\item{target_parameters}{Optional list of population intercept, beta, covariance, error_variance and optional mean in fitted predictor order. Required when requesting exact population risk.}
\item{validation}{NULL for legacy validation, or a configuration returned by rs_validation().}
\item{uncertainty}{NULL or a configuration returned by rs_uncertainty().}
}
\details{
The following detailed squared-error objective, SVD construction,
MSE interpretation and analytical population-risk conventions
describe Gaussian updating. Binary updating uses the separate
penalized Bernoulli objective and proper-loss selection documented
in \code{\link{ridgeShift-binomial}}.

Extremely small positive penalties combined with badly scaled or nearly dependent predictors can produce substantial coefficient sensitivity.
Prediction and objective agreement do not necessarily establish coefficient accuracy.
Floating-point cancellation and nonfinite intermediate calculations may make some mathematically admissible inputs numerically unsupported.
Numerical covariance certification cannot resolve arbitrarily small spectral discrepancies.
No automatic rescaling, penalty modification, coefficient clipping or solver switching is performed.

For n training observations, ridge minimizes mean squared residuals plus lambda times the squared Euclidean norm of the slope vector. The intercept is not penalized.

Centering predictors and outcomes reduces estimation to the centered ridge problem. The implementation uses a thin singular value decomposition of the centered design. Each singular direction is weighted by d/(d^2+n*lambda). The intercept is restored from the original predictor and outcome means.

Penalties must be distinct, finite and strictly positive. The numerical penalty scale depends on predictor units. The package does not automatically standardize predictors.

The default grid contains 25 values from 1e-4 to 1e2. Its suitability depends on the application and predictor scale.

Legacy ordinary tuning uses randomized five-fold validation. Explicit configurations permit other supported plans. Tuning aggregates squared errors across assessment occurrences, rather than assigning equal weights to folds of different sizes.

Repeated assessment occurrences contribute repeatedly to this loss. Partial assessment coverage describes only the assessed observations.

Extreme conditioning, overflow and unresolved covariance boundaries may prevent reliable calculation.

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

Predictors must be numeric matrices or all-numeric data frames with matching definitions. Use explicit consistent coding for categorical variables.

Source and target predictor columns must agree in identity and order at fitting. Prediction checks the fitted names and aligns named new-data columns.

Ordinary fitting requires finite predictors and responses. Diagnostic and maintenance workflows have explicit restrictions for unavailable predictors, missing assessment outcomes and pending responses. Pending binary outcomes are not recoded as non-events. Handle other missingness outside the package using a scientifically justified preprocessing plan.

Fit data-dependent transformations only using information available to the relevant training stage. Do not estimate scaling, imputation or feature-selection transformations using held-out external outcomes or unavailable predictors.

The ordinary raw-data fitting workflow requires at least five source rows, five adaptation rows and two validation rows. External source representations have information-dependent requirements. Individual validation configurations may impose stronger restrictions. Computational admissibility is not statistical adequacy.

Ordinary workflows require source and target observations. Canonical source models may operate without original source rows.

Source, pooled and target tuning plans operate on their own fitting information sets. The final target-selection sample is distinct from the target adaptation sample.

The ordinary generator uses method='ordinary' and k. Explicit plans can supply fold_id, splits containing train and assess indices, or a compatible plan object.

Chronological generators use method='chronological', initial, horizon and optional step, window and gap. Omitting window permits expanding-window validation; specifying window requests a rolling restriction.

Temporal metadata use ids, time, label_available and predictor_available. Training event times plus the gap must precede assessment origins; training labels must be available strictly before the origin, and training predictors must be available by it.

Grouped validation uses method='grouped', k and group identifiers. Training and assessment groups must be disjoint. Grouped outer partitions also separate validation groups from source and adaptation groups.

Explicit temporal or grouped plans should include the corresponding restriction and compatible metadata. Explicit indices refer to the information set for that tuning role.

Gaussian nonordinary outer validation requires explicit target_order or allocation-specific partitions. Binary default ordering is family-specific; see the deterministic binary partitioning description. Each partition contains adaptation and validation indices of the required sizes.

The built-in partition modes are ordinary, chronological and grouped. No combined chronological-and-grouped generator is advertised.

A valid index plan does not establish that user-prepared predictors or transformations are leakage-free. External assessment observations and outcomes must be held out from fitting, tuning and candidate selection. This information-set restriction does not require stochastic independence between chronological observations.

For a target linear conditional-mean model with zero conditional error mean and supplied residual variance, the squared-error population risk is residual variance plus squared mean prediction bias plus the predictor-covariance quadratic form.

Writing coefficient errors as delta_alpha and delta_beta, risk is sigma2 + (delta_alpha + mu' delta_beta)^2 + delta_beta' Sigma delta_beta.

Supply target intercept, slopes, predictor covariance, error variance and optionally predictor means. All quantities must use the fitted predictor ordering and consistent units.

Covariance inputs must be finite, exactly symmetric and positive semidefinite within the package's stated certification rules. Zero and valid singular covariance matrices are supported subject to numerical resolution.

The supplied covariance is not projected, automatically symmetrized or regularized. Numerically supported boundary cases can generate qualifications; unresolved or materially invalid inputs are rejected.

Exact population risk requires population parameters, not merely plug-in sample estimates. Validation MSE and external empirical MSE are separate quantities.

The candidate-set oracle is the smallest population risk among the fitted A-E candidates. Selection regret is selected risk minus that oracle risk. It is not regret relative to a globally optimal predictor.
}
\value{
Ordinary Gaussian updating returns an object of class
\code{ridge_shift}. Canonical Gaussian raw-data updating also
returns this class, with the applicable source-model record.
Gaussian updating from other supported canonical source
representations returns an object of class \code{ridge_d2_fit}
inheriting from \code{ridge_shift}.

Binary logistic updating returns an object of class
\code{ridge_logistic_fit}; it does not inherit from
\code{ridge_shift}.

Gaussian results contain adaptation and validation indices,
candidate coefficients, selected penalties, tuning records,
validation predictions and losses, F/G decisions and supported
optional population risk. Candidate summaries use validation
MSE. External-source results additionally record eligibility,
source information and applicable prediction restrictions.

Binary results retain event coding, loss identity, source
representation, observation identities, adaptation and validation
event counts, eligibility, candidate models, selected penalties,
tuning records, validation links, probabilities and observation-level
losses. Binary decisions use \code{validation_loss} instead of
\code{validation_mse}. Gaussian analytical population risk is not
defined for these results.

All three fit classes have registered print, summary, plot and
predict methods. Prediction arguments and eligibility differ by
representation. See the corresponding method documentation.
\code{\link{rs_report}} and \code{\link{rs_audit}} dispatch to
the appropriate reporting and reproducibility workflows.
}
\seealso{
\code{\link{rs_sensitivity}}, \code{\link{rs_target_risk}}, \code{\link{rs_compare_risk}}, \code{\link{rs_read_data}}, \code{\link{rs_validate_data}}, \code{\link{rs_report}}, \code{\link{rs_audit}}, \code{\link{rs_validation}}, \code{\link{rs_allocation_registry}}, \code{\link{rs_uncertainty}}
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
summary(fit)
predict(fit, tx[1:3, , drop = FALSE], rule = 'G')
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
 
