
\name{ridgeShift-binomial}
\alias{ridgeShift-binomial}
\alias{predict.ridge_logistic_source}
\alias{predict.ridge_logistic_fit}
\alias{print.ridge_logistic_source}
\alias{summary.ridge_logistic_source}
\alias{print.ridge_logistic_fit}
\alias{summary.ridge_logistic_fit}
\alias{plot.ridge_logistic_fit}
\alias{print.ridge_logistic_profile}
\alias{summary.ridge_logistic_profile}
\alias{plot.ridge_logistic_profile}
\alias{print.ridge_logistic_shift}
\alias{summary.ridge_logistic_shift}
\alias{plot.ridge_logistic_shift}
\alias{print.ridge_logistic_maintenance}
\alias{summary.ridge_logistic_maintenance}
\alias{plot.ridge_logistic_maintenance}
\title{Binary Logistic Model Updating and Maintenance}
\description{
Use the existing ridgeShift source-model, updating, sensitivity,
diagnostic, stability, reporting, auditing and maintenance interfaces
for binary logistic probability models.
}
\usage{
\method{predict}{ridge_logistic_source}(object,
  newdata = NULL, ids = NULL,
  type = c("response", "link"), ...)

\method{predict}{ridge_logistic_fit}(object,
  newdata = NULL, rule = c("F", "G"),
  type = c("response", "link"),
  candidate = NULL, ids = NULL, ...)

\method{print}{ridge_logistic_source}(x, ...)
\method{summary}{ridge_logistic_source}(object, ...)
\method{print}{ridge_logistic_fit}(x, ...)
\method{summary}{ridge_logistic_fit}(object, ...)
\method{print}{ridge_logistic_profile}(x, ...)
\method{summary}{ridge_logistic_profile}(object, ...)
\method{print}{ridge_logistic_shift}(x, ...)
\method{summary}{ridge_logistic_shift}(object, ...)
\method{print}{ridge_logistic_maintenance}(x, ...)
\method{summary}{ridge_logistic_maintenance}(object, ...)

\method{plot}{ridge_logistic_fit}(x,
  type = c("validation", "materiality"), ...)

\method{plot}{ridge_logistic_profile}(x, ...)

\method{plot}{ridge_logistic_shift}(x,
  type = c("probabilities", "calibration", "ROC",
    "observed_predicted", "location", "dispersion",
    "distribution", "correlation", "extrapolation"),
  predictor = NULL, ...)

\method{plot}{ridge_logistic_maintenance}(x,
  type = c("performance", "calibration", "selection"), ...)
}
\arguments{
\item{object, x}{A binary logistic source model, fit, sensitivity
profile, diagnostic or maintenance object as appropriate.}
\item{newdata}{Compatible predictor observations.}
\item{ids}{Existing aligned observation identifiers for prediction-only
models. These models cannot predict arbitrary new rows.}
\item{type}{Prediction scale or graphical diagnostic type.}
\item{rule}{Selection policy F or G.}
\item{candidate}{Optional explicit A--E, F or G prediction request.}
\item{predictor}{Predictor for delegated D3 empirical diagnostics.}
\item{...}{Reserved or delegated graphical arguments.}
}
\details{
\strong{Family and response coding.}
Gaussian remains the default for raw source observations. Use
\code{family = "binomial"} explicitly for binary coefficients or raw
source data. A supported binomial source object dispatches automatically
to the logistic updating and maintenance implementations. Binary event
coding is numeric 1 for an event and numeric 0 for a non-event.
Factors, grouped binomial counts, alternative links and automatic event
recoding are not supported.

\strong{Mathematical objective.}
For linear predictor eta, probability is logistic(eta).
The fitting criterion is mean Bernoulli negative log likelihood plus
lambda/2 times the sum of squared slope coefficients. The intercept is
not penalized. The objective identifier is
ridgeShift_mean_bernoulli_nll_half_l2_unpenalized_intercept.
The factor of one half is explicit: the Gaussian mean-MSE-plus-ridge
criterion is not silently reused for binary outcomes.

The implementation evaluates the log loss as softplus(-eta) for events
and softplus(eta) for non-events. The score uses stable logistic tail
probabilities. The Hessian uses logistic(eta) times logistic(-eta).
Numerical parameter scaling preserves the original-coordinate penalty.
Damped Newton steps require acceptable descent and a finite converged
scaled score. Numerical curvature damping does not modify the fitted
objective. A positive penalty can regularize separated slopes, but it
does not identify a finite intercept in an all-zero or all-one training
sample. Such fitting problems are reported as unavailable.

\strong{Candidates.}
A retains the original source probability function.
B estimates an intercept adjustment using source link predictions as
fixed offsets on target adaptation observations.
C selects a compatible source ridge coefficient path by adaptation loss.
D uses pooled source and adaptation observations with equal observation
weights and the pooled observation-count normalization.
E uses adaptation observations alone. D and E tune penalties using
authorized validation plans. Every failed fold invalidates its associated
penalty; no failed folds are silently discarded.

\strong{Source capability and penalty provenance.}
Structural capability describes source information, not guaranteed
estimation success. A successfully fitted raw source supports
offset recalibration, but a single-class target adaptation sample
cannot identify a finite unpenalized intercept.

For prediction-only representations, structural recalibration
capability indicates whether all stored links are finite. Actual
Candidate B eligibility requires finite links throughout the
applicable adaptation and validation partitions.

The candidate table includes \code{penalty_origin}. Available
Candidates A and B report a known inherited source slope penalty
when its provenance is established. Candidate B does not perform
a new penalized regression: its intercept adjustment is unpenalized.
Inherited slope-penalty provenance is retained separately from
the intercept-only objective in the derived model record.

The origin \code{inherited_source} identifies a known source
penalty, and \code{inherited_external_glmnet} identifies a known
external glmnet penalty without asserting equivalence to the
ridgeShift objective. An external coefficient vector or a supplied
source path alone does not establish the original selected penalty.
Unknown values remain missing and are marked
\code{unknown_source_penalty}. Available C, D and E candidates
retain their existing tuning conventions and are marked
\code{newly_selected}. Unavailable candidates are marked
\code{not_applicable_unavailable}. Earlier serialized records
without these fields are not assigned invented provenance.

\strong{Selection.}
The default proper scoring rule is Bernoulli log loss.
Brier loss is the squared difference between the binary outcome and
predicted probability. Both are minimized. F selects the minimum
available validation loss. G applies the existing strict paired
one-standard-error improvement safeguard relative to A. G is a
predictive heuristic, not a significance test. When retention cannot
be scored, G is unavailable; F may still select an eligible candidate.

\strong{External models.}
The supported binomial glm adapter requires unweighted numeric 0/1
outcomes, a logit link, a finite full-rank fitted model with an intercept
and recoverable bare predictor variables. Ordinary factor contrasts and
interactions are supported when their design can be reproduced.
Arbitrary transformed formula terms, offsets, grouped responses,
alternative links and rank-deficient fitted models are excluded.

The binomial ridge glmnet adapter requires explicitly specified alpha=0,
a fitted penalty value, event order 0 then 1, an intercept, no explicit
weight or penalty-factor modification and supplied verification
predictors. Native link predictions are checked. External prediction
equivalence does not establish equivalence of penalty objectives.

Externally declared source paths must use the exact D5 objective
identifier and compatible coefficient coordinates. A single coefficient
vector does not identify a regularization path. Gaussian cross-product
summaries do not identify the logistic likelihood.

Prediction-only sources explicitly distinguish link predictions from
probabilities. Supplied link predictions must be finite. Probabilities
of exactly zero or one retain their exact infinite logits. Compatible
retention can be scored, but finite offset recalibration cannot be
claimed for those boundary predictions. An incorrect exact boundary
prediction has infinite log loss.

\strong{Validation and assessment.}
Binary updating uses the stabilized-floor adaptation count. Without an explicit partition record, the first adaptation-count entries of target_order form the adaptation set and the remaining entries form the selection-validation set. When target_order is omitted, ordinary and grouped binary workflows use supplied row order; chronological binary workflows order by declared observation time. All applicable group, identity and information-availability restrictions still apply. Explicit partitions must have the required sizes. Ordinary binary tuning assigns fold identities cyclically in the supplied fitting-set order, using five folds by default or fewer when required by sample size. The default fold count is min(5, n); explicit ordinary specifications may choose a supported fold count. Determinism establishes repeatability, not statistical representativeness. Outcome-, risk-score- or subgroup-ordered observations can produce unsuitable partitions or folds. For exchangeable observations, a scientifically justified random ordering or explicit fold assignment may be supplied. Do not indiscriminately shuffle temporal or dependent data. Use compatible chronological or grouped validation plans where appropriate and respect all declared information availability restrictions. Binary allocation RNG registries are unsupported. Explicit grouped and chronological plans reuse the existing Q7 identity, membership and information-availability checks. A penalty is scored only when all authorized folds are valid.
Allocation RNG registries are not supported for this deterministic
binary extension.

Binary outcomes may be missing in descriptive diagnostic data and
pending sequential outcomes. A response declared available for fitting
or scoring must be finite numeric 0 or 1. Adaptation, validation and
independent assessment event counts are retained.

Independent assessment of an existing fit requires explicit new
observation identities that do not overlap source, adaptation or
selection-validation records. The diagnostic reference in
rs_shift(fit = ...) is unchanged retained Candidate A, not Policy F.
If A is unavailable, supported predictor diagnostics remain available,
while reference-dependent predictions and assessments are unavailable.
Explicitly supplied reference models retain their own provenance.
Caller-declared identities and provenance are not independently
verified against external data systems.

\strong{Performance and calibration.}
The assessment includes log loss, Brier score, prevalence, mean
predicted probability, observed-minus-predicted mean probability,
the fitted offset calibration intercept, joint calibration intercept
and slope where identified, ROC AUC and fixed probability-decile
reliability summaries. The mean probability difference is not the
fitted calibration intercept. ROC AUC is unavailable with one outcome
class. Calibration regression is unavailable with constant predictions,
separation, unsupported boundary predictions or numerical failure.
Reliability bins retain their boundaries and counts and are descriptive.

\strong{Sequential maintenance.}
The D4 chronological schedule, fixed, rolling and expanding window
conventions and original/deployed reference definitions are reused.
Only available predictors and mature labels enter decisions. Pending
events are not recoded as non-events. Inner tuning requires valid
historical plans. Newly fitted deployments retain coefficients and
their predictor design, not unsupported inherited source data or
regularization paths. Fixed-vintage independent assessment may overlap
across periods. Common-observation comparisons use the selected proper
loss. F/G/E alternatives are conditional on the realized maintenance
history, not separately propagated policies.

\strong{Restrictions.}
Gaussian population-risk formulas, quadratic Gaussian oracle
calculations, automatic binary uncertainty intervals and sequential
inferential confidence intervals are unsupported. No automatic
classification threshold, class rebalancing, new updating strategy,
window optimization or causal shift identification is provided.
}
\seealso{
\code{\link{rs_source_model}},
\code{\link{rs_update}},
\code{\link{rs_sensitivity}},
\code{\link{rs_shift}},
\code{\link{rs_maintain}},
\code{\link{rs_stability}}
}
\examples{
k <- seq_len(60)
sx <- cbind(x1 = sin(k / 3), x2 = cos(k / 5))
sy <- rep(c(0, 1, 1, 0), length.out = length(k))

tx <- cbind(x1 = sin(k / 4) + 0.3, x2 = cos(k / 6))
ty <- rep(c(0, 1, 0, 1, 1, 0), length.out = length(k))
penalties <- c(0.05, 0.2)

# Original source observations.
a <- rs_update(
  sx, sy, tx, ty, family = "binomial",
  lambda = penalties
)
summary(a)

# External coefficients and intercept-only recalibration.
source <- rs_source_model(
  coefficients = c(x1 = 0.5, x2 = -0.2),
  intercept = -0.5,
  family = "binomial"
)

b <- rs_update(
  source, target_x = tx, target_y = ty,
  lambda = penalties
)
b$offset_recalibration

# Compatible fitted binomial glm.
training <- data.frame(sx, y = sy)
g <- stats::glm(y ~ x1 + x2, data = training,
  family = stats::binomial())
external <- rs_source_model(model = g)
predict(external, newdata = as.data.frame(tx[1:4, ]))

# Brier-based validation uses the same candidate framework.
c <- rs_update(
  source, target_x = tx, target_y = ty,
  lambda = penalties, loss = "brier"
)
c$eligibility
rs_stability(c)

# Explicit independent assessment: new target identities.
d <- rs_shift(
  source_x = sx,
  target_x = tx,
  target_y = ty,
  fit = b,
  source_ids = paste0("Reference", k),
  target_ids = paste0("Assessment", k),
  target_role = "independent_assessment"
)
# The diagnostic reference is unchanged Candidate A,
# even if Policy F selects a different updating strategy.
stopifnot(identical(d$reference$candidate, "A"))
stopifnot(isTRUE(all.equal(
  d$target_probability,
  predict(b, tx, candidate = "A", type = "response")
)))
d$target_assessment$reliability
d$target_assessment$ROC$auc
d$candidate_assessment$comparisons

# Single-class adaptation: B and E cannot estimate a finite
# unpenalized intercept. Retention remains a separate candidate.
single <- ty
single[1:30] <- 0

e <- rs_update(
  source, target_x = tx, target_y = single,
  lambda = penalties
)
e$eligibility

# Sequential maintenance with delayed outcomes.
meta <- data.frame(
  id = paste0("T", k),
  observation = k,
  predictor_available = k,
  response_available = k
)
meta$response_available[19:20] <- 30

schedule <- data.frame(
  period = c("P1", "P2"),
  decision = c(20, 40),
  deployment = c(20, 40),
  assessment_start = c(21, 41),
  assessment_end = c(25, 45),
  assessment_date = c(25, 45),
  allocation = 0.5,
  window_start = c(1, 21),
  window_end = c(20, 40)
)

maintained <- rs_maintain(
  source, tx, ty, meta, schedule,
  source_date = 0,
  lambda = penalties,
  insufficient = "carry"
)

maintained$schedule_summary
maintained$performance
rs_report(maintained, display = FALSE, plots = FALSE)
rs_audit(maintained, seed = 2001)
}

