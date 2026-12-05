
\name{rs_maintain}
\alias{rs_maintain}
\alias{print.ridge_maintenance}
\alias{summary.ridge_maintenance}
\alias{plot.ridge_maintenance}
\title{Sequential Gaussian Model Maintenance}
\description{
Evaluate a declared sequence of Gaussian model-maintenance decisions
using explicit observation, predictor, response, decision, deployment
and assessment dates.
}
\usage{
rs_maintain(source_model, target_x, target_y, metadata,
  schedule, source_date, source_meta = NULL,
  window = c("fixed", "rolling", "expanding"),
  lookback = NULL, start = NULL,
  reference = c("original", "deployed"),
  rule = c("F", "G"),
  deployment = c("selected", "retain_previous"),
  insufficient = c("none", "carry"),
  lambda = 10^seq(-4, 2, length.out = 25L),
  cv_folds = 5L,
  diagnostic = c("none", "original", "recent"),
  prediction_available = NULL,
  uncertainty = NULL, seed = 2001L,
  loss = c("log_loss", "brier"))

\method{print}{ridge_maintenance}(x, ...)

\method{summary}{ridge_maintenance}(object, ...)

\method{plot}{ridge_maintenance}(x,
  type = c("timeline", "selection", "performance",
    "cumulative", "availability", "shift", "materiality"), ...)
}
\arguments{

\item{loss}{Proper loss used when the source model is binomial.
Gaussian maintenance retains its established MSE criterion.}


\item{source_model}{A supported D2 source representation created by
\code{rs_source_model}. Raw source data are fitted once using historical
chronological tuning. Other source representations retain their supplied
original coefficients or aligned predictions.}
\item{target_x}{Target predictor matrix or compatible raw predictor
data frame for a supported transformed source model. Rows must follow
the supplied chronological metadata.}
\item{target_y}{Numeric target responses. Responses not yet available
may be NA; responses declared available when used must be finite.}
\item{metadata}{Data frame with id, observation, predictor_available
and response_available columns, aligned to target rows.}
\item{schedule}{Data frame with period, decision, deployment,
assessment_start, assessment_end, assessment_date and allocation.
Fixed windows additionally require window_start and window_end.}
\item{source_date}{Declared original model availability date.
All time fields must use a common numeric scale or Date values.}
\item{source_meta}{Required corresponding availability metadata when
individual source training observations are supplied.}
\item{window}{Fixed, rolling or expanding observation windows.}
\item{lookback}{Positive rolling-window length in the common time units.}
\item{start}{Explicit expanding-window start.}
\item{reference}{Original source or most recently deployed model.}
\item{rule}{Existing selection Policy F or G.}
\item{deployment}{Deploy the selected candidate or retain the preceding
deployment. Selection and deployment are recorded separately.}
\item{insufficient}{No deployment for an unsupported maintenance
decision, or explicit carry-forward of the preceding deployed model.}
\item{lambda}{At least two distinct positive ridge penalties.}
\item{cv_folds}{Maximum number of deterministic historical assessment
origins per inner tuning plan. At least two valid origins are required.}
\item{diagnostic}{Optional decision-time D3 diagnostics against the
original source or preceding available predictor window.}
\item{prediction_available}{Named dates for all supplied prediction-only
IDs. Required for prediction-only sources.}
\item{uncertainty}{An optional declared uncertainty request. Sequential
inferential uncertainty is currently unsupported; requests are recorded
without constructing invalid intervals.}
\item{seed}{Declared seed. D4's chronological partitions and tuning
plans are deterministic and do not consume random draws.}
\item{x, object}{A sequential maintenance result.}
\item{type}{One of seven descriptive graphical summaries.}
\item{...}{Reserved S3 arguments.}
}
\details{
Fixed windows are explicitly declared inclusive observation intervals.
Rolling windows are (decision-lookback, decision]; expanding windows
are [start, decision]. Predictor and response availability are checked
separately. Availability exactly at a maintenance decision is included.

Adaptation takes the earlier stabilized-floor allocation and validation
takes the remaining chronological rows. There is no random reordering.
Tied observation times crossing the split, unavailable training labels,
predictors unavailable at validation origins, and reuse of observations
previously consumed by the deployed reference can invalidate a split.
Invalid generated splits are reported as unsupported rather than
silently repaired.

At each decision, only observations in the prescribed window
with predictors available by that decision are considered.
Responses available by that decision determine the labeled
adaptation--validation allocation. Adaptation takes the earlier
chronological rows and validation takes the remaining rows.

Adaptation observations and response availability must strictly
precede the first validation observation. Adaptation predictors
must be available by that origin; validation predictors must be
available at their observation times and validation outcomes by
the decision. The reference model must already be available at
the validation origin, and previously consumed reference
information cannot be reused as new validation information.

For example, weekly observations whose outcomes arrive two days
later can support the existing contiguous partition, subject to
the remaining information and tuning requirements. An eight-day
outcome delay exceeds this weekly separation and can invalidate
the same boundary. Increasing window length alone does not
necessarily resolve such a restriction.

The status \code{chronological_partition_unavailable} identifies
an infeasible prescribed information partition. With
\code{insufficient = "carry"}, the preceding model is carried
forward; this does not establish successful updating. No automatic
temporal gap, row reallocation or window optimization is performed.

Inner tuning uses existing ridgeShift validation-plan and ridge-path
implementations with chronological training and assessment indices.
Training information must be strictly available before each inner
assessment origin. At least two valid origins are required.

A through E preserve their established definitions. The existing D2
joint F/G workflow requires valid retention and successful target-only
tuning. Source-dependent operations remain unavailable when their
information is absent. If pooled chronological tuning is unsupported,
a compatible source path can still support C without fitting D.

Newly fitted deployments retain coefficients and the actual fitted
predictor transformation but do not inherit original training rows,
paths or sufficient statistics. Retaining an existing model preserves
its existing source information. A prediction-only representation can
evaluate supplied aligned IDs only, subject to prediction availability.
Intercept recalibration retains that restriction. A genuinely
coefficient-based fitted replacement can predict compatible new rows.

All maintenance decisions are completed before retrospective assessment.
Assessment starts strictly after the decision and no earlier than
deployment. Prediction time is the later of observation and predictor
availability. A response preceding prediction time is not scored.
Predictions and labels available exactly at their declared assessment
boundary may be scored when the model was already available.

Assessment is fixed-vintage follow-up, not a claim that a model remained
operationally active throughout its entire follow-up interval.
Overlapping assessment windows explicitly retain repeated IDs.

Cumulative observation-weighted metrics use scored occurrences.
Equal-period metrics average nonempty period means; corresponding RMSE
is the square root of the equal-period MSE. Comparisons use common
assessment observations for each strategy pair. Previous, F, G and E
are alternatives conditional on the realized maintenance history,
not independently propagated recursive deployment policies.

No sequential IID, HAC or clustered interval is automatically
constructed. Population risk is not inferred from assessment losses.
The package does not optimize maintenance schedules, allocations or
windows, identify causal shift mechanisms, or trigger automatic
retraining.

Source dates, external training histories and metadata remain caller
declarations. The interface verifies their internal consistency.
}
\value{
An object of class ridge_maintenance containing the schedule, declared
metadata, information partitions, candidate status and losses,
selection and deployment decisions, compact model lineage,
decision-time diagnostics, independent assessment records, cumulative
descriptive summaries, common-assessment comparisons, stability,
randomization information and explicit limitations.
}
\seealso{
\code{\link{rs_source_model}},
\code{\link{rs_update}},
\code{\link{rs_stability}},
\code{\link{rs_shift}},
\code{\link{rs_report}},
\code{\link{rs_audit}}
}
\examples{
# Weekly binary observations with genuinely delayed outcomes.
local({
  k <- seq_len(30)
  day <- as.Date("2025-01-06") + 7 * (k - 1)
  id <- paste0("Week", k)
  x <- cbind(x1 = sin(k * .37), x2 = cos(k * .21))
  rownames(x) <- id
  y <- setNames(rep(c(0, 1, 0, 1, 1, 0),
                    length.out = length(k)), id)
  y[25] <- NA_real_

  meta <- data.frame(
    id = id, observation = day,
    predictor_available = day,
    response_available = day + 2
  )

  schedule <- data.frame(
    period = "P1", decision = day[25],
    deployment = day[25] + 1,
    assessment_start = day[26],
    assessment_end = day[30],
    assessment_date = day[30] + 8,
    allocation = .5, window_start = day[1],
    window_end = day[25]
  )

  source <- rs_source_model(
    coefficients = c(x1 = .7, x2 = -.4),
    intercept = -.6, family = "binomial"
  )

  maintained <- rs_maintain(
    source, x, y, meta, schedule,
    source_date = day[1] - 14,
    window = "fixed", rule = "F",
    lambda = c(.03, .1, .3),
    diagnostic = "none", seed = 2001
  )

  maintained$schedule_summary
  maintained$performance
})
# Selection and deployment must be interpreted from their actual records.

k <- seq_len(50)
x <- cbind(x1 = k / 10, x2 = sin(k))
y <- 2 + x[, 1] - 0.3 * x[, 2]

meta <- data.frame(
  id = paste0("T", k),
  observation = k,
  predictor_available = k,
  response_available = k
)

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

source <- rs_source_model(
  coefficients = c(x1 = 1, x2 = -0.3),
  intercept = 0
)

a <- rs_maintain(
  source, x, y, meta, schedule,
  source_date = 0,
  lambda = c(0.01, 0.1)
)

a
summary(a)
rs_stability(a)

b <- rs_maintain(
  source, x, y, meta, schedule,
  source_date = 0,
  window = "rolling", lookback = 20,
  reference = "deployed",
  lambda = c(0.01, 0.1)
)

meta$response_available[19:20] <- 30

c <- rs_maintain(
  source, x, y, meta, schedule,
  source_date = 0,
  window = "expanding", start = 1,
  insufficient = "carry",
  lambda = c(0.01, 0.1)
)

c$schedule_summary
c$comparisons$cumulative

j <- seq_len(30)
sx <- cbind(x1 = j / 10, x2 = cos(j))
sy <- sx[, 1] - 0.3 * sx[, 2]

sm <- data.frame(
  id = paste0("S", j),
  observation = j - 31,
  predictor_available = j - 31,
  response_available = j - 31
)

raw_source <- rs_source_model(
  source_x = sx,
  source_y = sy
)

d <- rs_maintain(
  raw_source, x, y, meta, schedule,
  source_date = 0,
  source_meta = sm,
  diagnostic = "original",
  lambda = c(0.01, 0.1)
)

rs_report(d, display = FALSE, plots = FALSE)
rs_audit(d, seed = 2001)
}


 
\section{Binary logistic extension}{
See \code{\link{ridgeShift-binomial}} for supported binary model
representations, the exact penalized Bernoulli objective, proper-loss
selection, eligibility and assessment restrictions. Existing Gaussian
behavior is unchanged. Gaussian analytical population-risk and oracle
formulas are not applied to binary logistic objects.
}
 
