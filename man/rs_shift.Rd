
\name{rs_shift}
\alias{rs_shift}
\alias{print.ridge_shift_diagnostic}
\alias{summary.ridge_shift_diagnostic}
\alias{plot.ridge_shift_diagnostic}
\title{Descriptive distribution-shift diagnostics}
\description{
Compare source and target predictor distributions, dependence,
marginal ranges, fixed-model predictions and available assessment
performance without changing fitted models or updating decisions.
}
\usage{
rs_shift(
  source_x = NULL, target_x,
  source_y = NULL, target_y = NULL,
  source_model = NULL, source_summary = NULL,
  fit = NULL, source_ids = NULL, target_ids = NULL,
  source_assessment = NULL, target_assessment = NULL,
  source_role = c("unspecified", "training",
    "independent_assessment"),
  target_role = c("unspecified", "independent_assessment"),
  source_groups = NULL, target_groups = NULL,
  group_levels = NULL, min_group = 5L,
  quantiles = c(.05, .25, .5, .75, .95),
  domain = FALSE, domain_exchangeable = FALSE,
  plot_predictors = NULL,
  source_provenance = "User-supplied source information",
  target_provenance = "User-supplied target information"
)

\method{print}{ridge_shift_diagnostic}(x, ...)
\method{summary}{ridge_shift_diagnostic}(object, ...)

\method{plot}{ridge_shift_diagnostic}(x,
  type = c("location", "dispersion", "distribution",
    "correlation", "extrapolation", "predictions", "performance"),
  predictor = NULL, ...)
}
\arguments{
\item{source_x}{Named numeric predictor observations, raw observations
for a supported fitted-model transformation, or a canonical source model.}
\item{target_x}{Named target predictors or raw observations compatible
with a supported D2 model transformation.}
\item{source_y,target_y}{Optional aligned numeric responses.
NA outcomes are explicitly excluded from performance summaries.
Infinite and NaN responses are rejected.}
\item{source_model}{Optional object from
\code{\link{rs_source_model}}.}
\item{source_summary}{Declared source sample size n, named mean,
optional named sd and optional named covariance matrix.
Covariance and SD use the sample convention with divisor n - 1.}
\item{fit}{One existing ridgeShift fit. The unchanged retained
Candidate A is the model reference for both Gaussian and binary
logistic families. Gaussian fit integration retains the original
selection-validation partition. Binary fit integration requires
explicit target identities and uses the declared assessment role.
Independent binary assessment cannot overlap original source,
adaptation or selection-validation identities.
If binary A is unavailable, supported predictor diagnostics remain
available but reference-dependent predictions and assessment
are unavailable. No updating candidate is substituted.
Do not supply both fit and source_model.}
\item{source_ids,target_ids}{Unique, nonmissing observation identifiers.
Ordinary Gaussian inputs default to S1, S2 and T1, T2, and so on.
Custom predictor row names do not replace these Gaussian defaults.
Named response vectors must match the applicable identifiers
exactly and in the same order. Supply explicit identifiers
corresponding to the actual predictor rows when using custom
observation identities. Duplicate identifiers and mismatched
response names are rejected, not silently reordered or discarded.
Prediction-only inputs require their actual target row identities.
Binary inputs can retain nondefault predictor row names; supplied
identifiers must agree with those rows. Independent binary
assessment requires genuine identities disjoint from the original
fitting and selection observations.}
\item{source_assessment,target_assessment}{Optional distinct valid
assessment row indices. Existing Gaussian fitted target validation
indices cannot be replaced. Binary independent assessment uses the
supplied designated indices and verifies the applicable identities.}
\item{source_role,target_role}{Declared assessment roles.
Stored source training rows cannot be relabeled independent.
An existing fitted selection-validation partition cannot be relabeled
as an independent final test.}
\item{source_groups,target_groups}{Optional aligned character or factor
subgroup memberships. Missing memberships are recorded.}
\item{group_levels}{Optional declared groups, including empty groups.}
\item{min_group}{Minimum number of observations for each reported
subgroup comparison or labeled performance region.}
\item{quantiles}{Distinct probabilities strictly between zero and one.}
\item{domain}{Request optional domain distinguishability.}
\item{domain_exchangeable}{Explicit declaration that random within-domain
splitting is appropriate for these observations.}
\item{plot_predictors}{Predictors for retained empirical plot samples.
Defaults to the first three or fewer fitted predictors.}
\item{source_provenance,target_provenance}{Provenance declarations.}
\item{x,object}{A distribution-shift diagnostic object.}
\item{type}{Diagnostic plot type.}
\item{predictor}{Optional predictor selected for plotting.}
\item{...}{Additional method arguments.}
}
\details{
Location differences are target means minus source means.
Standardized mean differences divide by source sample SD.
Dispersion ratios divide target sample SD by source sample SD.
Undefined standardized differences and ratios remain missing.
Equal constants and differing constants are distinguished explicitly.

Predictor and prediction quantiles are empirical type-7 quantiles.
Source moments do not reconstruct empirical quantiles or ranges.
Correlations involving constant predictors remain undefined.
The aggregate correlation discrepancy is the root mean squared
difference over comparable unique off-diagonal pairs.

Range violations are strictly below source minimum or above source
maximum. The object identifies target IDs and contributing predictors.
Quantile reference violations use the smallest and largest requested
source quantile probabilities. Marginal range inclusion does not
establish multivariate support.

Squared Mahalanobis distances use source sample means and covariance.
The source must have more than p + 1 observations, strictly positive
predictor variances and a source correlation eigenvalue ratio greater
than 1e-8. Singular, nearly singular and insufficient configurations
are explicitly unsupported. No pseudoinverse or ridge stabilization
is substituted. Empirical source reference distances reuse fitted
source moments. They are not independent calibration distances.
No chi-square calibration or universal cutoff is applied.

One fixed source prediction function is used for both populations.
External model transformations follow the established D2 design
schema. Existing fitted objects use Candidate A, never the selected
updated candidate. Prediction-only models cannot predict another
source population or arbitrary new observations.

Named source moments and compatible covariance information can support
aggregate linear prediction moments without individual source rows.
D2 centered sufficient statistics can additionally support aggregate
residual mean, sample SD, MSE and RMSE. Individual residuals and MAE
are unavailable from these summaries.

Residuals are observed minus predicted. Performance measures use only
the stated assessment partition and available outcomes. Predictor and
prediction distribution summaries use all supplied predictor rows.
Missing predictors are rejected rather than imputed or silently
excluded. An input role or identity declaration does not establish
independent sampling.

Gaussian fit integration checks Candidate A validation predictions
and, when supplied, corresponding observed squared losses.
D2 fitted IDs must agree with the supplied target IDs.

Binary fit integration uses the actual stored Candidate A model,
without refitting. Its reference record identifies the candidate,
availability and provenance. When retention is unavailable, the
original source representation may provide predictor definitions
and source observations only. Reference predictions and assessments
are not fabricated. Separate candidate-assessment records, where
supported, retain their own candidate identities. They do not
replace the retained-model reference.

Explicit source_model references remain explicit, including models
supplied internally by chronological maintenance. Prediction-only
models remain restricted to their stored observation identities.
These checks do not prove externally declared provenance.

Subgroups are user-defined and exploratory. Empty and small groups
are retained. Labeled regional summaries require the stated minimum
number of observed assessment responses. Predictor and prediction
regions use source Q25 and Q75 where available, otherwise a
target predictor-only reference. No outcomes define region boundaries.

Optional domain distinguishability uses a stratified approximately
half-training and half-evaluation split within each domain, seed 2001
and L'Ecuyer-CMRG. The caller's RNG state is restored.
Centering and scaling are fitted exclusively on pooled domain-training
observations. Constant training predictors are excluded.
The classifier compares standardized source and target centroids,
with an equal-prior midpoint decision boundary. Zero scores are
assigned to source. Balanced accuracy is the mean of source and
target recall. AUC uses held-out score ranks with average ranks for
ties. The classifier is not tuned using evaluation data.
Random classification is unsupported without explicit exchangeability
or for known grouped or chronological fitted partitions.
Configured legacy Q7 fits are conservatively excluded from this
random classification diagnostic.

These diagnostics do not establish covariate shift in the formal
statistical sense, concept drift, causal mechanisms, conditional
response change or the need to refit a model. No automatic tests,
recalibration or updating decisions are performed.

Use \code{rs_report(fit = diagnostic)} and
\code{rs_audit(fit = diagnostic)} to include diagnostic summaries
and provenance. Other existing report and audit arguments remain
available. Existing ordinary updating workflows are unchanged.

Graphical methods use the current graphics device and restore
graphical parameters. Empirical plots retain only requested predictor
samples. The dispersion plot uses log2 of strictly positive SD ratios;
undefined and zero ratios remain present in the numerical table.
}
\value{
An object of class ridge_shift_diagnostic containing predictor
summaries, information availability, dependence, ranges, distance,
prediction distributions, assessment performance, subgroups,
regional summaries, optional domain-classification results,
provenance and interpretation limitations.

Binary diagnostics return a ridge_logistic_shift object containing
the predictor diagnostic object, retained-reference information,
binary links and probabilities where available, event counts and
supported independent assessments of probability loss, calibration
and discrimination.
}
\seealso{
\code{\link{rs_source_model}},
\code{\link{rs_update}},
\code{\link{rs_stability}},
\code{\link{rs_report}},
\code{\link{rs_audit}}
}
\examples{
s <- cbind(x1 = seq_len(40) / 10,
           x2 = sin(seq_len(40)))
t <- s
t[, 1] <- t[, 1] + 0.7

sy <- 1 + s[, 1] - 0.3 * s[, 2]
ty <- 1.4 + t[, 1] - 0.3 * t[, 2]

# Unlabeled predictor diagnostics.
d <- rs_shift(s, t)
summary(d)

# Fixed source-model predictions and labeled residuals.
model <- rs_source_model(
  coefficients = c(x1 = 1, x2 = -0.3),
  intercept = 1
)
labeled <- rs_shift(s, t,
  source_y = sy, target_y = ty,
  source_model = model, source_role = "training")
summary(labeled)
rs_report(fit = labeled, display = FALSE, plots = FALSE)

# Existing Gaussian fit with custom observation identities.
local({
  rownames(s) <- paste0("Historical", seq_len(nrow(s)))
  rownames(t) <- paste0("Current", seq_len(nrow(t)))
  names(sy) <- rownames(s)
  names(ty) <- rownames(t)

  set.seed(2001)
  existing <- rs_update(
    s, sy, t, ty,
    target_order = seq_len(nrow(t)),
    lambda = c(.03, .1, .3)
  )

  aligned <- rs_shift(
    s, t, source_y = sy, target_y = ty,
    fit = existing,
    source_ids = rownames(s),
    target_ids = rownames(t),
    source_role = "training"
  )

  aligned$partition
})
# The retained validation partition is not an independent final test.

# Source-summary-only diagnostics.
moments <- list(n = nrow(s), mean = colMeans(s),
  sd = apply(s, 2, sd), covariance = cov(s))
limited <- rs_shift(target_x = t, source_summary = moments)
limited$availability

# A supported external fitted source model.
raw <- data.frame(y = sy, x1 = s[, 1], x2 = s[, 2])
external <- rs_source_model(
  model = lm(y ~ x1 + x2, data = raw)
)
rs_shift(raw, as.data.frame(t), source_model = external)

# Existing updating and stability are not modified.
set.seed(2001)
fit <- rs_update(s, sy, t, ty,
  lambda = c(.01, .1, 1), target_order = seq_len(nrow(t)))
diagnostic <- rs_shift(s, t,
  source_y = sy, target_y = ty, fit = fit,
  source_role = "training")
stability <- rs_stability(fit)
rs_audit(fit = diagnostic, stability = stability)

# Optional held-out domain distinguishability.
rs_shift(s, t, domain = TRUE, domain_exchangeable = TRUE)

# Unsupported empirical source operations are explicit.
limited$ranges$status
}


 
\section{Binary logistic extension}{
See \code{\link{ridgeShift-binomial}} for supported binary model
representations, the exact penalized Bernoulli objective, proper-loss
selection, eligibility and assessment restrictions. Existing Gaussian
behavior is unchanged. Gaussian analytical population-risk and oracle
formulas are not applied to binary logistic objects.
}
 
