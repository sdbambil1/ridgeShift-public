
\name{rs_source_model}
\alias{rs_source_model}
\alias{rs_source_path}
\alias{print.ridge_source_model}
\alias{summary.ridge_source_model}
\alias{predict.ridge_source_model}
\alias{print.ridge_d2_fit}
\alias{summary.ridge_d2_fit}
\alias{predict.ridge_d2_fit}
\alias{plot.ridge_d2_fit}
\alias{print.ridge_d2_profile}
\alias{summary.ridge_d2_profile}
\alias{plot.ridge_d2_profile}
\title{Canonical Gaussian and binary logistic source models}
\description{
Represent existing source models and determine which updating
strategies are supported by the available source information.
}
\usage{
rs_source_model(
  model = NULL, coefficients = NULL, intercept = 0,
  predictors = NULL, center = NULL, scale = NULL,
  source_x = NULL, source_y = NULL, predictions = NULL,
  path = NULL, path_lambda = NULL, path_objective = NULL,
  sufficient = NULL, lambda = NULL,
  verification_data = NULL,
  provenance = "User-supplied source model",
  family = c("gaussian", "binomial"),
  prediction_type = c("link", "response"), alpha = 0
)

rs_source_path(object, lambda,
  adaptation_x = NULL, adaptation_y = NULL, alpha = 0)

\method{predict}{ridge_source_model}(object,
  newdata = NULL, ids = NULL, ...)

\method{predict}{ridge_d2_fit}(object, newdata,
  rule = c("F", "G"), ...)

\method{print}{ridge_source_model}(x, ...)
\method{summary}{ridge_source_model}(object, ...)
\method{print}{ridge_d2_fit}(x, ...)
\method{summary}{ridge_d2_fit}(object, ...)
\method{plot}{ridge_d2_fit}(x, ...)
\method{print}{ridge_d2_profile}(x, ...)
\method{summary}{ridge_d2_profile}(object, ...)
\method{plot}{ridge_d2_profile}(x, ...)
}
\arguments{
\item{alpha}{One fixed mixing parameter. A tagged source supplies its positive alpha when omitted from subsequent calls. See \code{\link{ridgeShift-regularization}}.}

\item{family}{Gaussian or binomial logistic model family.
Supported fitted binomial models are recognized automatically.}
\item{prediction_type}{For binary prediction-only sources, stored
linear predictors or stored event probabilities.}


\item{model}{Supported fitted lm, restricted binomial glm,
or compatible Gaussian or binomial ridge glmnet model.
See the family-specific adapter restrictions.}
\item{coefficients}{Named finite source slopes.}
\item{intercept}{Finite source intercept.}
\item{predictors}{Unique predictor identities.}
\item{center,scale}{Named centering and positive scaling parameters. Supply both or neither.}
\item{source_x,source_y}{Optional original source design and outcomes.}
\item{predictions}{Stored predictions named by unique observation
IDs. Gaussian predictions and supplied binary link predictions must
be finite. Binary response probabilities may include exact zero and
one, subject to the documented availability and loss restrictions.}
\item{path}{Compatible source coefficient path in original design units.}
\item{path_lambda}{Positive penalties matching the supplied path columns.}
\item{path_objective}{Exact ridgeShift objective identifier.}
\item{sufficient}{Gaussian-only centered source statistics:
n, x_mean, y_mean, xx, xy and yy. These do not identify a binary
logistic likelihood or supply pooled cross-validation.}
\item{lambda}{Selected external penalty or requested positive path penalties.}
\item{verification_data}{Raw observations for external prediction verification.}
\item{provenance}{Source provenance declaration.}
\item{object}{Canonical source representation or fitted external-source result.}
\item{adaptation_x,adaptation_y}{Optional adaptation observations for fixed-penalty pooling.}
\item{newdata}{Prediction observations in the required source representation.}
\item{ids}{Existing observation identifiers for prediction-only information.}
\item{rule}{Selection policy F or G.}
\item{x}{Object to print or plot.}
\item{...}{Additional method arguments.}
}
\details{
Raw source data use the existing family-specific
package algorithms.

The detailed Gaussian objective and eligibility
conventions below retain their original scope.
For binary models, see \code{\link{ridgeShift-binomial}}.

For external fitted models, Candidate A retains the supplied model.
Candidate B adds the adaptation mean residual to its predictions.
Candidate C requires a compatible source ridge path covering the
requested penalty grid. Its path member is selected using adaptation MSE.
Candidate D requires pooled cross-validation and pooled ridge refitting.
Candidate E fits ridge using target adaptation observations only.

Unavailable candidates have missing losses and are excluded from F and G.
F retains minimum validation MSE with established candidate ordering.
G retains the established paired one-standard-error switching rule.
G is not a formal hypothesis test.

The source path objective identifier is
\code{ridgeShift_mean_mse_l2_unpenalized_intercept}.
The objective is mean squared residual loss plus lambda times the
squared slope norm, with an unpenalized intercept in original design units.

An externally supplied path without supporting data or statistics is
declared rather than independently verified.

The lm adapter excludes rank deficiency, aliased coefficients,
weights, offsets, missing-row actions, unsupported transformations
and unsupported contrast specifications. Provide raw verification
observations when transformed fitted model frames do not retain
the original variables.

The glmnet adapter supports explicitly identified Gaussian ridge
fits with alpha equal to zero and an exact fitted positive penalty.
Prediction equivalence is not equivalence of fitting objectives.
The glmnet path is not automatically considered a ridgeShift path.

For centered sufficient statistics, xx is the centered predictor
cross-product matrix, xy the centered predictor-outcome cross-products,
and yy the centered outcome sum of squares. Such statistics support
source ridge paths and mathematically compatible fixed-penalty pooling.
They do not provide pooled cross-validation. Fixed-penalty pooling
is not Candidate D.

Prediction-only updating requires matching prediction names, target
row names and target response names. Prediction-only A and B cannot
predict arbitrary future observations. Population risk for such
representations is unsupported.

External retention is fixed rather than selected again by source CV.
Nonordinary outer validation requires original source rows and the
appropriate source and target metadata. Target tuning uses the
established package validation plans.

Analytical population risk is conditional on eligible fitted candidates
and supplied target-population parameters in fitted design order.
Comparative oracle and regret inference requires compatible candidate sets.

Provenance, verification status, candidate eligibility and exclusion
reasons are recorded in external-source reports and audits.
}
\value{
A Gaussian ridge_source_model object or a binary
ridge_logistic_source object inheriting from
ridge_source_model, as appropriate.
Associated methods return a coefficient path,
prediction, summary or fitted-source result.
}
\seealso{
\code{\link{rs_update}},
\code{\link{rs_sensitivity}},
\code{\link{rs_stability}}
}
\section{Adapter rejection explanations}{
Unsupported configurations are rejected without modifying the
supplied statistical model. Where identifiable, the rejection
describes the unsupported property, such as the link function,
observation weights, offsets, omitted observations or response
representation. Scientifically necessary model properties should
not be removed merely to make an adapter accept a model.
The existing adapter support restrictions remain unchanged.
}
\examples{
x <- cbind(x1 = seq_len(30) / 10,
           x2 = sin(seq_len(30)))
y <- 1 + x[, 1] - 0.4 * x[, 2]
L <- c(0.01, 0.1, 1)

source <- rs_source_model(
  coefficients = c(x1 = 1, x2 = -0.4),
  intercept = 1
)

set.seed(2001)
fit <- rs_update(source, target_x = x,
  target_y = y + 0.5, lambda = L,
  target_order = seq_len(nrow(x)))
summary(fit)
rs_stability(fit)

d <- data.frame(y = y, x1 = x[, 1], x2 = x[, 2])
lm_source <- rs_source_model(model = lm(y ~ x1 + x2, data = d))
predict(lm_source, d)

set.seed(2001)
lm_fit <- rs_update(lm_source, target_x = d,
  target_y = y + 0.5, lambda = L)

raw_source <- rs_source_model(source_x = x, source_y = y)
summary(raw_source)
rs_source_path(raw_source, L)

rownames(x) <- paste0("T", seq_len(nrow(x)))
py <- setNames(y, rownames(x))
prediction_source <- rs_source_model(
  predictors = colnames(x), predictions = py
)

set.seed(2001)
pfit <- rs_update(prediction_source,
  target_x = x, target_y = py + 0.5, lambda = L)
rs_stability(pfit)

if (requireNamespace("glmnet", quietly = TRUE)) {
  g <- glmnet::glmnet(x, y, alpha = 0, lambda = L)
  gs <- rs_source_model(model = g, lambda = g$lambda[1L])
  set.seed(2001)
  gfit <- rs_update(gs, target_x = x,
    target_y = y + 0.5, lambda = L)
  summary(gfit)
}
}


 
\section{Binary logistic extension}{
See \code{\link{ridgeShift-binomial}} for supported binary model
representations, the exact penalized Bernoulli objective, proper-loss
selection, eligibility and assessment restrictions. Existing Gaussian
behavior is unchanged. Gaussian analytical population-risk and oracle
formulas are not applied to binary logistic objects.
}
 
