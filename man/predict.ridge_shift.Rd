\name{predict.ridge_shift}
\alias{predict.ridge_shift}
\title{Predict with a selected ridge update}
\usage{\method{predict}{ridge_shift}(object, newdata, rule = c("F", "G"), ...)}
\arguments{
  \item{object}{A \code{ridge_shift} fit.}
  \item{newdata}{Finite numeric predictor matrix. Named fits require
    the fitted predictor names. Unnamed fits use column order.}
  \item{rule}{Minimum validation MSE (\code{"F"}) or conservative
    selection (\code{"G"}).}
  \item{...}{Additional arguments, currently unused.}
}
\description{Predict using the candidate selected by the specified rule.}
\value{A numeric vector of predictions.}
\seealso{\code{\link{rs_update}}}

\details{

Finite input values do not guarantee finite computed predictions.
Unsupported prediction overflow is rejected with an informative numerical-scale error.

Predictions use the candidate ridge model selected
by the specified selection rule.

Rule F selects the candidate with the lowest
validation mean squared error.

Rule G uses conservative selection: the source
model is retained unless the best update provides
a mean paired validation improvement exceeding
one estimated standard error.

The \code{newdata} argument must be a finite
numeric matrix containing one row per observation
and one column per fitted predictor.

When predictor names were used during fitting,
\code{newdata} must contain exactly those names.
The prediction method automatically matches
named columns to their fitted order.

When the fitted predictors are unnamed,
the columns of \code{newdata} must follow
the original fitted predictor order.

The returned numeric vector contains one
prediction per row of \code{newdata}.
The two rules may produce identical predictions
if they select the same candidate model.
}

\examples{
library(ridgeShift)

# Simulate source and target samples
set.seed(2001)

source_x <- cbind(
  x1 = rnorm(100),
  x2 = rnorm(100)
)

target_x <- cbind(
  x1 = rnorm(80),
  x2 = rnorm(80)
)

source_y <- source_x[, 'x1'] -
  0.5 * source_x[, 'x2'] + rnorm(100)

target_y <- 0.3 + target_x[, 'x1'] -
  0.5 * target_x[, 'x2'] + rnorm(80)

# Fit candidate updating models
fit <- rs_update(
  source_x, source_y,
  target_x, target_y,
  allocation = 0.50
)

# New observations with named predictors
new_x <- rbind(
  c(x1 = 0.5, x2 = -0.2),
  c(x1 = 1.0, x2 = 0.6)
)

# Predict using Rule F: minimum validation MSE
pred_f <- predict(fit, newdata = new_x, rule = 'F')

# Predict using Rule G: conservative selection
pred_g <- predict(fit, newdata = new_x, rule = 'G')

# Compare the two sets of predictions
data.frame(
  observation = seq_len(nrow(new_x)),
  rule_F = pred_f,
  rule_G = pred_g
)

# Named columns may be supplied in another order
reordered <- new_x[, c('x2', 'x1'), drop = FALSE]
pred_reordered <- predict(
  fit, newdata = reordered, rule = 'G'
)

stopifnot(isTRUE(all.equal(pred_g, pred_reordered)))
}

\section{Predictor identity}{
Prediction data may be a numeric matrix or
an all-numeric data frame.
Supplied predictor names must be unique,
nonmissing, and nonempty.
Named fits align prediction columns by name.
Unnamed fits use the original column order.
Ambiguous legacy fitted predictor identities
produce an informative error rather than being
silently renamed or repaired.
}
\section{External predictions}{
External-source fits preserve supported model-matrix
transformations. Prediction-only A and B require existing
observation identities and unchanged predictor rows.
}
