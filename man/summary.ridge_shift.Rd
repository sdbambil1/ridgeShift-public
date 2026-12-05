\name{summary.ridge_shift}
\alias{print.ridge_shift}
\alias{summary.ridge_shift}
\alias{print.summary.ridge_shift}
\title{Display a Ridge Updating Decision}
\usage{
\method{print}{ridge_shift}(x, ...)
\method{summary}{ridge_shift}(object, ...)
\method{print}{summary.ridge_shift}(x, digits = 5L, ...)
}
\arguments{
  \item{x}{A fitted ridge update or a summary of one.}
  \item{object}{A fit from \code{\link{rs_update}} or one
    fitted split from \code{\link{rs_sensitivity}}.}
  \item{digits}{Number of significant digits to display.}
  \item{...}{Additional arguments, currently unused.}
}
\description{
Display the realized split, selected strategies, candidate validation
errors, and evidence behind the conservative decision. Exact target
risk and regret appear when the fit contains target-risk results.
}
\value{
The print methods return their inputs invisibly. The summary method
returns a list with candidate scores, conservative-rule diagnostics,
and exact target-risk results when available.
}

\details{
The printed fit reports the selected updating
strategy under Rules F and G.

Rule F uses the smallest validation mean
squared error. Rule G uses conservative
selection based on paired validation
improvement relative to retention.

The summary provides candidate validation
scores and the evidence behind the
conservative selection decision.

When known target-population parameters
were supplied, exact target risk and
selection regret are also reported.
}

\examples{
library(ridgeShift)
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

fit <- rs_update(
  source_x, source_y,
  target_x, target_y,
  allocation = 0.50
)

# Display the selected candidate for each rule
print(fit)

# Examine validation scores and diagnostics
fit_summary <- summary(fit)
print(fit_summary)
}
