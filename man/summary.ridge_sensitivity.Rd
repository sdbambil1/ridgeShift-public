\name{summary.ridge_sensitivity}
\alias{print.ridge_sensitivity}
\alias{summary.ridge_sensitivity}
\alias{print.summary.ridge_sensitivity}
\title{Display Ridge Updating Decisions Across Allocations}
\usage{
\method{print}{ridge_sensitivity}(x, digits = 5L, ...)
\method{summary}{ridge_sensitivity}(object, ...)
\method{print}{summary.ridge_sensitivity}(x, digits = 5L, ...)
}
\arguments{
  \item{x}{An allocation sensitivity result or its summary.}
  \item{object}{A result from \code{\link{rs_sensitivity}}.}
  \item{digits}{Number of significant digits to display.}
  \item{...}{Additional arguments, currently unused.}
}
\description{
Display realized sample sizes and selected strategies across target
allocations. The summary also shows candidate validation scores.
Validation rows can differ across allocations. Exact risk and
selection regret appear when target population parameters were supplied.
}
\value{
The print methods return their inputs invisibly. The summary method
returns the decision and candidate tables with descriptive labels.
}

\details{
The printed result summarizes selected
updating strategies across adaptation
allocations for Rules F and G.

The summary provides allocation-level
decision information and candidate
validation scores.

The adaptation samples are nested when
the target ordering is shared.
Validation observations may differ
across allocations.

When target-population parameters are
known, exact risk and selection regret
are also available.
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

# Compare three adaptation allocations
profile <- rs_sensitivity(
  source_x, source_y,
  target_x, target_y,
  allocations = c(0.35, 0.50, 0.75)
)

# Display allocation-level selections
print(profile)

# Examine candidate and decision summaries
profile_summary <- summary(profile)
print(profile_summary)
}
