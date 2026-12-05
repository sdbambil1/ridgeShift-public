\name{print.ridge_risk_comparison}
\alias{print.ridge_risk_comparison}
\title{Display a Paired Target-Risk Comparison}
\usage{\method{print}{ridge_risk_comparison}(x, digits = 5L, ...)}
\arguments{
  \item{x}{A result from \code{\link{rs_compare_risk}}.}
  \item{digits}{Number of significant digits to display.}
  \item{...}{Additional arguments, currently unused.}
}
\description{
Print the contrast direction, number of matched replications, mean
selected-risk difference, and simultaneous confidence interval.
Oracle-risk and selection-regret differences are descriptive.
}
\value{The input is returned invisibly.}

\details{
The display reports each comparison as the
higher adaptation allocation minus the lower.
Positive selected-risk differences favor the
lower allocation; negative differences favor
the higher allocation.

The simultaneous intervals apply to selected
target-risk differences. Oracle-risk and
selection-regret differences are descriptive.

The \code{digits} argument controls the
number of significant digits displayed.
}

\examples{
library(ridgeShift)

# Eight matched replications at two allocations
decisions <- expand.grid(
  scenario = 'intercept_shift',
  budget = 40L,
  rule = c('minimum_mse', 'conservative'),
  replication = seq_len(8L),
  allocation = c(0.50, 0.80),
  KEEP.OUT.ATTRS = FALSE,
  stringsAsFactors = FALSE
)

decisions$oracle_risk <- 1
decisions$selected_risk <- 1.5 +
  ifelse(
    decisions$allocation == 0.80,
    0.12 + 0.01 * (decisions$replication - 4.5),
    0
  )

decisions$selection_regret <-
  decisions$selected_risk - decisions$oracle_risk

comparison <- rs_compare_risk(decisions)

print(comparison)
print(comparison, digits = 3L)
comparison$summary
}
