\name{plot.ridge_risk_comparison}
\alias{plot.ridge_risk_comparison}
\title{Plot Paired Target-Risk Contrasts}
\usage{
\method{plot}{ridge_risk_comparison}(x, ..., by_scenario = FALSE)
}
\arguments{
  \item{x}{A result from \code{\link{rs_compare_risk}}.}
  \item{...}{Additional arguments passed to the base plot.}
  \item{by_scenario}{Draw one plot per shift scenario on a shared scale.}
}
\description{
Plot paired differences in selected target risk and their Bonferroni
simultaneous confidence intervals. Negative differences favor the
higher adaptation share. Grouped views use the intervals already
computed for the full comparison.
}
\value{The input is returned invisibly.}

\details{
Each point represents the mean paired difference
in selected target risk between two adaptation
fractions. Horizontal segments display
Bonferroni-adjusted simultaneous confidence intervals.

Differences are calculated as the higher adaptation
fraction minus the lower adaptation fraction.

The dashed vertical reference line indicates
zero difference.

A positive interval entirely to the right of zero
favors the lower adaptation fraction.
A negative interval entirely to the left of zero
favors the higher adaptation fraction.
An interval crossing zero does not establish
a difference at the stated simultaneous
confidence level.

Intervals excluding zero are displayed in blue.
Intervals including zero are displayed in grey.

With \code{by_scenario = FALSE}, all contrasts
appear in one plot.

With \code{by_scenario = TRUE}, one plot is
drawn for each scenario. All scenario views
use the same horizontal scale.

The simultaneous intervals are calculated
before plotting. Grouping changes only their
display; it does not recalculate the intervals
or reduce the comparison family.

For example, 18 contrasts remain one family
of 18 even if displayed in three scenario views.

In RStudio, use the Plots pane navigation
arrows to review successive scenario views.
}

\examples{
library(ridgeShift)

# Illustrative paired target-risk results
decisions <- expand.grid(
  scenario = c('no_shift', 'intercept_shift'),
  budget = 40L,
  rule = c('minimum_mse', 'conservative'),
  replication = seq_len(8L),
  allocation = c(0.50, 0.80),
  KEEP.OUT.ATTRS = FALSE,
  stringsAsFactors = FALSE
)

decisions$oracle_risk <- 1

difference <- ifelse(
  decisions$scenario == 'no_shift',
  0.15, -0.12
)

decisions$selected_risk <- 1.5 +
  ifelse(
    decisions$allocation == 0.80,
    difference +
      0.01 * (decisions$replication - 4.5),
    0
  )

decisions$selection_regret <-
  decisions$selected_risk - decisions$oracle_risk

comparison <- rs_compare_risk(
  decisions,
  allocations = c(0.50, 0.80)
)

# Display all four contrasts together
plot(comparison)

# Display one view per scenario
plot(comparison, by_scenario = TRUE)
}

\section{Graphics-device behaviour}{
The plotting method adjusts margins, annotation spacing
and text scaling to the available graphics-device dimensions.
Legend and supplementary label placement are adjusted where
applicable. Insufficient plotting space produces an informative
error; enlarge the active graphics device before retrying.

Monitored explicit graphical settings and corresponding
margins are restored for stable initialized graphics,
including after plotting errors. During initialization
of a previously uninitialized plotting region, base R may
recalculate effective character height and physical margins.
The user's explicit line margins, character scaling and
margin expansion are preserved. Preservation of every
derived graphical quantity is not guaranteed.
}


\section{Asymmetric confidence intervals}{
Bootstrap-t confidence intervals need not contain the
original point estimate.
The estimate and both ordered finite interval endpoints
are displayed without adjustment.
Reversed or nonfinite interval bounds are invalid.
The plotting method does not recalculate inference.
}
