\name{plot.ridge_sensitivity}
\alias{plot.ridge_sensitivity}
\title{Plot Ridge Updating Results Across Allocations}
\usage{\method{plot}{ridge_sensitivity}(x, ...)}
\arguments{
  \item{x}{A result from \code{\link{rs_sensitivity}}.}
  \item{...}{Additional graphics parameters for the first panel,
    such as \code{cex.axis} or \code{cex.lab}.}
}
\description{
Plot the selected strategy at each allocation when population risk
is unavailable. If target population parameters were supplied, plot
exact selected risk and selection regret for both rules. The risk
panel includes the lowest risk among the candidates at each split.
}
\value{The input is returned invisibly.}

\details{
The display depends on whether known target-population
parameters were supplied to \code{rs_sensitivity()}.

\strong{Without known population parameters:}

The plot shows the updating strategy selected at
each adaptation allocation.
The horizontal axis represents the percentage of
labeled target observations used for adaptation.
The vertical axis identifies the selected strategy.

Blue filled circles represent Rule F, which selects
the candidate with the lowest validation mean
squared error.

Orange open circles represent Rule G, which retains
the source model unless the best update provides
a mean paired validation improvement exceeding
one estimated standard error.

When the symbols overlap, both rules select
the same updating strategy.

\strong{With known population parameters:}

The display contains two vertically arranged panels.

The upper panel shows exact selected target risk
for both selection rules and the lowest population
risk among candidates A through E at each allocation.
The latter is labeled Oracle.

The lower panel shows selection regret, defined
as selected target risk minus oracle risk.
Zero regret means that the selected strategy
attains the lowest risk among the available candidates.

Exact population risk requires known target parameters
and is primarily intended for simulation studies.

The adaptation samples are nested when a common
target ordering is used. Validation observations
can differ across allocations.

The plot describes sensitivity to allocation.
It does not independently establish an optimal
adaptation fraction.

Additional graphics arguments supplied through
\code{...} are passed to the initial base plot.
}

\examples{
library(ridgeShift)

# Simulate a target population with an intercept shift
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

# Use one shared target ordering
target_order <- seq_len(nrow(target_x))

# Standard sensitivity analysis
observed <- rs_sensitivity(
  source_x, source_y,
  target_x, target_y,
  allocations = c(0.35, 0.50, 0.75),
  target_order = target_order
)

# Plot the selected strategy for each rule
plot(observed)

# Known parameters in this simulation
truth <- list(
  intercept = 0.3,
  beta = c(1, -0.5),
  covariance = diag(2),
  error_variance = 1
)

# Evaluate exact target risks and selection regret
with_risk <- rs_sensitivity(
  source_x, source_y,
  target_x, target_y,
  allocations = c(0.35, 0.50, 0.75),
  target_order = target_order,
  target_parameters = truth
)

# Plot exact risk and selection regret
plot(with_risk)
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


\section{Stored population-risk information}{
Complete stored population-risk results are shown in two
panels using the original allocation coordinates.
The upper panel distinguishes Policies F and G and the
candidate-set oracle, which is not a globally optimal
population predictor.
The lower panel displays their selection regrets with
a zero reference.
Incomplete, nonfinite or incompatible stored risk
information produces an informative error.
No fitting, tuning or population-risk calculation occurs
during rendering.
For known-risk plots, additional arguments may adjust
axis and label styling but not the numerical plot range.
Enlarge the active graphics device when required.
}
