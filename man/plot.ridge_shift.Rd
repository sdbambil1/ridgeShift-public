\name{plot.ridge_shift}
\alias{plot.ridge_shift}
\title{Visualize Ridge Updating Candidates}
\usage{
\method{plot}{ridge_shift}(x, ...)
}
\arguments{
  \item{x}{An object returned by \code{rs_update()}.}
  \item{...}{Additional arguments for \code{barplot()}.}
}
\description{
Plot held-out validation MSE for candidates A through E.
}
\details{
The candidates selected by Rules F and G are identified.
These are observed validation scores, not exact
population target risks or confidence intervals.
}
\value{Returns the fitted object invisibly.}
\examples{
set.seed(2001)
x <- matrix(rnorm(100), ncol = 2)
y <- x[, 1] - x[, 2] + rnorm(50)
fit <- rs_update(x, y, x, y + 0.3)
plot(fit)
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

