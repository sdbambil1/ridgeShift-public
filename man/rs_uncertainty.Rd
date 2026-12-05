\name{rs_uncertainty}
\alias{rs_uncertainty}
\title{Configure paired-loss covariance diagnostics}
\description{
ridgeShift compares updating strategies for Gaussian and binary logistic prediction models when labeled target observations are limited.
Configure paired-loss covariance diagnostics
}
\usage{
rs_uncertainty(method = c("iid", "hac", "cluster"),
  lag = NULL,
  time = NULL,
  groups = NULL,
  experimental_G = FALSE)
}
\arguments{
\item{method}{Method identifier; see the method-specific details for this function.}
\item{lag}{Required nonnegative integer HAC bandwidth, smaller than the realized validation sample size; otherwise NULL.}
\item{time}{Optional HAC times aligned with all target rows; otherwise metadata times are used.}
\item{groups}{Optional cluster identifiers aligned with all target rows; otherwise metadata groups are used.}
\item{experimental_G}{Logical scalar requesting the separate experimental dependence-adjusted decision.}
}
\details{
For each validation observation form the four paired improvements: loss(A) minus loss(B), loss(C), loss(D) and loss(E). The target diagnostic is the covariance matrix of their sample means, conditional on the fitted candidates and realized validation design.

IID covariance is the centered cross-product matrix divided by n*(n-1). It assumes independent observations with an appropriate common sampling interpretation.

Bartlett HAC uses ordered observations and weights 1-h/(lag+1) for lags h=1,...,lag. Autocovariances use denominator n and the final long-run covariance is divided by n-1.

HAC requires an explicit integer lag from zero through n-1 and appropriately ordered equally spaced times. Irregular observation times are unsupported.

One-way cluster covariance aggregates centered improvements within groups, using G/(G-1) times the cross-product of cluster sums divided by n^2.

Clusters must provide a defensible independent-cluster sampling interpretation. Few clusters, dominant clusters and short validation samples can produce unreliable diagnostics.

Experimental G substitutes the requested covariance-based standard error for the conventional IID threshold. It remains distinct from ordinary G and is not a formal hypothesis test.

Neither covariance correction nor more conservative selection removes selection-induced optimism or guarantees improved prediction.
}
\value{
A ridgeShift_uncertainty configuration list.
Observed return class: ridgeShift_uncertainty.
}
\seealso{
\code{\link{rs_update}}, \code{\link{rs_sensitivity}}, \code{\link{rs_target_risk}}, \code{\link{rs_compare_risk}}, \code{\link{rs_read_data}}, \code{\link{rs_validate_data}}, \code{\link{rs_report}}, \code{\link{rs_audit}}, \code{\link{rs_validation}}, \code{\link{rs_allocation_registry}}
}
\examples{
set.seed(2001)
sx <- cbind(x1 = sin((1:40)/5), x2 = cos((1:40)/7))
tx <- cbind(x1 = sin((1:40)/6), x2 = cos((1:40)/8))
sy <- 1 + sx[, 1] - 0.3 * sx[, 2] + sin(1:40)/5
ty <- 1.4 + 0.8 * tx[, 1] - 0.3 * tx[, 2] + cos(1:40)/5
penalties <- c(0.001, 0.01, 0.1, 1)
u <- rs_uncertainty(method = 'iid', experimental_G = TRUE)
fit <- rs_update(sx, sy, tx, ty, lambda = penalties,
                 uncertainty = u, target_order = 1:40)
fit$q7$uncertainty$standard_errors
}
\keyword{models}
