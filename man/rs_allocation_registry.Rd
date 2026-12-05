\name{rs_allocation_registry}
\alias{rs_allocation_registry}
\title{Construct reproducible allocation registries}
\description{
ridgeShift compares updating strategies for Gaussian and binary logistic prediction models when labeled target observations are limited.
Construct reproducible allocation registries
}
\usage{
rs_allocation_registry(allocations,
  seed = 2001L,
  registry = NULL)
}
\arguments{
\item{allocations}{Distinct finite adaptation fractions strictly between zero and one. For risk comparison, exactly two increasing fractions.}
\item{seed}{NULL where permitted, or a nonnegative integer RNG seed within R's integer limits.}
\item{registry}{NULL or a retained allocation registry compatible with the requested allocations.}
}
\details{
Default sequential randomization consumes RNG draws in execution order. Equal initial seeds do not imply equal realized folds when the fitting sequence changes.

A retained allocation registry uses L'Ecuyer-CMRG streams for source tuning and allocation-specific operations.

Within a compatible retained registry, allocation reordering or removal preserves registered stream identities. Extension preserves existing assignments when the registry itself is retained.

Independently regenerating a registry with a changed allocation set need not preserve the same mapping. Newly registered adjacent floating-point allocation identities are rejected when extending an existing registry.

Explicit folds do not require random fold construction. Registry construction restores caller RNG state; legacy sequential fitting can consume RNG draws. Failed Q7 fitting restores its initial RNG state.

The registry is a reproducibility mechanism, not a production parallel-fitting interface.
}
\value{
A ridgeShift_allocation_registry object containing registered allocations, RNG streams, seed and registry schema.
Observed return class: ridgeShift_allocation_registry.
}
\seealso{
\code{\link{rs_update}}, \code{\link{rs_sensitivity}}, \code{\link{rs_target_risk}}, \code{\link{rs_compare_risk}}, \code{\link{rs_read_data}}, \code{\link{rs_validate_data}}, \code{\link{rs_report}}, \code{\link{rs_audit}}, \code{\link{rs_validation}}, \code{\link{rs_uncertainty}}
}
\examples{
r <- rs_allocation_registry(c(0.5, 0.75), seed = 2001)
r2 <- rs_allocation_registry(0.6, registry = r)
stopifnot(identical(r$source, r2$source))
r2$allocations
}
\keyword{models}
