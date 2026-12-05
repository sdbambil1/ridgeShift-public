\name{rs_validate_data}
\alias{rs_validate_data}
\title{Validate source and target data}
\description{
ridgeShift compares updating strategies for Gaussian and binary logistic prediction models when labeled target observations are limited.
Validate source and target data
}
\usage{
rs_validate_data(source,
  target,
  min_source = 2L,
  min_target = 2L,
  constant = c("warn", "error", "ignore"))
}
\arguments{
\item{source}{Source data object with x and y for data validation; or a source tuning specification list for rs_validation().}
\item{target}{Target data object with x and y for data validation; or a target-adaptation tuning specification list for rs_validation().}
\item{min_source}{Minimum source row count for data validation, an integer of at least two.}
\item{min_target}{Minimum target row count for data validation, an integer of at least two.}
\item{constant}{One of warn, error or ignore, controlling constant-predictor diagnostics.}
}
\details{
Predictors must be numeric matrices or all-numeric data frames with matching definitions. Use explicit consistent coding for categorical variables.

Source and target predictor columns must agree in identity and order at fitting. Prediction checks the fitted names and aligns named new-data columns.

Ordinary fitting requires finite predictors and responses. Diagnostic and maintenance workflows have explicit restrictions for unavailable predictors, missing assessment outcomes and pending responses. Pending binary outcomes are not recoded as non-events. Handle other missingness outside the package using a scientifically justified preprocessing plan.

Fit data-dependent transformations only using information available to the relevant training stage. Do not estimate scaling, imputation or feature-selection transformations using held-out external outcomes or unavailable predictors.

The ordinary raw-data fitting workflow requires at least five source rows, five adaptation rows and two validation rows. External source representations have information-dependent requirements. Individual validation configurations may impose stronger restrictions. Computational admissibility is not statistical adequacy.

Raw-data updating requires source and labeled target observations. Supported canonical source representations may be used without individual historical source rows. Labeled target information is still required for adaptation and selection. Eligibility depends on the representation and the authorized validation design.
}
\value{
A ridge_shift_validation object describing validated dimensions, names, constant predictors and minimum sizes.
Observed return class: ridge_shift_validation.
}
\seealso{
\code{\link{rs_update}}, \code{\link{rs_sensitivity}}, \code{\link{rs_target_risk}}, \code{\link{rs_compare_risk}}, \code{\link{rs_read_data}}, \code{\link{rs_report}}, \code{\link{rs_audit}}, \code{\link{rs_validation}}, \code{\link{rs_allocation_registry}}, \code{\link{rs_uncertainty}}
}
\examples{
set.seed(2001)
sx <- cbind(x1 = sin((1:40)/5), x2 = cos((1:40)/7))
tx <- cbind(x1 = sin((1:40)/6), x2 = cos((1:40)/8))
sy <- 1 + sx[, 1] - 0.3 * sx[, 2] + sin(1:40)/5
ty <- 1.4 + 0.8 * tx[, 1] - 0.3 * tx[, 2] + cos(1:40)/5
rs_validate_data(list(x = sx, y = sy),
                 list(x = tx, y = ty))
}
\keyword{models}
