\name{rs_read_data}
\alias{rs_read_data}
\title{Import numeric prediction data}
\description{
ridgeShift compares updating strategies for Gaussian and binary logistic prediction models when labeled target observations are limited.
Import numeric prediction data
}
\usage{
rs_read_data(file,
  response,
  predictors = NULL,
  sheet = 1)
}
\arguments{
\item{file}{Existing local CSV, XLSX or XLS file path. Excel import requires readxl.}
\item{response}{Single existing numeric response-column name.}
\item{predictors}{NULL to use all other columns, or distinct selected numeric predictor-column names.}
\item{sheet}{Excel worksheet name or positive integer sheet number; not used for CSV.}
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
A ridge_shift_data object with x, y, predictor names, response name, dimensions, input path and format information.
Observed return class: ridge_shift_data.
}
\seealso{
\code{\link{rs_update}}, \code{\link{rs_sensitivity}}, \code{\link{rs_target_risk}}, \code{\link{rs_compare_risk}}, \code{\link{rs_validate_data}}, \code{\link{rs_report}}, \code{\link{rs_audit}}, \code{\link{rs_validation}}, \code{\link{rs_allocation_registry}}, \code{\link{rs_uncertainty}}
}
\examples{
f <- tempfile(fileext = '.csv')
write.csv(data.frame(y = 1:10, x = (1:10)^2),
          f, row.names = FALSE)
d <- rs_read_data(f, response = 'y')
str(d)
unlink(f)
}
\keyword{models}
