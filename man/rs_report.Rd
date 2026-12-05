\name{rs_report}
\alias{rs_report}
\title{Report statistical updating results}
\description{
ridgeShift compares updating strategies for Gaussian and binary logistic prediction models when labeled target observations are limited.
Report statistical updating results
}
\usage{
rs_report(fit = NULL,
  profile = NULL,
  comparison = NULL,
  digits = 5L,
  display = interactive(),
  plots = interactive(),
  stability = NULL)
}
\arguments{
\item{fit}{A supported Gaussian or binary updating fit,
distribution-shift diagnostic or sequential-maintenance result.
Ordinary Gaussian fits inherit from ridge_shift. Binary fits use
ridge_logistic_fit. Optional when another supported result is supplied.}
\item{profile}{NULL or a supported Gaussian or binary
allocation-sensitivity result.}
\item{comparison}{NULL or a ridge_risk_comparison result.}
\item{digits}{Requested numerical presentation precision.
Ordinary Gaussian reports retain their established table-rounding
and HTML-formatting conventions. Binary summaries use the requested
number of significant digits during console printing. Binary precision
must be a finite numeric value between 1 and 12 and is converted to
an integer for printing. Stored results and returned summaries
are not rounded by binary reporting. Historical specialized Gaussian
display behavior is unchanged.}
\item{display}{Logical control for optional presentation.
Ordinary Gaussian statistical tables are printed to the console
regardless of this argument; TRUE additionally requests their HTML
display. Specialized Gaussian and binary result objects use TRUE
to request their optional console presentation.
Graphical presentation is controlled independently by plots.}
\item{plots}{Logical control for optional plotting of supplied result objects.}
\item{stability}{NULL or a supported Gaussian or binary
stability result from \code{\link{rs_stability}}. A descriptive
stability result may be supplied alone or with compatible fitted
analysis results. Do not mix Gaussian and binary report objects.}
}
\details{
Ordinary Gaussian statistical reports print console
tables even when display=FALSE. The display argument
controls their optional HTML presentation.

External Gaussian fits, diagnostics, maintenance
objects and stability-only reports retain their
existing specialized presentation conventions.
Binary reporting follows the specialized-object
convention: display=FALSE suppresses console
presentation, while display=TRUE prints summaries
using the requested digits.
Binary reporting does not open an HTML viewer.
When display=FALSE and plots=FALSE, binary reporting
returns its results invisibly without presentation.

The plots argument controls optional graphical display independently of display. The returned tables are available as an R object for further inspection.

For reproducible noninteractive workflows use display=FALSE and plots=FALSE. Inspect the returned tables and use rs_audit for reproducibility information.

Automatic interpretations describe the supplied statistical results. They do not establish an optimal allocation, external predictive superiority or formal significance.

When stability is NULL, the historical reporting interface, argument defaults and returned tables are preserved.

When stability is supplied, the returned list contains existing report results and the supplied stability object. Existing results are NULL for a stability-only report.

The stability object is printed when display is TRUE. Supplying stability does not automatically produce stability graphics. Use its plot method in the RStudio Plots pane.
}
\value{
Ordinary Gaussian reporting returns its established statistical
tables. Its stability integration retains the existing and
stability list structure. Specialized external-model, diagnostic
and maintenance reports retain their corresponding established
Gaussian structures.

Binary reporting returns an invisible list with family equal
to binomial and named summaries of supplied compatible objects.
A supplied binary stability object is retained directly.
Binary precision and display settings affect presentation,
not the returned numerical values or audit objects.
}
\seealso{
\code{\link{rs_update}}, \code{\link{rs_sensitivity}}, \code{\link{rs_target_risk}}, \code{\link{rs_compare_risk}}, \code{\link{rs_read_data}}, \code{\link{rs_validate_data}}, \code{\link{rs_audit}}, \code{\link{rs_validation}}, \code{\link{rs_allocation_registry}}, \code{\link{rs_uncertainty}}
}
\examples{
set.seed(2001)
sx <- cbind(x1 = sin((1:40)/5), x2 = cos((1:40)/7))
tx <- cbind(x1 = sin((1:40)/6), x2 = cos((1:40)/8))
sy <- 1 + sx[, 1] - 0.3 * sx[, 2] + sin(1:40)/5
ty <- 1.4 + 0.8 * tx[, 1] - 0.3 * tx[, 2] + cos(1:40)/5
penalties <- c(0.001, 0.01, 0.1, 1)
fit <- rs_update(sx, sy, tx, ty, allocation = 0.5,
                 lambda = penalties, target_order = 1:40)
tables <- rs_report(fit = fit, display = FALSE,
                    plots = FALSE)
names(tables)

stability <- rs_stability(fit)

combined <- rs_report(
  fit = fit,
  display = FALSE,
  plots = FALSE,
  stability = stability)

names(combined)
}
\keyword{models}
\section{External source records}{
External reports preserve source provenance, verification
status, candidate eligibility, exclusion reasons and
validation information.
}

\section{Distribution-shift diagnostics}{
A \code{ridge_shift_diagnostic} object from
\code{\link{rs_shift}} may be supplied through fit.
The diagnostic report includes provenance, assessment
roles, information availability and limitations.
Ordinary fit and profile reporting are unchanged.
} 

 
\section{Sequential maintenance}{
A ridge_maintenance object may be supplied as fit. Its report contains
the sequential schedule, assessment performance, descriptive comparisons,
diagnostics and stability. Optional display and plotting are controlled
by the existing arguments. The report does not refit models.
}
 

 
\section{Binary logistic extension}{
See \code{\link{ridgeShift-binomial}} for supported binary model
representations, the exact penalized Bernoulli objective, proper-loss
selection, eligibility and assessment restrictions. Existing Gaussian
behavior is unchanged. Gaussian analytical population-risk and oracle
formulas are not applied to binary logistic objects.
}
 
