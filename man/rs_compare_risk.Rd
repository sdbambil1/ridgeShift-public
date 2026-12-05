\name{rs_compare_risk}
\alias{rs_compare_risk}
\title{Compare paired replication-level risks}
\description{
ridgeShift compares updating strategies for Gaussian and binary logistic prediction models when labeled target observations are limited.
Compare paired replication-level risks
}
\usage{
rs_compare_risk(decisions,
  allocations = c(0.5, 0.8),
  conf_level = 0.95,
  method = "normal",
  bootstrap_reps = 3999L,
  seed = NULL)
}
\arguments{
\item{decisions}{Data frame of complete paired replication-level risk records, containing the required identifiers and risk columns.}
\item{allocations}{Distinct finite adaptation fractions strictly between zero and one. For risk comparison, exactly two increasing fractions.}
\item{conf_level}{Finite scalar confidence level strictly between zero and one.}
\item{method}{Method identifier; see the method-specific details for this function.}
\item{bootstrap_reps}{Integer number of bootstrap replications, at least 999 and within R's integer limits.}
\item{seed}{NULL where permitted, or a nonnegative integer RNG seed within R's integer limits.}
}
\details{

Accepted method identifiers are
\code{"normal"}, \code{"student_t"},
and \code{"bootstrap_t"}.

Risk comparison requires complete, uniquely identified paired replications across two increasing adaptation fractions.

Required columns are scenario, budget, replication, rule, allocation, selected_risk, oracle_risk and selection_regret.

Risk and regret must satisfy the established nonnegative domain and risk-decomposition checks. Differences are signed: higher allocation minus lower allocation.

The normal, Student-t and studentized bootstrap intervals use Bonferroni adjustment across scenario-budget-rule settings.

Bootstrap-t resamples replication-level paired differences. At least 999 bootstrap replicates are required; at least 95 percent must produce valid studentized statistics. Quantiles use R's type-7 convention.

Zero observed variance produces a degenerate interval, not evidence of population equivalence. The batched implementation limits bootstrap-array memory use.

Independent Monte Carlo replication identifiers must represent genuine replications. Do not manufacture them from dependent observations in one real dataset.
}
\value{
A ridge_risk_comparison object containing paired differences, summary estimates, interval information and multiplicity-family details.
Observed return class: ridge_risk_comparison.
}
\seealso{
\code{\link{rs_update}}, \code{\link{rs_sensitivity}}, \code{\link{rs_target_risk}}, \code{\link{rs_read_data}}, \code{\link{rs_validate_data}}, \code{\link{rs_report}}, \code{\link{rs_audit}}, \code{\link{rs_validation}}, \code{\link{rs_allocation_registry}}, \code{\link{rs_uncertainty}}
}
\examples{
# Arithmetic illustration, not empirical risk evidence.
d <- expand.grid(replication = 1:8,
                 allocation = c(0.5, 0.8))
d$scenario <- 'example'
d$budget <- 40L
d$rule <- 'G'
d$oracle_risk <- 1
d$selection_regret <- d$replication/32 +
  ifelse(d$allocation == 0.8, d$replication/64, 0)
d$selected_risk <- d$oracle_risk + d$selection_regret
rs_compare_risk(d, method = 'student_t')
}
\keyword{models}
\section{Oracle compatibility}{
Supplied oracle_scope values must identify compatible
candidate sets. Common-population assumptions remain required.
}

 
\section{Binary logistic extension}{
See \code{\link{ridgeShift-binomial}} for supported binary model
representations, the exact penalized Bernoulli objective, proper-loss
selection, eligibility and assessment restrictions. Existing Gaussian
behavior is unchanged. Gaussian analytical population-risk and oracle
formulas are not applied to binary logistic objects.
}
 
