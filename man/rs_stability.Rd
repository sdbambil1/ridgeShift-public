\name{rs_stability}
\alias{rs_stability}
\alias{print.ridge_stability}
\alias{summary.ridge_stability}
\alias{plot.ridge_stability}
\title{Decision Stability and Practical Materiality}
\description{
Deterministic descriptive post-processing of
existing updating decisions and predictive losses.
}
\usage{
rs_stability(object, rule = c("F", "G"),
  near_tie = NULL, materiality = NULL,
  relative_materiality = NULL, comparisons = NULL)
}
\arguments{
\item{object}{A ridge_shift object, ridge_sensitivity
object, or explicit replication data frame.}
\item{rule}{Selection rules to include.}
\item{near_tie}{Nonnegative absolute MSE tolerance.
NULL disables near-tie classification.}
\item{materiality}{Nonnegative absolute improvement
threshold in MSE units.}
\item{relative_materiality}{Nonnegative fractional
improvement threshold relative to retention.}
\item{comparisons}{Data frame of explicitly declared
paired comparisons.}
}
\details{
Replication records require design_id, replication_id,
configuration_id, rule, selected and an available
list-column containing eligible strategy identifiers.
Missing selected values must be NA.

Pairing additionally requires pair_id and a comparison
declaration containing design_id, from_configuration,
to_configuration, from_rule, to_rule and matching_design.
Identifiers must refer to a scientifically defensible
matched repetition design. Identifiers alone do not
establish scientific comparability.

Selection frequencies use nonmissing selections as
denominators. Candidate availability is reported
separately. Joint transition proportions divide by
all valid matched pairs. Conditional proportions divide
by the corresponding row or column total.
Empty conditioning groups return NA.

Absolute improvement is retention validation MSE
minus candidate validation MSE. Relative improvement
divides by retention MSE and is undefined at zero.
Materiality requires strict threshold exceedance.

Unavailable candidates remain distinct from available
candidates that were not selected. Missing retention
risk or an unrepresentable relative ratio yields NA.

An empty replication input returns a typed empty
frequency table. Zero eligible matched pairs return
a typed empty paired-risk table.

Optional assessment_risk, assessment_id and logical
assessment_independent fields identify common independent
assessment risks. Optional population_risk and
population_id identify analytical population risks.
Oracle risk and selection regret may additionally
be supplied as oracle_risk and selection_regret.
Population and assessment identifiers must identify
the same risk definition and evaluation basis.

Optional risk fields are validated on all supplied
replication records, including unmatched records.
Observed risks must be finite and nonnegative.
Missing risks may be represented by NA.

Observed selection regret requires both selected
population risk and oracle risk, and must agree with
their difference within scale-relative floating-point
tolerance. Oracle risk cannot exceed selected risk
beyond numerical rounding tolerance.

Regret is reported for matched pairs only when a
common population-risk basis is established.
The oracle is relative to the available candidate
set for the corresponding record.

Transition heatmaps place the from strategy on the
horizontal axis and the to strategy on the vertical
axis. Displayed cells and joint proportions use
the same orientation.

Risk differences are to minus from.
Validation improvement is retention minus candidate.
No cross-allocation validation MSE differences are
interpreted as common-sample predictive-risk differences.

These summaries do not modify Rules F or G.
They are not confidence levels, significance tests,
posterior probabilities or probabilities of optimality.
}
\value{
An object of class ridge_stability containing
available descriptive statistics, denominators,
pairing exclusions and interpretation limitations.
}
\examples{
records <- data.frame(
  design_id = 'example',
  replication_id = c('1', '2'),
  configuration_id = 'allocation_50',
  rule = 'F',
  selected = c('A', 'B'))
records$available <- rep(list(LETTERS[1:5]), 2)
rs_stability(records)

records$pair_id <- records$replication_id
other <- records
other$configuration_id <- 'allocation_80'
other$selected <- c('B', 'B')

comparison <- data.frame(
  design_id = 'example',
  from_configuration = 'allocation_50',
  to_configuration = 'allocation_80',
  from_rule = 'F',
  to_rule = 'F',
  matching_design = 'same synthetic repetitions')

rs_stability(
  rbind(records, other),
  comparisons = comparison)
}
\section{External candidate eligibility}{
Unavailable candidate losses remain missing and are excluded
from eligibility-dependent calculations. Exclusion reasons
remain in the original fitted source-model object.
}

 
\section{Sequential maintenance}{
For a ridge_maintenance object from \code{\link{rs_maintain}},
the function returns descriptive temporal selection frequencies,
adjacent-period transitions, F/G agreement, candidate availability,
materiality and deployment transitions. Missing decisions remain
missing. Periods are not independent replications. Explicit replication
comparisons are not supported for sequential maintenance.
}
 

 
\section{Binary logistic extension}{
See \code{\link{ridgeShift-binomial}} for supported binary model
representations, the exact penalized Bernoulli objective, proper-loss
selection, eligibility and assessment restrictions. Existing Gaussian
behavior is unchanged. Gaussian analytical population-risk and oracle
formulas are not applied to binary logistic objects.
}
 
