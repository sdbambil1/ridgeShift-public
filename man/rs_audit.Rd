\name{rs_audit}
\alias{rs_audit}
\title{Inspect reproducibility and audit information}
\description{
ridgeShift compares updating strategies for Gaussian and binary logistic prediction models when labeled target observations are limited.
Inspect reproducibility and audit information
}
\usage{
rs_audit(fit = NULL,
  profile = NULL,
  comparison = NULL,
  seed = NULL,
  stability = NULL)
}
\arguments{
\item{fit}{A fitted ridge_shift object, ordinarily from rs_update() or a sensitivity fit. Optional for reporting and auditing when other supported results are provided.}
\item{profile}{NULL or a ridge_sensitivity result.}
\item{comparison}{NULL or a ridge_risk_comparison result.}
\item{seed}{NULL where permitted, or a nonnegative integer RNG seed within R's integer limits.}
\item{stability}{NULL or a ridge_stability result from \code{\link{rs_stability}}.}
}
\details{

Applicable advanced metadata can be retrieved with
\code{attr(audit, "ridgeShift_Q7")}.
A supplied seed is descriptive and does not independently certify the historical RNG state.

Default sequential randomization consumes RNG draws in execution order. Equal initial seeds do not imply equal realized folds when the fitting sequence changes.

A retained allocation registry uses L'Ecuyer-CMRG streams for source tuning and allocation-specific operations.

Within a compatible retained registry, allocation reordering or removal preserves registered stream identities. Extension preserves existing assignments when the registry itself is retained.

Independently regenerating a registry with a changed allocation set need not preserve the same mapping. Newly registered adjacent floating-point allocation identities are rejected when extending an existing registry.

Explicit folds do not require random fold construction. Registry construction restores caller RNG state; legacy sequential fitting can consume RNG draws. Failed Q7 fitting restores its initial RNG state.

The registry is a reproducibility mechanism, not a production parallel-fitting interface.

Audit records describe the supplied fitted objects, relevant realized plans, configuration and available reproducibility information. Legacy objects do not acquire undocumented realized validation histories.

An audit record is not unrestricted proof that the user's entire data preparation or external evaluation is leakage-free.

When stability is NULL, the existing audit interface and audit result are preserved.

When a stability object is supplied, the audit records its mode, definitions, thresholds, selection rules and interpretation limitations.

Declared replication comparisons retain their matching declarations, exclusions and effective matched-pair counts.

These records document descriptive results; they do not independently establish valid scientific matching or independent assessment.
}
\value{
With stability = NULL, the existing
\code{ridge_shift_audit} result is returned.

When stability is supplied, a list contains the existing
audit result, mode, definitions, thresholds, rules,
limitations and declared comparison information.
The existing audit result is NULL for stability-only
auditing.
}
\seealso{
\code{\link{rs_update}}, \code{\link{rs_sensitivity}}, \code{\link{rs_target_risk}}, \code{\link{rs_compare_risk}}, \code{\link{rs_read_data}}, \code{\link{rs_validate_data}}, \code{\link{rs_report}}, \code{\link{rs_validation}}, \code{\link{rs_allocation_registry}}, \code{\link{rs_uncertainty}}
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
audit <- rs_audit(fit = fit, seed = 2001)
names(audit)

stability <- rs_stability(fit)

combined <- rs_audit(
  fit = fit,
  seed = 2001,
  stability = stability)

names(combined)
}
\keyword{models}
\section{External source records}{
External audits preserve source provenance, verification
status, candidate eligibility, exclusion reasons, validation
identities and applicable risk restrictions.
}

\section{Distribution-shift diagnostics}{
A \code{ridge_shift_diagnostic} object from
\code{\link{rs_shift}} may be supplied through fit.
The audit retains diagnostic summaries, partition IDs,
group assignments, range contributors and limitations.
No automatic independence or causal claim is made.
} 

 
\section{Sequential maintenance}{
A ridge_maintenance object may be supplied as fit. The audit retains
declared availability metadata, chronological partitions, tuning plans,
candidate decisions, model lineage, assessment records and limitations.
Externally declared provenance is not independently verified.
No sequential confidence intervals are constructed.
}
 

 
\section{Binary logistic extension}{
See \code{\link{ridgeShift-binomial}} for supported binary model
representations, the exact penalized Bernoulli objective, proper-loss
selection, eligibility and assessment restrictions. Existing Gaussian
behavior is unchanged. Gaussian analytical population-risk and oracle
formulas are not applied to binary logistic objects.
}
 
