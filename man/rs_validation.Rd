\name{rs_validation}
\alias{rs_validation}
\title{Configure tuning and selection validation}
\description{
ridgeShift compares updating strategies for Gaussian and binary logistic prediction models when labeled target observations are limited.
Configure tuning and selection validation
}
\usage{
rs_validation(source = NULL,
  pooled = NULL,
  target = NULL,
  partitions = NULL,
  source_meta = list(),
  target_meta = list(),
  partition_mode = c("ordinary", "chronological", "grouped"),
  randomization = c("sequential", "registry"),
  registry = NULL,
  audit = c("compact", "full"))
}
\arguments{
\item{source}{Source data object with x and y for data validation; or a source tuning specification list for rs_validation().}
\item{pooled}{NULL or pooled-model tuning specification, optionally allocation-specific.}
\item{target}{Target data object with x and y for data validation; or a target-adaptation tuning specification list for rs_validation().}
\item{partitions}{NULL or allocation-specific adaptation and validation index records.}
\item{source_meta}{List of source identifiers and applicable time, label availability, predictor availability or group metadata.}
\item{target_meta}{List of target metadata aligned with all target rows.}
\item{partition_mode}{One of ordinary, chronological or grouped, controlling outer partition restrictions.}
\item{randomization}{Sequential or registry randomization.}
\item{registry}{NULL or a retained allocation registry compatible with the requested allocations.}
\item{audit}{Compact or full storage of realized validation and tuning information.}
}
\details{
Binary updating uses the stabilized-floor adaptation count. Without an explicit partition record, the first adaptation-count entries of target_order form the adaptation set and the remaining entries form the selection-validation set. When target_order is omitted, ordinary and grouped binary workflows use supplied row order; chronological binary workflows order by declared observation time. All applicable group, identity and information-availability restrictions still apply. Explicit partitions must have the required sizes. Ordinary binary tuning assigns fold identities cyclically in the supplied fitting-set order, using five folds by default or fewer when required by sample size. The default fold count is min(5, n); explicit ordinary specifications may choose a supported fold count. Determinism establishes repeatability, not statistical representativeness. Outcome-, risk-score- or subgroup-ordered observations can produce unsuitable partitions or folds. For exchangeable observations, a scientifically justified random ordering or explicit fold assignment may be supplied. Do not indiscriminately shuffle temporal or dependent data. Use compatible chronological or grouped validation plans where appropriate and respect all declared information availability restrictions. Binary allocation RNG registries are unsupported.

Source, pooled and target tuning plans operate on their own fitting information sets. The final target-selection sample is distinct from the target adaptation sample.

The ordinary generator uses method='ordinary' and k. Explicit plans can supply fold_id, splits containing train and assess indices, or a compatible plan object.

Chronological generators use method='chronological', initial, horizon and optional step, window and gap. Omitting window permits expanding-window validation; specifying window requests a rolling restriction.

Temporal metadata use ids, time, label_available and predictor_available. Training event times plus the gap must precede assessment origins; training labels must be available strictly before the origin, and training predictors must be available by it.

Grouped validation uses method='grouped', k and group identifiers. Training and assessment groups must be disjoint. Grouped outer partitions also separate validation groups from source and adaptation groups.

Explicit temporal or grouped plans should include the corresponding restriction and compatible metadata. Explicit indices refer to the information set for that tuning role.

Gaussian nonordinary outer validation requires explicit target_order or allocation-specific partitions. Binary default ordering is family-specific; see the deterministic binary partitioning description. Each partition contains adaptation and validation indices of the required sizes.

The built-in partition modes are ordinary, chronological and grouped. No combined chronological-and-grouped generator is advertised.

A valid index plan does not establish that user-prepared predictors or transformations are leakage-free. External assessment observations and outcomes must be held out from fitting, tuning and candidate selection. This information-set restriction does not require stochastic independence between chronological observations.

In Gaussian workflows, default sequential randomization consumes RNG draws in execution order. Equal initial seeds do not imply equal realized folds when the fitting sequence changes.

A retained allocation registry uses L'Ecuyer-CMRG streams for source tuning and allocation-specific operations.

Within a compatible retained registry, allocation reordering or removal preserves registered stream identities. Extension preserves existing assignments when the registry itself is retained.

Independently regenerating a registry with a changed allocation set need not preserve the same mapping. Newly registered adjacent floating-point allocation identities are rejected when extending an existing registry.

Explicit folds do not require random fold construction. Registry construction restores caller RNG state; legacy sequential fitting can consume RNG draws. Failed Q7 fitting restores its initial RNG state.

The registry is a reproducibility mechanism, not a production parallel-fitting interface.

Predictors must be numeric matrices or all-numeric data frames with matching definitions. Use explicit consistent coding for categorical variables.

Source and target predictor columns must agree in identity and order at fitting. Prediction checks the fitted names and aligns named new-data columns.

Ordinary fitting requires finite predictors and responses. Diagnostic and maintenance workflows have explicit restrictions for unavailable predictors, missing assessment outcomes and pending responses. Pending binary outcomes are not recoded as non-events. Handle other missingness outside the package using a scientifically justified preprocessing plan.

Fit data-dependent transformations only using information available to the relevant training stage. Do not estimate scaling, imputation or feature-selection transformations using held-out external outcomes or unavailable predictors.

The ordinary raw-data fitting workflow requires at least five source rows, five adaptation rows and two validation rows. External source representations have information-dependent requirements. Individual validation configurations may impose stronger restrictions. Computational admissibility is not statistical adequacy.

Raw-data updating requires source and labeled target observations. Supported canonical source representations may be used without individual historical source rows. Labeled target information is still required for adaptation and selection. Eligibility depends on the representation and the authorized validation design.
}
\value{
A ridgeShift_validation configuration list.
Observed return class: ridgeShift_validation.
}
\seealso{
\code{\link{rs_update}}, \code{\link{rs_sensitivity}}, \code{\link{rs_target_risk}}, \code{\link{rs_compare_risk}}, \code{\link{rs_read_data}}, \code{\link{rs_validate_data}}, \code{\link{rs_report}}, \code{\link{rs_audit}}, \code{\link{rs_allocation_registry}}, \code{\link{rs_uncertainty}}
}
\examples{
set.seed(2001)
sx <- cbind(x1 = sin((1:40)/5), x2 = cos((1:40)/7))
tx <- cbind(x1 = sin((1:40)/6), x2 = cos((1:40)/8))
sy <- 1 + sx[, 1] - 0.3 * sx[, 2] + sin(1:40)/5
ty <- 1.4 + 0.8 * tx[, 1] - 0.3 * tx[, 2] + cos(1:40)/5
penalties <- c(0.001, 0.01, 0.1, 1)
cfg <- rs_validation(
  source = list(method = 'ordinary', k = 4L),
  pooled = list(method = 'ordinary', k = 4L),
  target = list(method = 'ordinary', k = 4L),
  audit = 'full')
fit <- rs_update(sx, sy, tx, ty, lambda = penalties,
                 validation = cfg, target_order = 1:40)
names(fit$q7)
}
\keyword{models}
