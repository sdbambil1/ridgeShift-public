rs_split_from_source <- function(source_x, source_y, target_x, target_y, allocation = 0.5, target_order = NULL, lambda = 10^seq(-4, 2, length.out = 25L), target_parameters = NULL, source_fit) {
    rs_update_core(source_x = source_x, source_y = source_y, target_x = target_x, target_y = target_y, allocation = allocation, target_order = target_order, lambda = lambda, target_parameters = target_parameters, 
        source_fit = source_fit, reuse_source = TRUE)
}

#' @noMd
#' @title Compare ridge updating decisions across target allocations
#' @description Reuse one source ridge fit and one target ordering across supplied
#' allocations. Adaptation samples are nested. Each split has its own
#' held-out validation sample and both selection decisions.
#' @param source_x,target_x Finite numeric predictor matrices or all-numeric data frames with matching columns.
#' @param source_y,target_y Finite numeric response vectors.
#' @param allocations Distinct adaptation fractions strictly between zero and one.
#' @param target_order Optional permutation shared across all allocations.
#' @param lambda Distinct positive ridge penalties.
#' @param target_parameters Optional target population parameters. See
#'     \code{\link{rs_target_risk}}.
#' @details The allocation fraction determines the proportion
#' of labeled target observations used to adapt
#' candidate prediction models. The remaining
#' observations form the validation sample.
#'
#' The function reuses one source fit and one
#' target observation ordering across allocations.
#' Consequently, adaptation samples are nested
#' as the allocation fraction increases.
#'
#' Two selection rules are evaluated:
#' \itemize{
#'   \item Rule F selects the candidate with the
#'   smallest validation mean squared error.
#'   \item Rule G retains the source model unless
#'   the best update improves validation error
#'   by more than one estimated standard error
#'   of the paired improvement.
#' }
#'
#' The decision table reports the strategies
#' selected by the two rules at each allocation.
#' The candidate table contains the corresponding
#' candidate-level evaluation information.
#'
#' Validation observations may differ across
#' allocations. Their validation errors therefore
#' describe evidence within each split and should
#' not automatically be interpreted as estimates
#' evaluated on a common validation sample.
#'
#' When target population parameters are known,
#' \code{target_parameters} permits exact
#' population-risk evaluation. This is primarily
#' useful for controlled simulation studies.
#'
#' Use \code{plot()} on the returned object to
#' visualize model selections across allocations.
#' @returns A list containing the shared target ordering, a decision table, a
#' candidate table, and one fitted object per allocation.
#' @usage rs_sensitivity(source_x, source_y, target_x, target_y,
#'   allocations = c(0.50, 0.80), target_order = NULL,
#'   lambda = 10^seq(-4, 2, length.out = 25L), target_parameters = NULL)
#' @seealso \code{\link{rs_update}}, \code{\link{rs_compare_risk}}
#' @rawRd \section{Nonzero-mean target risk}{
#' When \code{target_parameters} is supplied, candidate
#' population risks use its target intercept, slopes,
#' covariance, and error variance.
#'
#' The optional \code{mean} entry supplies the target
#' predictor-mean vector. Omitting it assumes zero
#' target predictor means and preserves earlier results.
#'
#' Changing the target mean changes the population-risk
#' evaluation. It does not change ridge coefficients,
#' validation losses, or the choices of rules F and G.
#' }
#' @rawRd \section{Covariance validation}{
#' The supplied covariance must be finite, exactly symmetric in its stored
#' representation, and positive semidefinite, with nonnegative diagonal variances.
#' Valid singular (including higher-rank singular) and zero covariance matrices
#' are supported. Scale-normalized eigendecomposition and residual error bounds
#' are used when an exact algebraic certificate is unavailable. Near a singular
#' boundary, pivoted Cholesky provides an independent Gram-residual assessment.
#' Numerical support for PSD is not exact mathematical certification of every
#' floating-point matrix. A warning identifies numerically supported boundary
#' cases. Established indefiniteness and unresolved numerical cases produce errors.
#' The supplied covariance is never projected, symmetrized, or regularized.
#' Covariance quadratic forms and candidate population risks must be finite
#' and nonnegative; a valid result is required before the oracle and regret
#' are constructed. Negative values are not silently truncated.
#' }
#' @rawRd \section{Predictor identity and target ordering}{
#' Predictor names, when supplied, must be unique,
#' nonmissing, and nonempty.
#' Both domains may use completely unnamed numeric
#' matrices, in which case matching is positional.
#' Named and unnamed domains cannot be mixed.
#' Named source and target predictors must have
#' identical names in identical order.
#' Fitting does not repair names or reorder columns.
#' A supplied target ordering must be a permutation
#' of all target row indices.
#' Malformed deterministic target ordering is
#' rejected before stochastic model fitting.
#' The random-operation sequence for valid inputs
#' is unchanged.
#' }
#' @examples library(ridgeShift)
#'
#' # Simulate source and target samples
#' set.seed(2001)
#'
#' source_x <- cbind(
#'   x1 = rnorm(100),
#'   x2 = rnorm(100)
#' )
#'
#' target_x <- cbind(
#'   x1 = rnorm(80),
#'   x2 = rnorm(80)
#' )
#'
#' source_y <- source_x[, 'x1'] -
#'   0.5 * source_x[, 'x2'] + rnorm(100)
#'
#' target_y <- 0.3 + target_x[, 'x1'] -
#'   0.5 * target_x[, 'x2'] + rnorm(80)
#'
#' # Compare three adaptation allocations
#' profile <- rs_sensitivity(
#'   source_x, source_y,
#'   target_x, target_y,
#'   allocations = c(0.35, 0.50, 0.75)
#' )
#'
#' # Examine model selections
#' print(profile)
#'
#' # Inspect allocation-level decisions
#' head(profile$decisions)
#'
#' # Plot selected strategies
#' plot(profile)

#'
#' @section Allocation convention:
#' Let \eqn{x = ma}, where \eqn{m} is the target-development
#' sample size and \eqn{a} is the adaptation proportion.
#' The adaptation count follows mathematical flooring,
#' with numerical stabilization near integer boundaries.
#' Let \code{r = round(x)} and
#' \code{tol = .Machine$double.eps * max(1, abs(x))}.
#' If \code{abs(x - r) <= tol}, use \code{floor(r)};
#' otherwise use \code{floor(x)}.
#' The remaining observations form the validation sample.
#' 
#' For 660 target-development observations and adaptation
#' proportion 0.70, this convention gives 462 adaptation
#' observations and 198 validation observations.
#' Ordinary rounding does not replace flooring.
#' Inputs outside the stated tolerance retain mathematical flooring.
#' Inputs within the tolerance cannot necessarily distinguish
#' a deliberate near-integer value from floating-point
#' representation error.
rs_sensitivity <- function (source_x, source_y, target_x, target_y, allocations = c(0.5, 0.8), target_order = NULL, lambda = 10^seq(-4, 
    2, length.out = 25L), target_parameters = NULL) 
{
    if (!is.numeric(allocations) || !is.null(dim(allocations)) || !length(allocations) || any(!is.finite(allocations) | 
        allocations <= 0 | allocations >= 1) || anyDuplicated(allocations)) {
        stop("Supply distinct adaptation fractions strictly between zero and one.")
    }
    source_x <- rs_predictor_matrix(source_x, "source_x")
    target_x <- rs_predictor_matrix(target_x, "target_x")
    valid_data <- function(x, y) {
        is.matrix(x) && is.numeric(x) && ncol(x) > 0L && all(is.finite(x)) && is.numeric(y) && is.null(dim(y)) && 
            length(y) == nrow(x) && all(is.finite(y))
    }
    if (!valid_data(source_x, source_y) || !valid_data(target_x, target_y) || ncol(source_x) != ncol(target_x) || 
        !identical(colnames(source_x), colnames(target_x))) {
        stop("Supply finite numeric responses and predictor matrices with matching columns.")
    }
    if (!is.numeric(lambda) || !is.null(dim(lambda)) || !length(lambda) || any(!is.finite(lambda) | lambda <= 
        0) || anyDuplicated(lambda)) {
        stop("Supply distinct finite positive penalties.")
    }
    m <- nrow(target_x)
    sizes <- rs_allocation_size(m, allocations)
    if (nrow(source_x) < 5L || any(sizes < 5L | m - sizes < 2L)) {
        stop("Need five source rows and at least five adaptation and two validation rows per split.")
    }
    if (is.null(target_order)) 
        target_order <- sample.int(m)
    rs_m3_target_order(target_order, m)
    source_fit <- list(cv = rs_cv_penalty(source_x, source_y, lambda), path = rs_ridge_path(source_x, 
        source_y, lambda))
    fits <- lapply(allocations, function(allocation) {
        rs_split_from_source(source_x, source_y, target_x, target_y, allocation, target_order, lambda, 
            target_parameters, source_fit)
    })
    decisions <- do.call(rbind, lapply(fits, function(fit) {
        rules <- names(fit$decisions)
        row <- data.frame(allocation = fit$allocation, adaptation_n = length(fit$adaptation), validation_n = length(fit$validation), 
            rule = rules, selected = unname(vapply(fit$decisions, function(x) x$selected, "")), stringsAsFactors = FALSE)
        if (!is.null(fit$risk)) {
            row$selected_risk <- unname(fit$risk$selected_risk[rules])
            row$oracle_risk <- fit$risk$oracle_risk
            row$selection_regret <- unname(fit$risk$selection_regret[rules])
            row$risk_difference_vs_retention <- unname(fit$risk$risk_difference_vs_retention[rules])
        }
        row
    }))
    candidates <- do.call(rbind, lapply(fits, function(fit) {
        mse <- fit$decisions$F$validation_mse
        row <- data.frame(allocation = fit$allocation, candidate = names(mse), penalty = unname(fit$selected_penalties[names(mse)]), 
            validation_mse = unname(mse), stringsAsFactors = FALSE)
        if (!is.null(fit$risk)) {
            row$target_risk <- unname(fit$risk$candidate_risk[names(mse)])
        }
        row
    }))
    structure(list(target_order = target_order, decisions = decisions, candidates = candidates, fits = fits), 
        class = "ridge_sensitivity")
}

