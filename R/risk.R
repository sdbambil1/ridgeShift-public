#' @noMd
#' @title Evaluate exact target risk and selection regret
#' @description Calculate population mean squared prediction error under a linear target
#' model with specified predictor means and mean-zero errors uncorrelated with
#' the predictors.
#' @param fit A fit from \code{\link{rs_update}} or an element of
#'     the \code{fits} list from \code{\link{rs_sensitivity}}.
#' @param target_parameters A list with \code{intercept}, \code{beta},
#'     \code{covariance}, and \code{error_variance}, with optional \code{mean}
#'     (default zero vector). Supply slopes, means and covariance in fitted predictor order.
#' @details This function evaluates the population mean squared
#' prediction error of candidates A through E under
#' a specified linear target-population model.
#'
#' The target model allows nonzero predictor means and assumes
#' mean-zero errors uncorrelated with the predictors.
#' The supplied predictor covariance matrix and slope
#' vector must follow the fitted predictor order.
#'
#' The oracle risk is the smallest population risk
#' among the five available candidate models.
#' It is not the minimum risk over all possible models.
#'
#' Selection regret is defined as the population risk
#' of the selected candidate minus the oracle risk.
#' A smaller nonnegative regret indicates that the
#' selection rule chose a candidate closer in risk
#' to the best available candidate.
#'
#' Exact risk requires known target-population
#' parameters. This is especially useful in simulation
#' studies where the data-generating model is known.
#' In ordinary applications these population parameters
#' are generally unknown.
#' @returns A list with candidate risks, the lowest-risk candidate and its risk,
#' each rule's selected risk, regret relative to the best available candidate,
#' and risk differences relative to retention.
#' @usage rs_target_risk(fit, target_parameters)
#' @rawRd \section{Population risk assumptions and interpretation}{
#' For a target linear model, the population prediction
#' risk of candidate coefficients is
#' \deqn{R = \sigma^2 +
#' (\beta_0-\hat\beta_0 +
#' \mu^T(\beta-\hat\beta))^2 +
#' (\beta-\hat\beta)^T\Sigma
#' (\beta-\hat\beta).}
#'
#' The target predictor-mean vector \eqn{\mu} is supplied
#' through the optional \code{mean} entry of
#' \code{target_parameters}. If omitted, it defaults
#' to a zero vector, preserving the original calculation.
#'
#' The other required entries are \code{intercept},
#' \code{beta}, \code{covariance}, and
#' \code{error_variance}. The supplied mean must be a
#' finite numeric vector with one entry per predictor.
#'
#' The formula assumes a linear target response model
#' with mean-zero errors, constant error variance,
#' and errors uncorrelated with the target predictors.
#' The matrix \eqn{\Sigma} is their covariance matrix.
#'
#' The candidate oracle minimizes population risk only
#' over the five supplied updating strategies A through E.
#' It is not the unrestricted population-optimal predictor.
#' Selection regret is the selected risk minus this
#' candidate-set oracle risk.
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
#' @examples library(ridgeShift)
#'
#' # Simulate source and target populations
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
#' # Fit the five candidate updating strategies
#' fit <- rs_update(
#'   source_x, source_y,
#'   target_x, target_y,
#'   allocation = 0.50
#' )
#'
#' # Known target-population parameters
#' truth <- list(
#'   intercept = 0.3,
#'   beta = c(1, -0.5),
#'   covariance = diag(2),
#'   error_variance = 1
#' )
#'
#' # Evaluate exact population prediction risk
#' risk <- rs_target_risk(fit, truth)
#'
#' # Inspect candidate risks and oracle risk
#' risk$candidate_risk
#' risk$oracle_risk
#'
#' # Compare the two selection rules
#' data.frame(
#'   rule = names(risk$selected_risk),
#'   selected_risk = unname(risk$selected_risk),
#'   oracle_risk = risk$oracle_risk,
#'   selection_regret = unname(risk$selection_regret)
#' )

rs_target_risk <-
function (fit, target_parameters) 
{
    candidates <- c("A", "B", "C", "D", "E")
    rules <- c("F", "G")
    if (!is.list(fit) || !is.matrix(fit$coefficients) || !is.numeric(fit$coefficients) || 
        nrow(fit$coefficients) < 2L || any(!is.finite(fit$coefficients)) || 
        !identical(colnames(fit$coefficients), candidates) || 
        !is.list(fit$decisions) || !identical(names(fit$decisions), 
        rules)) {
        stop("Supply a fit from rs_update() or one element of rs_sensitivity()$fits.")
    }
    selected <- vapply(fit$decisions, function(decision) {
        choice <- if (is.list(decision)) 
            decision$selected
        if (!is.character(choice) || length(choice) != 1L || 
            !choice %in% candidates) {
            stop("Each selection rule must name one candidate from A through E.")
        }
        choice
    }, character(1))
    rs_exact_risk(fit$coefficients, selected, target_parameters)
}

