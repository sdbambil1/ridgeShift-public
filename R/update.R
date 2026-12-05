rs_ridge_path <- function(x, y, lambda) {
    x_mean <- colMeans(x)
    y_mean <- mean(y)
    decomposition <- svd(sweep(x, 2L, x_mean, "-"))
    projected <- drop(crossprod(decomposition$u, y - y_mean))
    weights <- (decomposition$d * projected)/outer(decomposition$d^2, 
        nrow(x) * lambda, "+")
    slopes <- decomposition$v %*% weights
    rbind(y_mean - drop(crossprod(x_mean, slopes)), slopes)
}

rs_cv_penalty <- function(x, y, lambda) {
    n <- nrow(x)
    fold_id <- integer(n)
    fold_id[sample.int(n)] <- rep(seq_len(5L), length.out = n)
    losses <- matrix(NA_real_, nrow = n, ncol = length(lambda))
    for (fold in seq_len(5L)) {
        held_out <- fold_id == fold
        path <- rs_ridge_path(x[!held_out, , drop = FALSE], y[!held_out], 
            lambda)
        predictions <- cbind(1, x[held_out, , drop = FALSE]) %*% 
            path
        losses[held_out, ] <- (y[held_out] - predictions)^2
    }
    mse <- colMeans(losses)
    list(index = which.min(mse), mse = mse, fold_id = fold_id)
}

rs_exact_risk <- function (coefficients, selected, parameters) 
{
    p <- nrow(coefficients) - 1L
    finite_vector <- function(x, size) {
        is.numeric(x) && is.null(dim(x)) && length(x) == size && all(is.finite(x))
    }
    if (!is.list(parameters)) 
        stop("target_parameters must be a list.")
    intercept <- parameters[["intercept"]]
    beta <- parameters[["beta"]]
    covariance <- parameters[["covariance"]]
    variance <- parameters[["error_variance"]]
    if (!finite_vector(intercept, 1L) || !finite_vector(beta, p) || !finite_vector(variance, 1L) || variance < 
        0 || !is.matrix(covariance) || !is.numeric(covariance) || !identical(dim(covariance), c(p, p)) || 
        any(!is.finite(covariance)) || !isSymmetric(unname(covariance))) {
        stop("Supply a valid target intercept, beta, covariance, and error variance.")
    }
    target_mean <- parameters[["mean"]]
    if (is.null(target_mean)) {
        target_mean <- rep(0, p)
    }
    if (!finite_vector(target_mean, p)) {
        stop("target_parameters$mean must be a finite numeric vector of length p.")
    }
    rs_m2_covariance_certificate(covariance, p)
    slope_error <- beta - coefficients[-1L, , drop = FALSE]
    quadratic <- colSums(slope_error * (covariance %*% slope_error))
    if (any(!is.finite(quadratic))) {
        stop("Population-risk covariance quadratic form is nonfinite.", call. = FALSE)
    }
    for (j in which(quadratic < 0)) {
        quadratic[j] <- rs_m2_checked_quadratic(covariance, slope_error[, j], quadratic[j])
    }
    candidate_risk <- variance + (intercept - coefficients[1L, ] + drop(crossprod(target_mean, slope_error)))^2 + 
        quadratic
    if (any(!is.finite(candidate_risk)) || any(candidate_risk < 0)) {
        stop("Calculated candidate population risks must be finite and nonnegative.", call. = FALSE)
    }
    oracle_risk <- min(candidate_risk)
    selected_risk <- stats::setNames(unname(candidate_risk[selected]), names(selected))
    list(candidate_risk = candidate_risk, oracle_candidate = names(candidate_risk)[which.min(candidate_risk)], 
        oracle_risk = oracle_risk, selected_risk = selected_risk, selection_regret = selected_risk - 
            oracle_risk, risk_difference_vs_retention = selected_risk - candidate_risk[["A"]])
}

#' @noMd
#' @title Compare ridge regression updating strategies at one target split
#' @description Fit retention, intercept recalibration, source-path penalty retuning,
#' pooled ridge, and target-only ridge. Compare the candidates on held-out
#' target rows using minimum validation MSE (F) and the conservative
#' paired one-standard-error rule (G).
#' @param source_x,target_x Finite numeric predictor matrices or all-numeric data frames with matching columns.
#' @param source_y,target_y Finite numeric response vectors.
#' @param allocation Fraction of target rows assigned to adaptation, rounded down.
#' @param target_order Optional permutation of the target row indices.
#' @param lambda Distinct positive ridge penalties.
#' @param target_parameters Optional target population parameters. See
#'     \code{\link{rs_target_risk}}.
#' @details The ridge objective uses a penalty of \eqn{n\lambda} times the squared
#' slope norm for a training sample of size \eqn{n}. The intercept is
#' unpenalized and the predictors remain in their original units.
#' The source, pooled, and target-only fits use five-fold cross-validation.
#' Source-path retuning uses adaptation MSE.
#' @returns A \code{ridge_shift} fit with candidate coefficients, penalties and tuning
#' information, split indices, validation predictions and losses, and both
#' selection decisions. Exact risk is included when target parameters are supplied.
#' @usage rs_update(source_x, source_y, target_x, target_y, allocation = 0.5,
#'   target_order = NULL, lambda = 10^seq(-4, 2, length.out = 25L),
#'   target_parameters = NULL)
#' @seealso \code{\link{rs_sensitivity}}, \code{\link{predict.ridge_shift}}
#' @rawRd \section{Ridge objective and penalty selection}{
#' The ridge objective for a training sample of size \eqn{n}
#' is
#' \deqn{\sum_{i=1}^{n}(y_i-b_0-x_i^T b)^2
#' + n\lambda\sum_{j=1}^{p}b_j^2.}
#' The intercept \eqn{b_0} is unpenalized.
#' Predictor columns are centered internally for the
#' singular-value decomposition, but they are not
#' automatically divided by their standard deviations.
#' Consequently, the original predictor scale affects
#' the ridge penalty and fitted slopes.
#'
#' The five candidate strategies use the following
#' penalty-selection procedures:
#' \itemize{
#'   \item{A: Retain the source model using the penalty
#'     selected by five-fold source cross-validation.}
#'   \item{B: Keep the retained source slopes and penalty,
#'     but recalibrate the intercept using adaptation data.}
#'   \item{C: Retune the source ridge penalty by minimizing
#'     prediction MSE on the target adaptation sample.}
#'   \item{D: Use five-fold cross-validation on pooled
#'     source and target-adaptation observations.}
#'   \item{E: Use five-fold cross-validation on the
#'     target adaptation observations only.}
#' }
#'
#' Strategies A through E are evaluated using the same
#' held-out target validation observations. Selection
#' rules F and G operate on these validation losses.
#' The package does not standardize predictors automatically;
#' users should decide whether externally defined scaling
#' is appropriate for their analysis.
#' }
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
#' @examples set.seed(2001)
#' x <- matrix(seq_len(40) / 10, ncol = 1)
#' y <- 1 + x[, 1]
#' fit <- rs_update(x, y, x, y + 0.25)
#' predict(fit, x[1:3, , drop = FALSE], rule = "G")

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
rs_update <- function(source_x, source_y, target_x, target_y, allocation = 0.5, target_order = NULL, lambda = 10^seq(-4, 2, length.out = 25L), target_parameters = NULL) {
    rs_update_core(source_x = source_x, source_y = source_y, target_x = target_x, target_y = target_y, allocation = allocation, target_order = target_order, lambda = lambda, target_parameters = target_parameters, 
        reuse_source = FALSE)
}


rs_m2_gamma <- function (k) 
{
    u <- .Machine$double.eps/2
    if (length(k) != 1L || !is.finite(k) || k < 0 || k * u >= 1) 
        stop("Numerical error bound is unavailable.", call. = FALSE)
    k * u/(1 - k * u)
}

rs_m2_binary_scale <- function (sigma) 
{
    largest <- max(abs(sigma))
    if (largest == 0) 
        return(list(matrix = sigma, scale = 1))
    exponent <- min(1023, floor(log2(largest)))
    scale <- 2^exponent
    if (!is.finite(scale) || scale <= 0) 
        stop("Covariance scale cannot be normalized reliably.", call. = FALSE)
    a <- sigma/scale
    if (any(!is.finite(a)) || any(a * scale != sigma) || any(a != 0 & abs(a) < .Machine$double.xmin)) 
        stop("Covariance normalization is numerically unresolved; no entries changed.", call. = FALSE)
    list(matrix = a, scale = scale)
}

rs_m2_integer_psd <- function (a) 
{
    x <- NULL
    for (k in 0:26) {
        candidate <- a * 2^k
        if (max(abs(candidate)) > 2^26) 
            break
        if (all(candidate == trunc(candidate)) && all(candidate/2^k == a)) {
            x <- candidate
            break
        }
    }
    if (is.null(x)) 
        return("UNRESOLVED")
    repeat {
        d <- diag(x)
        if (any(d < 0)) 
            return("INDEFINITE")
        zero <- which(d == 0)
        if (length(zero) && any(x[zero, , drop = FALSE] != 0)) 
            return("INDEFINITE")
        if (all(x == 0)) 
            return("PSD")
        if (max(abs(x)) > 2^26) 
            return("UNRESOLVED")
        pivot <- which.max(d)
        rest <- setdiff(seq_len(nrow(x)), pivot)
        if (!length(rest)) 
            return("PSD")
        z <- x[rest, pivot]
        x <- x[pivot, pivot] * x[rest, rest, drop = FALSE] - outer(z, z)
        while (max(abs(x)) > 2^26 && all(x/2 == trunc(x/2))) x <- x/2
    }
}

rs_m2_covariance_certificate <- function (sigma, p) 
{
    if (!is.matrix(sigma) || !is.numeric(sigma) || !identical(dim(sigma), c(as.integer(p), as.integer(p))) || 
        any(!is.finite(sigma))) 
        stop("Invalid target covariance dimensions or entries.", call. = FALSE)
    if (any(diag(sigma) < 0)) 
        stop("Target covariance must be positive semidefinite: negative diagonal variance.", call. = FALSE)
    if (!all(sigma == t(sigma))) 
        stop("Target covariance is not exactly symmetric; no automatic symmetrization.", call. = FALSE)
    if (all(sigma == 0)) 
        return(invisible(list(status = "EXACT_PSD", method = "zero")))
    diagonal <- diag(sigma)
    zero <- which(diagonal == 0)
    if (length(zero) && any(sigma[zero, , drop = FALSE] != 0)) 
        stop("Target covariance must be positive semidefinite: nonzero covariance with zero variance.", 
            call. = FALSE)
    active <- which(diagonal > 0)
    if (length(active) < p) 
        return(rs_m2_covariance_certificate(sigma[active, active, drop = FALSE], length(active)))
    equal_diagonal <- outer(diagonal, diagonal, "==")
    if (any(equal_diagonal & (abs(sigma) > outer(diagonal, diagonal, pmin)))) 
        stop("Target covariance must be positive semidefinite: invalid two-variable covariance.", call. = FALSE)
    if (all(sigma == diag(diagonal, nrow = p))) 
        return(invisible(list(status = "EXACT_PSD", method = "diagonal")))
    k <- which.max(diagonal)
    signs <- sign(sigma[, k])
    if (all(sigma == diagonal[k] * outer(signs, signs))) 
        return(invisible(list(status = "EXACT_PSD", method = "signed rank-one")))
    scaled <- rs_m2_binary_scale(sigma)
    a <- scaled$matrix
    exact <- rs_m2_integer_psd(a)
    if (identical(exact, "INDEFINITE")) 
        stop("Target covariance must be positive semidefinite: exact Schur-complement contradiction.", 
            call. = FALSE)
    if (identical(exact, "PSD")) 
        return(invisible(list(status = "EXACT_PSD", method = "integer Schur-complement certificate")))
    e <- eigen(a, symmetric = TRUE)
    v <- e$vectors
    lambda <- e$values
    if (any(!is.finite(v)) || any(!is.finite(lambda))) 
        stop("Covariance eigendecomposition is nonfinite.", call. = FALSE)
    vd <- sweep(v, 2L, lambda, "*")
    residual <- a %*% v - vd
    residual_allowance <- rs_m2_gamma(p + 3L) * (abs(a) %*% abs(v) + abs(vd))
    orthogonal <- crossprod(v) - diag(p)
    orthogonal_allowance <- rs_m2_gamma(p + 2L) * (crossprod(abs(v)) + diag(p))
    norm_inflation <- 1 + rs_m2_gamma(2 * as.double(p)^2 + 10)
    r <- norm(abs(residual) + residual_allowance, type = "F") * norm_inflation
    eta <- norm(abs(orthogonal) + orthogonal_allowance, type = "F") * norm_inflation
    if (!is.finite(r) || !is.finite(eta) || eta >= 1) 
        stop("Covariance eigenbasis is numerically unresolved.", call. = FALSE)
    bound <- (sqrt(1 + eta) * r + eta * max(abs(lambda))) * (1 + rs_m2_gamma(10L))
    minimum <- min(lambda)
    if (!is.finite(bound)) 
        stop("Covariance error bound is nonfinite.", call. = FALSE)
    if (minimum < -bound) 
        stop("Target covariance must be positive semidefinite: numerically established indefiniteness.", 
            call. = FALSE)
    if (minimum > bound) 
        return(invisible(list(status = "NUMERICALLY_CERTIFIED_PD", method = "eigenbasis congruence", 
            minimum = minimum, bound = bound, scale = scaled$scale)))
    chol_warnings <- character()
    factor <- tryCatch(withCallingHandlers(chol(a, pivot = TRUE, tol = bound), warning = function(w) {
        chol_warnings <<- c(chol_warnings, conditionMessage(w))
        invokeRestart("muffleWarning")
    }), error = function(e) NULL)
    if (is.null(factor)) 
        stop("Covariance PSD boundary is numerically unresolved (factorization failed).", call. = FALSE)
    rank <- attr(factor, "rank")
    pivot <- attr(factor, "pivot")
    if (length(rank) != 1L || !is.finite(rank) || rank < 1L || rank > p || length(pivot) != p || anyDuplicated(pivot) || 
        !setequal(pivot, seq_len(p))) 
        stop("Covariance PSD boundary is numerically unresolved (invalid factorization diagnostics).", 
            call. = FALSE)
    f <- factor[seq_len(rank), , drop = FALSE]
    permuted <- a[pivot, pivot, drop = FALSE]
    gram <- crossprod(f)
    gram_allowance <- rs_m2_gamma(rank + 2L) * (abs(permuted) + crossprod(abs(f)))
    gram_error <- norm(abs(permuted - gram) + gram_allowance, type = "F") * norm_inflation
    compatible <- (sqrt(p) * bound + norm(gram_allowance, type = "F") * norm_inflation) * (1 + rs_m2_gamma(5L))
    if (!is.finite(gram_error) || !is.finite(compatible) || gram_error > compatible) 
        stop("Covariance PSD boundary is numerically unresolved (Gram residual exceeds error model).", 
            call. = FALSE)
    warning(paste("Covariance is numerically supported as positive semidefinite near a singular boundary;", 
        "exact PSD is not established. The supplied matrix is unchanged."), call. = FALSE)
    invisible(list(status = "NUMERICALLY_SUPPORTED_PSD", method = "eigenbasis and pivoted Cholesky", 
        numerical_rank = rank, dimension = p, minimum = minimum, bound = bound, gram_error = gram_error, 
        compatible = compatible, scale = scaled$scale, factorization_warnings = chol_warnings))
}

rs_m2_checked_quadratic <- function (sigma, b, original) 
{
    if (length(original) != 1L || !is.finite(original)) 
        stop("Population-risk covariance quadratic form is nonfinite.", call. = FALSE)
    if (original >= 0) 
        return(original)
    p <- length(b)
    terms <- outer(b, b) * sigma
    if (any(!is.finite(terms))) 
        stop("Population-risk quadratic form is numerically unresolved (nonfinite products).", call. = FALSE)
    alternate <- sum(terms)
    absolute_sum <- sum(abs(terms))
    direct_bound <- rs_m2_gamma(as.double(p)^2 + 2) * absolute_sum
    original_bound <- rs_m2_gamma(2 * p + 2) * absolute_sum
    exact_integer <- all(b == trunc(b)) && all(sigma == trunc(sigma)) && max(abs(b)) <= 2^26 && max(abs(sigma)) <= 
        2^26 && max(abs(b))^2 * max(abs(sigma)) < 2^52/as.double(p)^2
    if (exact_integer && is.finite(alternate) && alternate >= 0) 
        return(alternate)
    if (is.finite(alternate) && is.finite(direct_bound) && is.finite(original_bound) && alternate > direct_bound && 
        abs(alternate - original) <= direct_bound + original_bound) 
        return(alternate)
    stop(paste("Negative covariance quadratic form; a valid nonnegative value could not be established.", 
        "No risk truncation or covariance repair has been performed."), call. = FALSE)
}
