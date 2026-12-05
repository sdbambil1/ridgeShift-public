rs_update_core <- function (source_x, source_y, target_x, target_y, allocation = 0.5, target_order = NULL, lambda = 10^seq(-4, 
    2, length.out = 25L), target_parameters = NULL, source_fit = NULL, reuse_source = FALSE) 
{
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
    if (!is.numeric(allocation) || length(allocation) != 1L || !is.finite(allocation) || allocation <= 
        0 || allocation >= 1) {
        stop("allocation must be strictly between zero and one.")
    }
    if (!is.numeric(lambda) || !is.null(dim(lambda)) || !length(lambda) || any(!is.finite(lambda) | lambda <= 
        0) || anyDuplicated(lambda)) {
        stop("lambda must contain distinct finite positive penalties.")
    }
    m <- nrow(target_x)
    m_adapt <- rs_allocation_size(m, allocation)
    if (nrow(source_x) < 5L || m_adapt < 5L || m - m_adapt < 2L) {
        stop("Need at least five source rows, five adaptation rows, and two validation rows.")
    }
    if (is.null(target_order)) 
        target_order <- sample.int(m)
    rs_m3_target_order(target_order, m)
    adaptation <- target_order[seq_len(m_adapt)]
    validation <- target_order[seq.int(m_adapt + 1L, m)]
    xa <- target_x[adaptation, , drop = FALSE]
    ya <- target_y[adaptation]
    xv <- target_x[validation, , drop = FALSE]
    source_cv <- if (reuse_source) 
        source_fit$cv
    else rs_cv_penalty(source_x, source_y, lambda)
    source_path <- if (reuse_source) 
        source_fit$path
    else rs_ridge_path(source_x, source_y, lambda)
    retained <- source_path[, source_cv$index]
    recalibrated <- retained
    recalibrated[1L] <- mean(ya - drop(xa %*% retained[-1L]))
    adaptation_mse <- colMeans((ya - cbind(1, xa) %*% source_path)^2)
    path_index <- which.min(adaptation_mse)
    pooled_x <- rbind(source_x, xa)
    pooled_y <- c(source_y, ya)
    pooled_cv <- rs_cv_penalty(pooled_x, pooled_y, lambda)
    target_cv <- rs_cv_penalty(xa, ya, lambda)
    indices <- c(A = source_cv$index, B = source_cv$index, C = path_index, D = pooled_cv$index, E = target_cv$index)
    coefficients <- cbind(A = retained, B = recalibrated, C = source_path[, path_index], D = drop(rs_ridge_path(pooled_x, 
        pooled_y, lambda[indices[["D"]]])), E = drop(rs_ridge_path(xa, ya, lambda[indices[["E"]]])))
    if (!is.null(colnames(source_x))) {
        rownames(coefficients) <- c("(Intercept)", colnames(source_x))
    }
    predictions <- cbind(1, xv) %*% coefficients
    losses <- (target_y[validation] - predictions)^2
    decisions <- list(F = rs_select_candidate(losses, "minimum_mse"), G = rs_select_candidate(losses, 
        "conservative"))
    selected <- vapply(decisions, function(x) x$selected, character(1))
    risk <- if (!is.null(target_parameters)) {
        rs_exact_risk(coefficients, selected, target_parameters)
    }
    structure(list(allocation = allocation, adaptation = adaptation, validation = validation, coefficients = coefficients, 
        lambda = lambda, selected_penalties = stats::setNames(unname(lambda[indices]), names(indices)), 
        tuning = list(source = source_cv, retuning_mse = adaptation_mse, pooled = pooled_cv, target = target_cv), 
        validation_predictions = predictions, validation_losses = losses, decisions = decisions, risk = risk), 
        class = "ridge_shift")
}
