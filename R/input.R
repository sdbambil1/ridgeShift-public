rs_predictor_matrix <- function (x, argument) 
{
    if (is.matrix(x) || is.data.frame(x)) {
        rs_m3_check_names(colnames(x), ncol(x), argument, allow_unnamed = is.matrix(x))
    }
    if (is.data.frame(x)) {
        valid <- ncol(x) > 0L && all(vapply(x, function(z) {
            is.numeric(z) && is.null(dim(z))
        }, logical(1)))
        if (!valid) {
            stop(argument, " must contain numeric predictors", " with unique column names.", call. = FALSE)
        }
        x <- as.matrix(x)
    }
    x
}

rs_m3_check_names <- function (nm, p, argument, allow_unnamed = TRUE) 
{
    if (is.null(nm) && isTRUE(allow_unnamed)) {
        return(invisible(NULL))
    }
    if (is.null(nm) || !is.character(nm) || length(nm) != p || anyNA(nm) || any(!nzchar(trimws(nm)))) {
        stop(argument, " predictors must have nonempty names.", call. = FALSE)
    }
    if (anyDuplicated(nm)) {
        stop(argument, " contains duplicate predictor names.", call. = FALSE)
    }
    invisible(nm)
}

rs_m3_check_legacy_fit <- function (fit) 
{
    if (is.null(fit) || !inherits(fit, "ridge_shift") || !is.list(fit)) {
        return(invisible(NULL))
    }
    coefficients <- fit[["coefficients", exact = TRUE]]
    if (is.matrix(coefficients) && !is.null(rownames(coefficients))) {
        rs_m3_check_names(rownames(coefficients)[-1L], nrow(coefficients) - 1L, "Legacy fitted predictor identities", 
            allow_unnamed = FALSE)
    }
    invisible(NULL)
}

rs_m3_check_result_identities <- function (fit = NULL, profile = NULL) 
{
    rs_m3_check_legacy_fit(fit)
    if (inherits(profile, "ridge_sensitivity") && is.list(profile) && is.list(profile[["fits", exact = TRUE]])) {
        for (item in profile$fits) {
            rs_m3_check_legacy_fit(item)
        }
    }
    invisible(NULL)
}

rs_m3_target_order <- function (target_order, m) 
{
    if (!is.numeric(target_order) || !is.null(dim(target_order)) || length(target_order) != m || any(!is.finite(target_order)) || 
        !identical(sort(as.numeric(target_order)), as.numeric(seq_len(m)))) {
        stop("target_order must be a permutation ", "of the target row indices.", call. = FALSE)
    }
    invisible(NULL)
}
