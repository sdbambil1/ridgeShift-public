predict.ridge_shift <- function (object, newdata, rule = c("F", "G"), ...) 
{
    rule <- match.arg(rule)
    newdata <- rs_predictor_matrix(newdata, "newdata")
    coefficients <- object$coefficients
    p <- nrow(coefficients) - 1L
    if (!is.matrix(newdata) || !is.numeric(newdata) || ncol(newdata) != p || any(!is.finite(newdata))) {
        stop("newdata must be a finite numeric matrix or numeric data frame with the fitted predictors.")
    }
    fitted_names <- rownames(coefficients)
    rs_m3_check_legacy_fit(object)
    if (!is.null(fitted_names)) {
        expected <- fitted_names[-1L]
        actual <- colnames(newdata)
        if (is.null(actual) || !setequal(expected, actual)) {
            stop("newdata must contain exactly ", "the fitted predictor names.")
        }
        newdata <- newdata[, match(expected, actual), drop = FALSE]
    }
    selected <- object$decisions[[rule]]$selected
    beta <- coefficients[, selected]
    prediction <- drop(beta[1L] + newdata %*% beta[-1L])
    if (any(!is.finite(prediction))) {
        stop("Unsupported numerical scale during prediction.", call. = FALSE)
    }
    prediction
}

