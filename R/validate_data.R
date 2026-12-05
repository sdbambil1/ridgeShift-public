#' @noMd
#' @title Validate Source and Target Regression Data
#' @description Validate compatible numerical source and target
#' datasets before fitting ridge updating models.
#' @param source Source data containing \code{x} and \code{y}.
#' @param target Target data containing \code{x} and \code{y}.
#' @param min_source Minimum number of source observations.
#' @param min_target Minimum number of target observations.
#' @param constant How to handle predictors that are constant
#' within either dataset: warn, error, or ignore.
#' @details The function checks predictor names and exact ordering,
#' numeric types, finite values, response lengths,
#' sample sizes, and constant columns.
#' Both datasets must contain identically ordered predictors.
#' It does not modify, reorder, or standardize the data.
#' The minimum sample-size checks are structural checks
#' and do not guarantee sufficient observations for every
#' model-fitting or validation procedure.
#' @returns A list with validation status, source and target sample
#' sizes, predictor count and names, constant predictors,
#' and minimum sample-size settings.
#' @usage rs_validate_data(source, target, min_source = 2L,
#'                  min_target = 2L,
#'                  constant = c("warn", "error", "ignore"))
#' @rawRd \section{Named and positional predictors}{
#' Predictor names, when supplied, must be unique,
#' nonmissing, and nonempty.
#' Both domains may use completely unnamed numeric
#' matrices, in which case matching is positional.
#' Named and unnamed domains cannot be mixed.
#' Named source and target predictors must have
#' identical names in identical order.
#' Fitting does not repair names or reorder columns.
#' Constant unnamed predictors are identified
#' by column position.
#' }
#' @examples s <- list(
#'   x = data.frame(x1 = 1:5, x2 = c(5, 3, 4, 2, 1)),
#'   y = c(2, 3, 5, 4, 6)
#' )
#' t <- list(
#'   x = data.frame(x1 = 2:6, x2 = c(4, 5, 2, 6, 3)),
#'   y = c(3, 4, 5, 7, 6)
#' )
#' rs_validate_data(s, t)

rs_validate_data <- function (source, target, min_source = 2L, min_target = 2L, constant = c("warn", "error", "ignore")) 
{
    constant <- match.arg(constant)
    check_minimum <- function(value, name) {
        if (!is.numeric(value) || length(value) != 1L || is.na(value) || !is.finite(value) || value < 
            2 || value != floor(value) || value > .Machine$integer.max) {
            stop("'", name, "' must be an integer of at least 2.", call. = FALSE)
        }
        as.integer(value)
    }
    min_source <- check_minimum(min_source, "min_source")
    min_target <- check_minimum(min_target, "min_target")
    inspect <- function(object, label, minimum) {
        if (!is.list(object) || is.null(object$x) || is.null(object$y)) {
            stop(label, " must be a list containing 'x' and 'y'. ", "Use rs_read_data() or supply x/y directly.", 
                call. = FALSE)
        }
        x <- object$x
        y <- object$y
        if (!is.data.frame(x) && !is.matrix(x)) {
            stop(label, "$x must be a data frame or matrix.", call. = FALSE)
        }
        n <- nrow(x)
        p <- ncol(x)
        if (n < minimum) {
            stop(label, " has ", n, " observations; at least ", minimum, " are required.", call. = FALSE)
        }
        if (p < 1L) {
            stop(label, " must contain at least one predictor.", call. = FALSE)
        }
        predictor_names <- colnames(x)
        rs_m3_check_names(predictor_names, p, label, allow_unnamed = is.matrix(x))
        if (is.matrix(x)) {
            if (!is.numeric(x)) {
                stop(label, "$x must be a numeric matrix.", call. = FALSE)
            }
        }
        else {
            numeric_columns <- vapply(x, is.numeric, logical(1))
            if (!all(numeric_columns)) {
                stop(label, " contains nonnumeric predictors: ", paste(names(x)[!numeric_columns], collapse = ", "), 
                  call. = FALSE)
            }
        }
        if (anyNA(x)) {
            stop(label, " predictors contain missing values.", call. = FALSE)
        }
        finite_columns <- vapply(seq_len(p), function(j) {
            all(is.finite(x[, j]))
        }, logical(1))
        if (!all(finite_columns)) {
            stop(label, " predictors contain infinite or ", "nonfinite values.", call. = FALSE)
        }
        if (!is.numeric(y) || !is.null(dim(y))) {
            stop(label, "$y must be a numeric response vector.", call. = FALSE)
        }
        if (length(y) != n) {
            stop(label, " response length (", length(y), ") does not match predictor rows (", n, ").", 
                call. = FALSE)
        }
        if (anyNA(y) || !all(is.finite(y))) {
            stop(label, " response contains missing ", "or nonfinite values.", call. = FALSE)
        }
        constant_columns <- vapply(seq_len(p), function(j) {
            values <- x[, j]
            all(values == values[1L])
        }, logical(1))
        list(n = n, p = p, names = predictor_names, constant = if (is.null(predictor_names)) {
            if (any(constant_columns)) {
                paste0("column ", which(constant_columns))
            } else {
                character()
            }
        } else {
            predictor_names[constant_columns]
        })
    }
    s <- inspect(source, "Source dataset", min_source)
    t <- inspect(target, "Target dataset", min_target)
    if (s$p != t$p) {
        stop("Source and target contain different ", "numbers of predictors (", s$p, " versus ", t$p, 
            ").", call. = FALSE)
    }
    if (!identical(s$names, t$names)) {
        source_only <- setdiff(s$names, t$names)
        target_only <- setdiff(t$names, s$names)
        if (length(source_only) || length(target_only)) {
            stop("Source and target predictor names differ. ", "Source-only: ", paste(source_only, collapse = ", "), 
                "; target-only: ", paste(target_only, collapse = ", "), ".", call. = FALSE)
        }
        stop("Source and target predictor columns ", "appear in different orders. ", "Use identical predictor ordering.", 
            call. = FALSE)
    }
    constant_source <- s$constant
    constant_target <- t$constant
    if (length(constant_source) || length(constant_target)) {
        details <- paste0("Constant predictors detected. ", "Source: ", if (length(constant_source)) {
            paste(constant_source, collapse = ", ")
        }
        else {
            "none"
        }, "; target: ", if (length(constant_target)) {
            paste(constant_target, collapse = ", ")
        }
        else {
            "none"
        }, ".")
        if (constant == "error") {
            stop(details, call. = FALSE)
        }
        if (constant == "warn") {
            warning(details, call. = FALSE)
        }
    }
    result <- list(valid = TRUE, n_source = s$n, n_target = t$n, p = s$p, predictors = s$names, constant_source = constant_source, 
        constant_target = constant_target, min_source = min_source, min_target = min_target)
    class(result) <- "ridge_shift_validation"
    result
}
