#' @noMd
#' @title Audit Existing Ridge Updating Results
#' @description Collect reproducibility metadata and numerical
#' summaries from existing ridgeShift analysis objects.
#' @param fit Optional ridge_shift model result.
#' @param profile Optional ridge_sensitivity result.
#' @param comparison Optional ridge_risk_comparison result.
#' @param seed Optional user-declared nonnegative integer seed. This is recorded, not independently verified.
#' @details At least one result must be supplied.
#' The function records existing numerical output
#' without fitting models or rerunning simulations.
#' It does not infer the original RNG seed.
#' @returns An object of class \code{ridge_shift_audit}
#' containing package metadata, available result tables,
#' session information, and audit limitations.
#' @usage rs_audit(fit = NULL, profile = NULL,
#'          comparison = NULL, seed = NULL)
#' @rawRd \section{Legacy predictor identities}{
#' When fitted coefficient identities are available,
#' ambiguous legacy predictor names produce an
#' informative error. Existing valid fitted objects
#' retain their original result structures.
#' No silent predictor-name repair is performed.
#' }
#' @examples f <- structure(list(
#'   decisions = list(
#'     F = list(
#'       selected = 'B',
#'       validation_mse = c(
#'         A = 1.09, B = 0.94, C = 1.09,
#'         D = 1.04, E = 1.05
#'       )
#'     ),
#'     G = list(selected = 'A')
#'   )
#' ), class = 'ridge_shift')
#' audit <- rs_audit(fit = f, seed = 2001)
#' audit$model_selections

rs_audit <- function (fit = NULL, profile = NULL, comparison = NULL, seed = NULL) 
{
    rs_m3_check_result_identities(fit, profile)
    if (is.null(fit) && is.null(profile) && is.null(comparison)) {
        stop("Supply at least one ridgeShift result.", call. = FALSE)
    }
    if (!is.null(fit) && !inherits(fit, "ridge_shift")) {
        stop("'fit' must be a ridge_shift object.", call. = FALSE)
    }
    if (!is.null(profile) && !inherits(profile, "ridge_sensitivity")) {
        stop("'profile' must be a ridge_sensitivity object.", call. = FALSE)
    }
    if (!is.null(comparison) && !inherits(comparison, "ridge_risk_comparison")) {
        stop("'comparison' must be a ", "ridge_risk_comparison object.", call. = FALSE)
    }
    if (!is.null(seed)) {
        if (!is.numeric(seed) || length(seed) != 1L || !is.finite(seed) || seed != floor(seed) || seed < 
            0 || seed > .Machine$integer.max) {
            stop("'seed' must be a nonnegative integer.", call. = FALSE)
        }
        seed <- as.integer(seed)
    }
    metadata <- list(package = "ridgeShift", package_version = as.character(utils::packageVersion("ridgeShift")), 
        R_version = R.version.string, R_platform = R.version$platform, audit_time = as.character(Sys.time()), 
        declared_seed = seed, seed_verified = FALSE)
    selections <- NULL
    candidate_mse <- NULL
    if (!is.null(fit)) {
        decisions <- fit$decisions
        if (!is.list(decisions) || !all(c("F", "G") %in% names(decisions))) {
            stop("F/G decisions are missing from 'fit'.", call. = FALSE)
        }
        selections <- data.frame(Rule = c("F", "G"), Selected = vapply(c("F", "G"), function(rule) {
            value <- decisions[[rule]]$selected
            if (length(value) != 1L || is.na(value) || !value %in% c("A", "B", "C", "D", "E")) {
                stop("Invalid selected strategy for rule ", rule, ".", call. = FALSE)
            }
            as.character(value)
        }, character(1)), row.names = NULL, stringsAsFactors = FALSE)
        candidate_mse <- decisions$F$validation_mse
        if (!is.numeric(candidate_mse) || is.null(names(candidate_mse)) || !setequal(names(candidate_mse), 
            c("A", "B", "C", "D", "E")) || anyNA(candidate_mse) || any(!is.finite(candidate_mse))) {
            stop("Candidate validation MSE values ", "are incomplete or invalid.", call. = FALSE)
        }
        candidate_mse <- data.frame(Strategy = c("A", "B", "C", "D", "E"), Validation_MSE = as.numeric(candidate_mse[c("A", 
            "B", "C", "D", "E")]), row.names = NULL)
    }
    allocation_results <- NULL
    if (!is.null(profile)) {
        allocation_results <- profile$decisions
        if (!is.data.frame(allocation_results)) {
            stop("Allocation decisions are unavailable.", call. = FALSE)
        }
    }
    comparison_results <- NULL
    if (!is.null(comparison)) {
        comparison_results <- comparison$summary
        if (!is.data.frame(comparison_results)) {
            stop("Paired comparison summary is unavailable.", call. = FALSE)
        }
    }
    audit <- list(metadata = metadata, model_selections = selections, candidate_validation_mse = candidate_mse, 
        allocation_decisions = allocation_results, paired_risk_comparison = comparison_results, session_info = utils::capture.output(utils::sessionInfo()), 
        limitations = c("The declared seed is supplied by the user.", "The audit does not verify the historical RNG seed.", 
            "Validation MSE is not population target risk.", "The audit records existing results; it does not refit models."))
    class(audit) <- "ridge_shift_audit"
    audit
}
