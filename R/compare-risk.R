rs_compare_risk_normal <- function (decisions, allocations = c(0.5, 0.8), conf_level = 0.95) 
{
    groups <- c("scenario", "budget", "rule")
    keys <- c(groups, "replication")
    metrics <- c("selected_risk", "oracle_risk", "selection_regret")
    required <- c(keys, "allocation", metrics)
    if (!is.data.frame(decisions) || anyDuplicated(names(decisions)) || !all(required %in% names(decisions))) {
        stop("decisions must contain: ", paste(required, collapse = ", "))
    }
    if (!is.numeric(allocations) || length(allocations) != 2L || !is.null(dim(allocations)) || any(!is.finite(allocations)) || 
        any(allocations <= 0 | allocations >= 1) || allocations[1L] >= allocations[2L]) {
        stop("Supply two increasing adaptation fractions between zero and one.")
    }
    if (!is.numeric(conf_level) || length(conf_level) != 1L || !is.finite(conf_level) || conf_level <= 
        0 || conf_level >= 1) {
        stop("conf_level must be strictly between zero and one.")
    }
    finite_column <- function(x) {
        is.numeric(x) && is.null(dim(x)) && all(is.finite(x))
    }
    if (!finite_column(decisions$allocation)) {
        stop("The allocation column must contain finite numeric values.")
    }
    rs_m2_validate_risk_records(decisions)
    allocations <- rs_m3_resolve_allocations(allocations, decisions$allocation)
    lower <- decisions[decisions$allocation == allocations[1L], c(keys, metrics), drop = FALSE]
    upper <- decisions[decisions$allocation == allocations[2L], c(keys, metrics), drop = FALSE]
    if (!nrow(lower) || !nrow(upper)) {
        stop("Both requested allocations must be present in decisions.")
    }
    validate <- function(rows) {
        valid_key <- function(x) {
            is.null(dim(x)) && !anyNA(x) && (is.character(x) || is.factor(x) || finite_column(x))
        }
        if (!all(vapply(rows[keys], valid_key, logical(1))) || anyDuplicated(rows[keys])) {
            stop("Each requested allocation needs unique, complete replication keys.")
        }
        if (!all(vapply(rows[metrics], finite_column, logical(1)))) {
            stop("Selected risk, oracle risk, and selection regret must be finite.")
        }
    }
    validate(lower)
    validate(upper)
    paired <- merge(lower, upper, by = keys, suffixes = c("_lower", "_upper"))
    if (nrow(paired) != nrow(lower) || nrow(paired) != nrow(upper)) {
        stop("Both allocations must contain exactly the same replication keys.")
    }
    differences <- paired[keys]
    for (metric in metrics) {
        differences[[metric]] <- paired[[paste0(metric, "_upper")]] - paired[[paste0(metric, "_lower")]]
    }
    settings <- unique(differences[groups])
    family_size <- nrow(settings)
    critical_value <- stats::qnorm((1 - conf_level)/(2 * family_size), lower.tail = FALSE)
    summary_rows <- lapply(seq_len(family_size), function(i) {
        in_setting <- Reduce(`&`, lapply(groups, function(column) {
            differences[[column]] == settings[[column]][i]
        }))
        values <- differences[in_setting, metrics, drop = FALSE]
        n <- nrow(values)
        if (n < 2L) {
            stop("Each scenario-budget-rule setting needs at least two paired replications.")
        }
        selected_mean <- mean(values$selected_risk)
        selected_se <- stats::sd(values$selected_risk)/sqrt(n)
        data.frame(settings[i, , drop = FALSE], n_pairs = n, selected_risk_difference = selected_mean, 
            selected_risk_mcse = selected_se, simultaneous_lower = selected_mean - critical_value * selected_se, 
            simultaneous_upper = selected_mean + critical_value * selected_se, oracle_risk_difference = mean(values$oracle_risk), 
            regret_difference = mean(values$selection_regret), row.names = NULL)
    })
    structure(list(allocations = allocations, conf_level = conf_level, family_size = family_size, critical_value = critical_value, 
        summary = do.call(rbind, summary_rows), paired_differences = differences), class = "ridge_risk_comparison")
}


#' @noMd
#' @title Compare paired target risks at two adaptation allocations
#' @description Pair decisions by scenario, budget, rule, and replication. Compute risk
#' differences as the higher allocation minus the lower allocation.
#' @param decisions A data frame with columns \code{scenario}, \code{budget},
#'     \code{rule}, \code{replication}, \code{allocation},
#'     \code{selected_risk}, \code{oracle_risk}, and \code{selection_regret}.
#' @param allocations Two increasing fractions whose replication keys match.
#' @param conf_level Simultaneous confidence level.
#' @param method Inference method: \code{"normal"},
#'     \code{"student_t"}, or \code{"bootstrap_t"}.
#'     The default preserves the original normal intervals.
#' @param bootstrap_reps Number of bootstrap resamples
#'     for \code{bootstrap_t}; at least 999.
#' @param seed Optional nonnegative integer seed for
#'     reproducible bootstrap inference. A supplied seed
#'     preserves the caller's RNG state.
#' @details The two allocation fractions specify the proportions of
#' labeled target observations used for model adaptation.
#' The remaining observations are reserved for validation.
#'
#' The function pairs observations using scenario, budget,
#' rule, and replication. Both allocations must have the
#' same replication keys.
#'
#' The selected-risk difference is calculated as the
#' higher allocation minus the lower allocation.
#' A positive difference favors the lower adaptation
#' fraction; a negative difference favors the higher
#' fraction. If a simultaneous interval contains zero,
#' the comparison does not establish a difference at
#' the specified simultaneous confidence level.
#'
#' The \code{summary} component contains the mean
#' selected-risk difference, Monte Carlo standard error,
#' simultaneous interval bounds, oracle-risk difference,
#' and selection-regret difference for each setting.
#'
#' The \code{family_size} component records the number
#' of contrasts included in the simultaneous adjustment.
#' The \code{paired_differences} component contains
#' replication-level differences.
#'
#' Only the selected-risk intervals receive the
#' Bonferroni adjustment. Oracle-risk and regret
#' differences are reported descriptively.
#' @returns A \code{ridge_risk_comparison} object containing paired
#' differences, comparison settings, and per-setting summaries.
#' Selected-risk intervals are Bonferroni adjusted.
#' Oracle-risk and selection-regret differences are descriptive.
#' For non-default methods, the object additionally records
#' the selected method; Student-t critical values are reported
#' per setting. The legacy normal result structure is unchanged.
#' @usage rs_compare_risk(decisions, allocations = c(0.50, 0.80),
#'   conf_level = 0.95, method = "normal",
#'   bootstrap_reps = 3999L, seed = NULL)
#' @rawRd \section{Inference methods}{
#' The default \code{method = "normal"} preserves the
#' original normal-approximation intervals.
#'
#' \code{student_t} uses a Student-t critical value with
#' \eqn{n-1} degrees of freedom for each setting.
#' Under independent normal paired differences it provides
#' finite-sample Bonferroni coverage of at least the
#' nominal simultaneous confidence level.
#'
#' \code{bootstrap_t} resamples paired risk differences
#' within each setting and uses studentized bootstrap
#' quantiles with Bonferroni adjustment. Its intervals
#' need not achieve nominal coverage for small samples,
#' strong skewness, or heavy tails.
#'
#' Bootstrap resampling may fail when too many resamples
#' have zero estimated variance. In that case an informative
#' error is raised. Constant observed differences produce
#' a zero-width interval at the observed mean.
#'
#' Independent Monte Carlo replications are assumed for
#' the stated inferential interpretations. Neither method
#' corrects dependence between replications.
#'
#' Changing the method changes inference, not the
#' paired risk differences or descriptive summaries.
#' }
#' @rawRd \section{Risk-record domain}{
#' All supplied selected and oracle population risks and selection regrets must
#' be finite and nonnegative. Regret must agree with selected risk minus oracle
#' risk, and selected risk cannot be materially below oracle risk.
#' The identity allowance is scale dependent: for each nonzero row the three
#' quantities are divided by their maximum and compared using gamma(8), where
#' gamma(k) = k*u/(1-k*u) and u is half machine epsilon, times the sum of
#' their normalized magnitudes. The allowance covers floating-point arithmetic
#' and full-precision binary or 17-significant-digit decimal serialization,
#' not arbitrary rounding of presentation tables. It never legalizes negative
#' risk levels or negative supplied regrets. Risk contrasts, oracle-risk
#' contrasts, regret contrasts, and confidence interval endpoints may be signed.
#' The same input validation precedes normal, Student-t, and bootstrap-t inference.
#' }
#' @rawRd \section{Stored allocation matching}{
#' Requested allocation identifiers are matched
#' exactly to distinct stored identifiers first.
#' If an exact match is unavailable, exactly one
#' adjacent IEEE-754 binary64 representation above
#' or below the request is permitted.
#' The actual neighboring representations are used;
#' spacing can differ at exponent boundaries.
#' Multiple qualifying stored identifiers are
#' ambiguous and cause an error.
#' The resolved identifiers must remain distinct
#' and increasing.
#' Nearby stored allocations are never merged.
#' Returned allocation identifiers are the resolved
#' stored configurations.
#' This one-step allowance is a numerical interface
#' convention, not a general criterion of mathematical
#' equivalence. Replication pairing and statistical
#' inference are otherwise unchanged.
#' }
#' @examples library(ridgeShift)
#'
#' # Two selection rules, eight paired replications
#' decisions <- expand.grid(
#'   scenario = 'intercept_shift',
#'   budget = 40L,
#'   rule = c('minimum_mse', 'conservative'),
#'   replication = seq_len(8L),
#'   allocation = c(0.50, 0.80),
#'   KEEP.OUT.ATTRS = FALSE,
#'   stringsAsFactors = FALSE
#' )
#'
#' # Construct valid illustrative target risks
#' decisions$oracle_risk <- 1
#'
#' decisions$selected_risk <-
#'   1.4 +
#'   ifelse(decisions$rule == 'conservative', 0.05, 0) +
#'   ifelse(
#'     decisions$allocation == 0.80,
#'     0.12 + 0.01 * (decisions$replication - 4.5),
#'     0
#'   )
#'
#' decisions$selection_regret <-
#'   decisions$selected_risk - decisions$oracle_risk
#'
#' # Compare 80% minus 50% adaptation
#' comparison <- rs_compare_risk(
#'   decisions,
#'   allocations = c(0.50, 0.80),
#'   conf_level = 0.95
#' )
#'
#' print(comparison)
#' comparison$summary

rs_compare_risk <- function(
    decisions,
    allocations = c(0.50, 0.80),
    conf_level = 0.95,
    method = "normal",
    bootstrap_reps = 3999L,
    seed = NULL
) {
    methods <- c("normal", "student_t", "bootstrap_t")

    if (!is.character(method) ||
        length(method) != 1L ||
        is.na(method) ||
        !method %in% methods) {
        stop(
            "method must be one of: normal, student_t, bootstrap_t."
        )
    }

    if (!is.numeric(bootstrap_reps) ||
        length(bootstrap_reps) != 1L ||
        !is.finite(bootstrap_reps) ||
        bootstrap_reps != floor(bootstrap_reps) ||
        bootstrap_reps < 999 ||
        bootstrap_reps > .Machine$integer.max) {
        stop("bootstrap_reps must be an integer >= 999.")
    }

    if (!is.null(seed) &&
        (!is.numeric(seed) ||
         length(seed) != 1L ||
         !is.finite(seed) ||
         seed != floor(seed) ||
         seed < 0 ||
         seed > .Machine$integer.max)) {
        stop("seed must be NULL or a nonnegative integer.")
    }

    # Execute the original function first.
    # This preserves all established validation and pairing.

    result <- rs_compare_risk_normal(
        decisions = decisions,
        allocations = allocations,
        conf_level = conf_level
    )

    # Exact legacy behavior, including return structure.
    if (method == "normal") {
        return(result)
    }

    m <- result$family_size
    alpha <- 1 - conf_level
    tail <- alpha / (2 * m)

    comparison_keys <- c(
        "scenario", "budget", "rule"
    )

    one_setting <- function(i) {
        rows <- rep(TRUE, nrow(result$paired_differences))

        for (column in comparison_keys) {
            rows <- rows &
                result$paired_differences[[column]] ==
                result$summary[[column]][i]
        }

        result$paired_differences$selected_risk[rows]
    }

    if (method == "student_t") {

        critical <- stats::qt(
            1 - tail,
            df = result$summary$n_pairs - 1L
        )

        center <- result$summary$selected_risk_difference
        se <- result$summary$selected_risk_mcse

        result$summary$simultaneous_lower <-
            center - critical * se

        result$summary$simultaneous_upper <-
            center + critical * se

        result$summary$critical_value <- critical

        # A single scalar is meaningful only if all
        # settings share the same replication count.

        result$critical_value <- if (
            length(unique(critical)) == 1L
        ) critical[1L] else NA_real_

        result$method <- method

        return(result)
    }

    # --------------------------------------------------------
    # Bootstrap-t inference
    # --------------------------------------------------------

    compute_intervals <- function() {

        intervals <- matrix(
            NA_real_,
            nrow = nrow(result$summary),
            ncol = 2L
        )

        for (i in seq_len(nrow(intervals))) {

            x <- one_setting(i)
            n <- length(x)

            center <- mean(x)
            se_observed <- stats::sd(x) / sqrt(n)

            if (se_observed == 0) {
                intervals[i, ] <- c(center, center)
                next
            }

            indices <- matrix(
                sample.int(
                    n,
                    size = n * as.integer(bootstrap_reps),
                    replace = TRUE
                ),
                nrow = n
            )

            draws <- matrix(
                x[indices],
                nrow = n
            )

            boot_mean <- colMeans(draws)

            # Center the bootstrap sample explicitly
            # for reliable variance calculation.

            centered <- sweep(
                draws, 2L, boot_mean, "-"
            )

            boot_sd <- sqrt(
                colSums(centered * centered) / (n - 1L)
            )

            valid <- is.finite(boot_sd) & boot_sd > 0

            if (sum(valid) <
                ceiling(0.95 * as.integer(bootstrap_reps))) {
                stop(
                    "Studentized bootstrap is unstable: ",
                    "too many degenerate resamples. ",
                    "Increase sample size or use student_t."
                )
            }

            t_star <- (
                boot_mean[valid] - center
            ) / (boot_sd[valid] / sqrt(n))

            q <- stats::quantile(
                t_star,
                probs = c(tail, 1 - tail),
                names = FALSE,
                type = 7
            )

            intervals[i, ] <- c(
                center - q[2L] * se_observed,
                center - q[1L] * se_observed
            )
        }

        intervals
    }

    # If seed is supplied, restore the exact caller RNG
    # configuration and .Random.seed, even on error.

    if (is.null(seed)) {

        intervals <- compute_intervals()

    } else {

        old_kind <- RNGkind()

        had_seed <- exists(
            ".Random.seed",
            envir = .GlobalEnv,
            inherits = FALSE
        )

        if (had_seed) {
            old_seed <- get(
                ".Random.seed",
                envir = .GlobalEnv,
                inherits = FALSE
            )
        }

        on.exit({
            do.call(RNGkind, as.list(old_kind))

            if (had_seed) {
                assign(
                    ".Random.seed",
                    old_seed,
                    envir = .GlobalEnv
                )
            } else if (exists(
                ".Random.seed",
                envir = .GlobalEnv,
                inherits = FALSE
            )) {
                rm(
                    ".Random.seed",
                    envir = .GlobalEnv
                )
            }
        }, add = TRUE)

        set.seed(
            as.integer(seed),
            kind = "L\u0027Ecuyer-CMRG",
            normal.kind = "Inversion",
            sample.kind = "Rejection"
        )

        intervals <- compute_intervals()
    }

    if (any(!is.finite(intervals)) ||
        any(intervals[, 1L] > intervals[, 2L])) {
        stop("Bootstrap confidence intervals are invalid.")
    }

    result$summary$simultaneous_lower <- intervals[, 1L]
    result$summary$simultaneous_upper <- intervals[, 2L]

    result$critical_value <- NA_real_
    result$summary$critical_value <- NA_real_

    result$method <- method
    result$bootstrap_reps <- as.integer(bootstrap_reps)

    result
}


rs_m2_validate_risk_records <- function (decisions) 
{
    selected <- decisions$selected_risk
    oracle <- decisions$oracle_risk
    regret <- decisions$selection_regret
    finite_vector <- function(x) is.numeric(x) && is.null(dim(x)) && all(is.finite(x))
    if (!finite_vector(selected) || !finite_vector(oracle) || !finite_vector(regret)) 
        stop("Selected risk, oracle risk, and selection regret must be finite numeric values.", call. = FALSE)
    if (any(selected < 0) || any(oracle < 0)) 
        stop("Selected and oracle population risks must be nonnegative.", call. = FALSE)
    if (any(regret < 0)) 
        stop("Selection regret must be nonnegative.", call. = FALSE)
    scale <- pmax(selected, oracle, regret)
    positive <- scale > 0
    if (!any(positive)) 
        return(invisible(TRUE))
    s <- selected[positive]/scale[positive]
    o <- oracle[positive]/scale[positive]
    g <- regret[positive]/scale[positive]
    bound <- rs_m2_gamma(8L) * (abs(s) + abs(o) + abs(g))
    if (any(o - s > bound)) 
        stop("Selected risk cannot be materially below oracle risk.", call. = FALSE)
    if (any(abs(g - (s - o)) > bound)) 
        stop("Selection regret must equal selected risk minus oracle risk within the full-precision arithmetic allowance.", 
            call. = FALSE)
    invisible(TRUE)
}

rs_m3_adjacent_double <- function (x, direction) 
{
    stopifnot(is.numeric(x), length(x) == 1L, is.finite(x), x > 0, x < 1, direction %in% c(-1L, 1L), 
        .Machine$double.base == 2L, .Machine$double.digits == 53L)
    bytes <- as.integer(writeBin(as.double(x), raw(), size = 8L, endian = "big"))
    stopifnot(length(bytes) == 8L)
    for (i in 8:1) {
        value <- bytes[i] + direction
        if (value >= 0L && value <= 255L) {
            bytes[i] <- value
            break
        }
        else {
            bytes[i] <- if (direction == 1L) {
                0L
            }
            else {
                255L
            }
        }
    }
    readBin(as.raw(bytes), what = "double", n = 1L, size = 8L, endian = "big")
}

rs_m3_resolve_one <- function (request, stored) 
{
    if (!is.numeric(request) || length(request) != 1L || !is.finite(request) || request <= 0 || request >= 
        1) {
        stop("Requested allocation must be between zero and one.", call. = FALSE)
    }
    if (!is.numeric(stored) || !is.null(dim(stored)) || any(!is.finite(stored))) {
        stop("Stored allocations must be finite numeric values.", call. = FALSE)
    }
    stored <- unique(as.double(stored))
    stored <- stored[stored > 0 & stored < 1]
    exact <- stored[stored == request]
    if (length(exact) == 1L) {
        return(list(key = exact, resolution = "EXACT"))
    }
    adjacent <- c(rs_m3_adjacent_double(request, -1L), rs_m3_adjacent_double(request, 1L))
    candidates <- stored[stored %in% adjacent]
    if (!length(candidates)) {
        stop("No matching allocation within one binary64 step.", call. = FALSE)
    }
    if (length(candidates) != 1L) {
        stop("Ambiguous approximate allocation match.", call. = FALSE)
    }
    list(key = candidates[1L], resolution = "ADJACENT_BINARY64")
}

rs_m3_resolve_allocations <- function (allocations, stored) 
{
    resolved <- allocations
    for (i in seq_along(allocations)) {
        match <- rs_m3_resolve_one(allocations[i], stored)
        if (match$resolution != "EXACT") {
            resolved[i] <- match$key
        }
    }
    if (length(resolved) != 2L || resolved[1L] >= resolved[2L]) {
        stop("Requested allocations resolve to the same or ", "incorrectly ordered stored configurations.", 
            call. = FALSE)
    }
    resolved
}
