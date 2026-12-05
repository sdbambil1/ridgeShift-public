rs_q7_q6 <- local({
    TOL <- 1e-08
    SEED <- 2001L
    candidates <- LETTERS[1:5]
    updates <- LETTERS[2:5]
    check <- function(x, msg) {
        if (!isTRUE(x)) 
            stop(msg, call. = FALSE)
        invisible(TRUE)
    }
    near <- function(x, y, tol = TOL) {
        identical(dim(x), dim(y)) && length(x) == length(y) && all(is.finite(x)) && all(is.finite(y)) && all(abs(x - y) <= tol * pmax(1, abs(x), abs(y)))
    }
    ridge_path <- function(x, y, lambda) rs_ridge_path(x, y, lambda)
    get_rng <- function() rs_q7_get_rng()
    q4 <- rs_q7_q4
    compact_plan <- function(plan) {
        q4$validate_plan(plan)
        meta <- plan[setdiff(names(plan), "splits")]
        if (!is.null(plan$fold_id)) {
            candidate <- lapply(seq_along(plan$splits), function(k) list(train = which(plan$fold_id != k), assess = which(plan$fold_id == k)))
            exact <- all(vapply(seq_along(candidate), function(i) identical(as.integer(candidate[[i]]$train), as.integer(plan$splits[[i]]$train)) && identical(as.integer(candidate[[i]]$assess), as.integer(plan$splits[[i]]$assess)), logical(1L)))
            if (exact) 
                return(list(kind = "fold_id", metadata = meta, indices = NULL))
        }
        pack_indices <- function(x) {
            if (length(x) > 0L && all(diff(x) == 1L)) 
                list(kind = "interval", first = x[1L], last = x[length(x)])
            else list(kind = "explicit", value = x)
        }
        packed <- lapply(plan$splits, function(z) list(train = pack_indices(z$train), assess = pack_indices(z$assess)))
        list(kind = "indexed", metadata = meta, indices = packed)
    }
    expand_plan <- function(packed) {
        plan <- packed$metadata
        unpack <- function(x) {
            if (x$kind == "interval") 
                seq.int(x$first, x$last)
            else x$value
        }
        plan$splits <- if (packed$kind == "fold_id") {
            lapply(seq_len(max(plan$fold_id)), function(k) list(train = which(plan$fold_id != k), assess = which(plan$fold_id == k)))
        }
        else {
            lapply(packed$indices, function(s) list(train = unpack(s$train), assess = unpack(s$assess)))
        }
        q4$validate_plan(plan)
        plan
    }
    compact_tuning <- function(x, y, lambda, plan) {
        contract <- q4$validate_plan(plan)
        complete <- all(contract$coverage == 1L)
        errors <- if (complete) 
            matrix(NA_real_, nrow(x), length(lambda))
        else NULL
        total <- numeric(length(lambda))
        count <- 0L
        components <- c(factorization_and_path = 0, prediction = 0, aggregation = 0)
        for (s in plan$splits) {
            start <- proc.time()["elapsed"]
            coefficients <- ridge_path(x[s$train, , drop = FALSE], y[s$train], lambda)
            components[1L] <- components[1L] + unname(proc.time()["elapsed"] - start)
            start <- proc.time()["elapsed"]
            prediction <- cbind(1, x[s$assess, , drop = FALSE]) %*% coefficients
            loss <- (y[s$assess] - prediction)^2
            components[2L] <- components[2L] + unname(proc.time()["elapsed"] - start)
            start <- proc.time()["elapsed"]
            if (complete) 
                errors[s$assess, ] <- loss
            else total <- total + colSums(loss)
            count <- count + length(s$assess)
            components[3L] <- components[3L] + unname(proc.time()["elapsed"] - start)
        }
        stopifnot(count == contract$assessed_occurrences)
        mse <- if (complete) 
            colMeans(errors)
        else total/count
        stopifnot(all(is.finite(mse)))
        list(index = which.min(mse), mse = mse, fold_id = plan$fold_id, component_elapsed = components, assessed_occurrences = count)
    }
    bootstrap_t_core <- function(x, B, batch) {
        stopifnot(is.numeric(x), length(x) >= 2L, all(is.finite(x)), B >= 999L, batch >= 1L, batch <= B)
        n <- length(x)
        center <- mean(x)
        observed_SE <- stats::sd(x)/sqrt(n)
        if (observed_SE == 0) {
            return(list(center = center, SE = 0, statistics = rep(NA_real_, B), valid = rep(FALSE, B), valid_fraction = NA_real_, degenerate = TRUE, rng = get_rng()))
        }
        tstar <- rep(NA_real_, B)
        valid <- logical(B)
        for (first in seq.int(1L, B, by = batch)) {
            last <- min(B, first + batch - 1L)
            b <- last - first + 1L
            indices <- matrix(sample.int(n, size = n * b, replace = TRUE), nrow = n)
            draws <- matrix(x[indices], nrow = n)
            bootstrap_mean <- colMeans(draws)
            centered_draws <- sweep(draws, 2L, bootstrap_mean, "-")
            bootstrap_sd <- sqrt(colSums(centered_draws * centered_draws)/(n - 1L))
            good <- is.finite(bootstrap_sd) & bootstrap_sd > 0
            locations <- first:last
            valid[locations] <- good
            tstar[locations[good]] <- (bootstrap_mean[good] - center)/(bootstrap_sd[good]/sqrt(n))
        }
        list(center = center, SE = observed_SE, statistics = tstar, valid = valid, valid_fraction = mean(valid), degenerate = FALSE, rng = get_rng())
    }
    environment()
})

rs_ridge_path <-
function (x, y, lambda) 
{
    x_mean <- colMeans(x)
    y_mean <- mean(y)
    xc <- sweep(x, 2L, x_mean, "-")
    yc <- y - y_mean
    if (any(!is.finite(xc)) || any(!is.finite(yc))) 
        stop("Unsupported numerical scale during ridge centering.")
    decomposition <- svd(xc)
    projected <- drop(crossprod(decomposition$u, yc))
    squared <- decomposition$d^2
    penalty <- nrow(x) * lambda
    numerator <- decomposition$d * projected
    if (any(!is.finite(squared)) || any(!is.finite(numerator)) || any(!is.finite(penalty)) || any(penalty <= 0)) 
        stop("Unsupported numerical scale in ridge factorization.")
    denominator <- outer(squared, penalty, "+")
    if (any(!is.finite(denominator)) || any(denominator <= 0)) 
        stop("Unsupported ridge denominator arithmetic.")
    weights <- numerator/denominator
    slopes <- decomposition$v %*% weights
    result <- rbind(y_mean - drop(crossprod(x_mean, slopes)), slopes)
    if (any(!is.finite(result))) 
        stop("Ridge coefficients are not finite.")
    result
}

rs_q7_bootstrap <-
function (x, B) 
{
    B <- as.integer(B)
    batch <- as.integer(min(64L, B, floor(.Machine$integer.max/length(x))))
    if (batch < 1L) 
        stop("Unsupported bootstrap array dimensions.")
    rs_q7_q6$bootstrap_t_core(x = x, B = B, batch = batch)
}

rs_compare_risk <-
function (decisions, allocations = c(0.5, 0.8), conf_level = 0.95, method = "normal", bootstrap_reps = 3999L, seed = NULL) 
{
    methods <- c("normal", "student_t", "bootstrap_t")
    if (!is.character(method) || length(method) != 1L || is.na(method) || !method %in% methods) {
        stop("method must be one of: normal, student_t, bootstrap_t.")
    }
    if (!is.numeric(bootstrap_reps) || length(bootstrap_reps) != 1L || !is.finite(bootstrap_reps) || bootstrap_reps != floor(bootstrap_reps) || bootstrap_reps < 999 || bootstrap_reps > .Machine$integer.max) {
        stop("bootstrap_reps must be an integer >= 999.")
    }
    if (!is.null(seed) && (!is.numeric(seed) || length(seed) != 1L || !is.finite(seed) || seed != floor(seed) || seed < 0 || seed > .Machine$integer.max)) {
        stop("seed must be NULL or a nonnegative integer.")
    }
    result <- rs_compare_risk_normal(decisions = decisions, allocations = allocations, conf_level = conf_level)
    if (method == "normal") {
        return(result)
    }
    m <- result$family_size
    alpha <- 1 - conf_level
    tail <- alpha/(2 * m)
    comparison_keys <- c("scenario", "budget", "rule")
    one_setting <- function(i) {
        rows <- rep(TRUE, nrow(result$paired_differences))
        for (column in comparison_keys) {
            rows <- rows & result$paired_differences[[column]] == result$summary[[column]][i]
        }
        result$paired_differences$selected_risk[rows]
    }
    if (method == "student_t") {
        critical <- stats::qt(1 - tail, df = result$summary$n_pairs - 1L)
        center <- result$summary$selected_risk_difference
        se <- result$summary$selected_risk_mcse
        result$summary$simultaneous_lower <- center - critical * se
        result$summary$simultaneous_upper <- center + critical * se
        result$summary$critical_value <- critical
        result$critical_value <- if (length(unique(critical)) == 1L) 
            critical[1L]
        else NA_real_
        result$method <- method
        return(result)
    }
    compute_intervals <- function() {
        intervals <- matrix(NA_real_, nrow = nrow(result$summary), ncol = 2L)
        for (i in seq_len(nrow(intervals))) {
            x <- one_setting(i)
            n <- length(x)
            center <- mean(x)
            se_observed <- stats::sd(x)/sqrt(n)
            if (se_observed == 0) {
                intervals[i, ] <- c(center, center)
                next
            }
            batch_result <- rs_q7_bootstrap(x, bootstrap_reps)
            valid <- batch_result$valid
            if (sum(valid) < ceiling(0.95 * as.integer(bootstrap_reps))) {
                stop("Studentized bootstrap is unstable: ", "too many degenerate resamples. ", "Increase sample size or use student_t.")
            }
            t_star <- batch_result$statistics[valid]
            q <- stats::quantile(t_star, probs = c(tail, 1 - tail), names = FALSE, type = 7)
            intervals[i, ] <- c(center - q[2L] * se_observed, center - q[1L] * se_observed)
        }
        intervals
    }
    if (is.null(seed)) {
        intervals <- compute_intervals()
    }
    else {
        old_kind <- RNGkind()
        had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
        if (had_seed) {
            old_seed <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
        }
        on.exit({
            do.call(RNGkind, as.list(old_kind))
            if (had_seed) {
                assign(".Random.seed", old_seed, envir = .GlobalEnv)
            } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
                rm(".Random.seed", envir = .GlobalEnv)
            }
        }, add = TRUE)
        set.seed(as.integer(seed), kind = "L'Ecuyer-CMRG", normal.kind = "Inversion", sample.kind = "Rejection")
        intervals <- compute_intervals()
    }
    if (any(!is.finite(intervals)) || any(intervals[, 1L] > intervals[, 2L])) {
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
