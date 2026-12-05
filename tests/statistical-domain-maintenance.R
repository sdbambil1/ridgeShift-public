library(ridgeShift)
RNGkind("L'Ecuyer-CMRG", "Inversion", "Rejection")
set.seed(2001L)

minimal_fit <- function (b, intercept = 0) 
{
    coefficients <- matrix(0, nrow = length(b) + 1L, ncol = 5L, dimnames = list(c("(Intercept)", paste0("x", 
        seq_along(b))), LETTERS[1:5]))
    coefficients[-1L, "A"] <- b
    coefficients[1L, "A"] <- intercept
    list(coefficients = coefficients, decisions = list(F = list(selected = "A"), G = list(selected = "B")))
}

population_parameters <- function (sigma, variance = 0, intercept = 0) 
{
    p <- nrow(sigma)
    list(intercept = intercept, beta = rep(0, p), covariance = sigma, error_variance = variance, mean = rep(0, 
        p))
}

general_covariance_fixtures <- function () 
{
    a <- rbind(c(1, 0), c(0, 1), c(1, 1))
    b <- rbind(c(1, 0), c(2, 1), c(3, 0), c(4, 1))
    factor3 <- rbind(diag(3), c(1, 1, 0), c(0, 1, 1))
    v <- c(1, 0, 1, 1)
    w <- c(0, 1, 1, -1)
    h1 <- (2^40 + 1)/2^43
    h2 <- (2^39 + 7)/2^43
    noninteger <- h1 * outer(v, v) + h2 * outer(w, w)
    gram_case <- function(factor, discrepancy, scale = 1) {
        list(sigma = scale * tcrossprod(factor), b = discrepancy, expected = scale * sum(drop(crossprod(factor, 
            discrepancy))^2), valid = TRUE, expected_rank = ncol(factor), factor = factor, scale = scale)
    }
    list(rank2_null = gram_case(a, c(1, 1, -1)), rank2_positive = gram_case(a, c(1, 0, 1)), rank2_p4_null = gram_case(b, 
        c(-3, 0, 1, 0)), rank3_p5_null = gram_case(factor3, c(-1, -1, 0, 1, 0)), rank3_p5_positive = gram_case(factor3, 
        c(1, 0, 1, 0, 0)), rank2_small_scale = gram_case(a, c(1, 0, 1), 2^-300), rank2_large_scale = gram_case(a, 
        c(1, 0, 1), 2^300), general_dyadic_null = list(sigma = noninteger, b = c(-1, -1, 1, 0), expected = 0, 
        valid = TRUE, expected_rank = 2L), general_dyadic_positive = list(sigma = noninteger, b = c(1, 
        0, 0, 0), expected = h1, valid = TRUE, expected_rank = 2L), indefinite_positive_diagonal = list(sigma = matrix(c(1, 
        2, 2, 1), 2L), b = c(1, -1), expected = -2, valid = FALSE), indefinite_adjacent_double = list(sigma = matrix(c(1, 
        1 + .Machine$double.eps, 1 + .Machine$double.eps, 1), 2L), b = c(1, -1), expected = -2 * .Machine$double.eps, 
        valid = FALSE), indefinite_zero_variance = list(sigma = matrix(c(0, 0.1, 0.1, 1), 2L), b = c(1, 
        -1), expected = 0.8, valid = FALSE))
}

permanent_domain_tests <- function () 
{
    expect_error <- function(expr, pattern) {
        error <- tryCatch({
            force(expr)
            NULL
        }, error = conditionMessage)
        stopifnot(is.character(error), length(error) == 1L, grepl(pattern, error, ignore.case = TRUE))
    }
    risk <- function(sigma, b, variance = 0, intercept = 0) {
        ridgeShift::rs_target_risk(minimal_fit(b), population_parameters(sigma, variance, intercept))
    }
    stopifnot(risk(diag(2), c(2, -1))$candidate_risk["A"] == 5)
    stopifnot(risk(matrix(0, 2, 2), c(2, -1))$candidate_risk["A"] == 0)
    stopifnot(risk(matrix(1, 2, 2), c(1, -1))$candidate_risk["A"] == 0)
    rounding <- tcrossprod(c(1, 2, 3))
    stopifnot(risk(rounding, c(2, -1, 0))$candidate_risk["A"] == 0)
    for (item in general_covariance_fixtures()) {
        if (item$valid) {
            result <- suppressWarnings(risk(item$sigma, item$b))
            stopifnot(all(is.finite(result$candidate_risk)), all(result$candidate_risk >= 0))
            actual <- unname(result$candidate_risk["A"])
            if (item$expected == 0) 
                stopifnot(actual == 0)
            else {
                stopifnot(abs(actual - item$expected) <= 64 * .Machine$double.eps * abs(item$expected))
            }
        }
        else {
            expect_error(risk(item$sigma, item$b), "positive semidefinite|indefinite")
        }
    }
    for (scale in c(1e-100, 1, 1e+100)) {
        stopifnot(risk(scale * matrix(1, 2, 2), c(1, 1))$candidate_risk["A"] == 4 * scale)
        expect_error(risk(diag(c(scale, -scale * 1e-09)), c(0, 100)), "covariance|variance")
    }
    expect_error(risk(diag(c(1, -1e-09)), c(0, 100), variance = 1e+06), "covariance|variance")
    expect_error(risk(diag(c(1, -1e-09)), c(0, 100), intercept = 1e+06), "covariance|variance")
    expect_error(risk(diag(2), c(1e+200, 1e+200)), "nonfinite|finite")
    expect_error(ridgeShift::rs_target_risk(minimal_fit(c(0, 0), 1e+200), population_parameters(diag(2))), 
        "nonfinite|finite")
    x <- cbind(x1 = sin(seq_len(40)), x2 = cos(seq_len(40)/3))
    y <- 0.5 + x[, 1] - 0.2 * x[, 2] + sin(seq_len(40)/7)
    truth <- population_parameters(diag(2), variance = 0.25)
    bad <- population_parameters(diag(c(1, -1e-09)), variance = 1e+06)
    set.seed(2001L)
    fit <- ridgeShift::rs_update(x, y, x, y, target_order = seq_len(nrow(x)), lambda = c(0.01, 0.1, 1), 
        target_parameters = truth)
    stopifnot(all(is.finite(fit$risk$candidate_risk)), all(fit$risk$candidate_risk >= 0))
    expect_error(ridgeShift::rs_update(x, y, x, y, target_order = seq_len(nrow(x)), lambda = c(0.01, 
        0.1, 1), target_parameters = bad), "covariance|variance")
    expect_error(ridgeShift::rs_sensitivity(x, y, x, y, allocations = c(0.5, 0.8), target_order = seq_len(nrow(x)), 
        lambda = c(0.01, 0.1, 1), target_parameters = bad), "covariance|variance")
    output <- utils::capture.output(tables <- ridgeShift::rs_report(fit = fit, display = FALSE, plots = FALSE))
    stopifnot(length(output) >= 0L, all(tables[["1. Candidate performance"]]$Exact_Target_Risk >= 0))
    records <- data.frame(scenario = "maintenance", budget = 80L, rule = "F", replication = rep(seq_len(20L), 
        2L), allocation = rep(c(0.5, 0.8), each = 20L), selected_risk = c(rep(3, 20L), seq(1.1, 2.9, 
        length.out = 20L)), oracle_risk = rep(1, 40L), stringsAsFactors = FALSE)
    records$selection_regret <- records$selected_risk - records$oracle_risk
    for (method in c("normal", "student_t", "bootstrap_t")) {
        compare <- function(d) ridgeShift::rs_compare_risk(d, allocations = c(0.5, 0.8), method = method, 
            bootstrap_reps = 999L, seed = 2001L)
        negative <- compare(records)
        stopifnot(negative$summary$selected_risk_difference[1L] < 0, negative$summary$regret_difference[1L] < 
            0)
        reverse <- records
        reverse$allocation <- ifelse(reverse$allocation == 0.5, 0.8, 0.5)
        stopifnot(compare(reverse)$summary$selected_risk_difference[1L] > 0)
        zeros <- records
        zeros$selected_risk <- zeros$oracle_risk <- zeros$selection_regret <- 0
        zero_result <- compare(zeros)$summary
        stopifnot(zero_result$selected_risk_difference == 0, zero_result$simultaneous_lower == 0, zero_result$simultaneous_upper == 
            0)
        for (field in c("selected_risk", "oracle_risk", "selection_regret")) {
            invalid <- records
            invalid[[field]][1L] <- -1e-14
            expect_error(compare(invalid), "nonnegative")
            invalid <- records
            invalid[[field]][1L] <- Inf
            expect_error(compare(invalid), "finite")
        }
        invalid <- records
        invalid$oracle_risk[1L] <- invalid$selected_risk[1L] + 1
        invalid$selection_regret[1L] <- 0
        expect_error(compare(invalid), "oracle risk|regret")
        invalid <- records
        invalid$selection_regret[1L] <- 100
        expect_error(compare(invalid), "Selection regret must equal")
        rounded <- records
        rounded$selected_risk[1L] <- 1.2345
        rounded$oracle_risk[1L] <- 1.1111
        rounded$selection_regret[1L] <- 0.12
        expect_error(compare(rounded), "Selection regret must equal")
        roundtrip <- records
        for (field in c("selected_risk", "oracle_risk", "selection_regret")) roundtrip[[field]] <- as.numeric(sprintf("%.17g", 
            records[[field]]))
        stopifnot(decimal_check(records, roundtrip, negative, compare(roundtrip))$pass)
    }
    cat("Q23/Q25 permanent package regression tests: PASS\n")
    invisible(TRUE)
}

decimal_check <- function (records, converted, a, b) 
{
    keys <- c("scenario", "budget", "rule", "replication")
    metrics <- c("selected_risk", "oracle_risk", "selection_regret")
    canonical <- function(d) {
        stopifnot(all(keys %in% names(d)), !anyNA(d[keys]), !anyDuplicated(d[keys]))
        d <- d[do.call(order, unname(as.list(d[keys]))), , drop = FALSE]
        rownames(d) <- NULL
        d
    }
    independent_pairs <- function(d) {
        lower <- canonical(d[d$allocation == 0.5, ])
        upper <- canonical(d[d$allocation == 0.8, ])
        stopifnot(nrow(lower) >= 2L, identical(lower[keys], upper[keys]))
        out <- lower[keys]
        for (field in metrics) {
            out[[field]] <- upper[[field]] - lower[[field]]
        }
        out
    }
    input_checks <- do.call(rbind, lapply(metrics, function(field) {
        x <- records[[field]]
        y <- converted[[field]]
        bound <- 2 * .Machine$double.eps * pmax(abs(x), abs(y))
        data.frame(Field = field, Row = seq_along(x), Original = x, Converted = y, Error = abs(x - y), 
            Bound = bound, Pass = is.finite(x) & is.finite(y) & x >= 0 & y >= 0 & abs(x - y) <= bound)
    }))
    pa <- independent_pairs(records)
    pb <- independent_pairs(converted)
    fields <- c("selected_risk_difference", "selected_risk_mcse", "simultaneous_lower", "simultaneous_upper", 
        "oracle_risk_difference", "regret_difference")
    u <- .Machine$double.eps/2
    gamma64 <- 64 * u/(1 - 64 * u)
    scales <- c(rep(max(abs(c(records$selected_risk, converted$selected_risk))), 4L), max(abs(c(records$oracle_risk, 
        converted$oracle_risk))), max(abs(c(records$selection_regret, converted$selection_regret))))
    av <- as.numeric(unlist(a$summary[fields], use.names = FALSE))
    bv <- as.numeric(unlist(b$summary[fields], use.names = FALSE))
    stopifnot(length(av) == 6L, length(bv) == 6L, all(is.finite(av)), all(is.finite(bv)))
    bound <- gamma64 * pmax(abs(av), abs(bv), scales)
    summary_checks <- data.frame(Quantity = fields, Original = av, Converted = bv, Error = abs(av - bv), 
        Bound = bound, Pass = abs(av - bv) <= bound)
    descriptive <- function(obj, pairs) {
        expected <- c(mean(pairs$selected_risk), stats::sd(pairs$selected_risk)/sqrt(nrow(pairs)), mean(pairs$oracle_risk), 
            mean(pairs$selection_regret))
        observed <- c(obj$summary$selected_risk_difference, obj$summary$selected_risk_mcse, obj$summary$oracle_risk_difference, 
            obj$summary$regret_difference)
        limits <- gamma64 * pmax(abs(expected), abs(observed), scales[c(1L, 2L, 5L, 6L)])
        all(is.finite(observed) & abs(expected - observed) <= limits)
    }
    metadata <- setdiff(names(a), c("summary", "paired_differences"))
    other_summary <- setdiff(names(a$summary), fields)
    checks <- c(inputs = all(input_checks$Pass), identifiers = identical(records[setdiff(names(records), 
        metrics)], converted[setdiff(names(converted), metrics)]), original_pairs = identical(canonical(a$paired_differences)[c(keys, 
        metrics)], pa[c(keys, metrics)]), converted_pairs = identical(canonical(b$paired_differences)[c(keys, 
        metrics)], pb[c(keys, metrics)]), original_reference = descriptive(a, pa), converted_reference = descriptive(b, 
        pb), metadata = identical(a[metadata], b[metadata]), summary_structure = identical(a$summary[other_summary], 
        b$summary[other_summary]), numerical_summary = all(summary_checks$Pass))
    list(pass = all(checks), checks = checks, input_checks = input_checks, summary_checks = summary_checks, 
        original_pairs = pa, converted_pairs = pb)
}

permanent_domain_tests()
