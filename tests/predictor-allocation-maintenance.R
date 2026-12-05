library(ridgeShift)
permanent_m3_tests <- function () 
{
    update <- ridgeShift::rs_update
    sensitivity <- ridgeShift::rs_sensitivity
    validate <- ridgeShift::rs_validate_data
    compare <- ridgeShift::rs_compare_risk
    report <- ridgeShift::rs_report
    audit <- ridgeShift::rs_audit
    adjacent <- getFromNamespace("rs_m3_adjacent_double", "ridgeShift")
    resolve <- getFromNamespace("rs_m3_resolve_one", "ridgeShift")
    seed <- function() {
        RNGkind("L'Ecuyer-CMRG", "Inversion", "Rejection")
        set.seed(2001L)
    }
    expect_error <- function(expr, pattern) {
        error <- tryCatch({
            force(expr)
            NULL
        }, error = conditionMessage)
        stopifnot(is.character(error), length(error) == 1L, grepl(pattern, error, ignore.case = TRUE))
        invisible(error)
    }
    x <- cbind(x1 = sin(seq_len(40L)), x2 = cos(seq_len(40L)/3))
    y <- 1 + x[, 1L] - 0.4 * x[, 2L] + sin(seq_len(40L)/7)
    ord <- seq_len(nrow(x))
    penalties <- c(0.01, 0.1, 1)
    fit_model <- function(sx, tx) {
        seed()
        update(sx, y, tx, y, target_order = ord, lambda = penalties)
    }
    seed()
    fit <- fit_model(x, x)
    df_fit <- fit_model(as.data.frame(x), as.data.frame(x))
    stopifnot(identical(fit$coefficients, df_fit$coefficients), identical(rownames(fit$coefficients)[-1L], 
        colnames(x)))
    unnamed <- unname(x)
    positional <- fit_model(unnamed, unnamed)
    stopifnot(is.null(rownames(positional$coefficients)), isTRUE(validate(list(x = unnamed, y = y), list(x = unnamed, 
        y = y))$valid))
    for (rule in c("F", "G")) {
        beta <- fit$coefficients[, fit$decisions[[rule]]$selected]
        expected <- drop(beta[1L] + x %*% beta[-1L])
        stopifnot(identical(predict(fit, x, rule = rule), expected), identical(predict(fit, x[, c(2L, 
            1L), drop = FALSE], rule = rule), expected))
        beta <- positional$coefficients[, positional$decisions[[rule]]$selected]
        stopifnot(identical(predict(positional, unnamed, rule = rule), drop(beta[1L] + unnamed %*% beta[-1L])))
    }
    bad_names <- list(c("x1", "x1"), c("x1", NA_character_), c("x1", ""), c("x1", " "))
    for (nm in bad_names) {
        for (type in c("matrix", "data.frame")) {
            bad <- if (type == "matrix") {
                x
            }
            else {
                as.data.frame(x)
            }
            colnames(bad) <- nm
            expect_error(validate(list(x = x, y = y), list(x = bad, y = y)), "predictor|names")
            expect_error(fit_model(bad, bad), "predictor|names")
            seed()
            before <- .Random.seed
            expect_error(sensitivity(bad, y, bad, y, lambda = penalties), "predictor|names")
            stopifnot(identical(before, .Random.seed))
            expect_error(predict(fit, bad), "predictor|names")
        }
    }
    expect_error(fit_model(x, unnamed), "matching columns")
    expect_error(fit_model(unnamed, x), "matching columns")
    expect_error(fit_model(x, x[, c(2L, 1L), drop = FALSE]), "matching columns")
    expect_error(predict(fit, unnamed), "fitted predictor names")
    legacy <- fit
    rownames(legacy$coefficients) <- c("(Intercept)", "x1", "x1")
    expect_error(predict(legacy, x), "Legacy fitted predictor identities")
    expect_error(report(fit = legacy, display = FALSE, plots = FALSE), "Legacy fitted predictor identities")
    expect_error(audit(fit = legacy), "Legacy fitted predictor identities")
    one <- x[, 1L, drop = FALSE]
    one_fit <- fit_model(one, one)
    stopifnot(identical(rownames(one_fit$coefficients)[-1L], "x1"), length(predict(one_fit, one)) == 
        nrow(one))
    invalid <- ord
    invalid[1L] <- invalid[2L]
    for (interface in list(update, sensitivity)) {
        seed()
        before <- .Random.seed
        expect_error(interface(x, y, x, y, target_order = invalid, lambda = penalties), "target_order must be a permutation")
        stopifnot(identical(before, .Random.seed))
    }
    below <- 0.5 - 2^-54
    above <- 0.5 + 2^-53
    stopifnot(identical(adjacent(0.5, -1L), below), identical(adjacent(0.5, 1L), above), identical(resolve(0.5, 
        below)$key, below), identical(resolve(0.5, above)$key, above), identical(resolve(0.5, c(below, 
        0.5, above))$key, 0.5))
    expect_error(resolve(0.5, c(below, above)), "Ambiguous")
    expect_error(resolve(0.5, 0.5 + 2^-52), "No matching allocation")
    records <- data.frame(scenario = "maintenance", budget = 80L, rule = "F", replication = rep(seq_len(20L), 
        2L), allocation = rep(c(0.5, 0.1 + 0.7), each = 20L), selected_risk = c(rep(3, 20L), seq(1.1, 
        2.9, length.out = 20L)), oracle_risk = 1, stringsAsFactors = FALSE)
    records$selection_regret <- records$selected_risk - records$oracle_risk
    for (method in c("normal", "student_t", "bootstrap_t")) {
        compare_at <- function(d, allocations) {
            compare(d, allocations = allocations, method = method, bootstrap_reps = 999L, seed = 2001L)
        }
        exact <- compare_at(records, c(0.5, 0.1 + 0.7))
        approximate <- compare_at(records, c(0.5, 0.8))
        stopifnot(identical(exact, approximate), exact$summary$selected_risk_difference < 0)
        duplicate <- rbind(records, records[1L, , drop = FALSE])
        expect_error(compare_at(duplicate, c(0.5, 0.8)), "unique, complete replication keys")
        invalid_risk <- records
        invalid_risk$selection_regret[1L] <- -1e-14
        expect_error(compare_at(invalid_risk, c(0.5, 0.8)), "nonnegative")
        expect_error(compare_at(records, c(0.1 + 0.7, 0.8)), "same or incorrectly ordered")
    }
    cat("Q24/Q27/Q28 permanent regression tests: PASS\n")
    invisible(TRUE)
}
permanent_m3_tests()
