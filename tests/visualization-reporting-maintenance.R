library(ridgeShift)
permanent_tests <- function () 
{
    ns <- asNamespace("ridgeShift")
    interpret <- get("rs_report_interpret", ns)
    extract <- get("rs_m4_risk_data", ns)
    scores <- list(unique = c(A = 2, B = 1, C = 3, D = 4, E = 5), tie = c(A = 1, B = 1, C = 3, D = 4, 
        E = 5), multiple = c(A = 1, B = 1, C = 1, D = 4, E = 5), near = c(A = 1.000000000001, B = 1, 
        C = 2, D = 3, E = 4))
    for (x in scores) {
        expected <- names(x)[x == min(x)]
        for (digits in c(4L, 8L, 12L, 17L)) {
            table <- data.frame(Strategy = names(x), Validation_MSE = as.numeric(x))
            result <- interpret(list(`1. Candidate performance` = table), digits = digits)[[1L]]
            prefix <- paste0("Strategy ", paste(expected, collapse = ", "), if (length(expected) > 1L) {
                " share the exact minimum"
            }
            else {
                " has the lowest"
            })
            stopifnot(startsWith(result, prefix))
            allocation <- data.frame(Allocation = "50%", Candidate = names(x), Validation_MSE = as.numeric(x))
            result <- interpret(list(`4. Allocation candidate performance` = allocation), digits = digits)[[1L]]
            stopifnot(startsWith(result, paste0("At 50%, ", prefix)))
        }
    }
    f <- data.frame(allocation = c(0.3, 0.5, 0.8), selected_risk = c(0.5, 0.375, 0.375), oracle_risk = rep(0.375, 
        3L), selection_regret = c(0.125, 0, 0))
    g <- f
    g$selected_risk <- c(1.25, 0.75, 0.5)
    g$selection_regret <- c(0.875, 0.375, 0.125)
    before <- serialize(list(f, g), NULL, version = 3L)
    observed <- extract(f, g)
    stopifnot(identical(observed$shares, 100 * f$allocation), identical(observed$F_risk, f$selected_risk), 
        identical(observed$G_risk, g$selected_risk), identical(observed$oracle, f$oracle_risk), identical(observed$F_regret, 
            f$selection_regret), identical(observed$G_regret, g$selection_regret), identical(serialize(list(f, 
            g), NULL, version = 3L), before), is.null(extract(f["allocation"], g["allocation"])))
    partial <- f
    partial$selection_regret <- NULL
    error <- tryCatch({
        extract(partial, g)
        NULL
    }, error = conditionMessage)
    stopifnot(is.character(error), grepl("incomplete", error))
    cat("Q21/Q29 permanent numerical contracts: PASS\n")
    invisible(TRUE)
}
permanent_tests()

local({
{
    check_axis_format <- function() {
        old <- options(digits = 17L)
        on.exit(options(old), add = TRUE)
        formatter <- getFromNamespace("rs_m2_format_axis", "ridgeShift")
        stopifnot(identical(formatter(c(0, 0.2, 0.4, 0.6)), c("0", "0.2", "0.4", "0.6")), identical(formatter(c(-0.05, 
            0, 0.05)), c("-0.05", "0", "0.05")))
        ticks <- c(-2e-08, -1e-08, 0, 1e-08, 2e-08)
        labels <- formatter(ticks)
        stopifnot(length(labels) == length(ticks), !anyDuplicated(labels), all(nchar(labels) <= 16L))
        options(digits = 7L)
        ordinary <- formatter(c(0, 0.2, 0.4, 0.6))
        options(digits = 17L)
        stopifnot(identical(formatter(c(0, 0.2, 0.4, 0.6)), ordinary))
        invisible(TRUE)
    }
    check_axis_format()
}
})
