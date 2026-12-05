ridge_strategy_names <-
function () 
{
    c(A = "Retain source model", B = "Recalibrate intercept", 
        C = "Retune source penalty", D = "Fit pooled ridge", 
        E = "Fit target-only ridge")
}

print.ridge_shift <-
function (x, ...) 
{
    strategies <- ridge_strategy_names()
    choices <- vapply(x$decisions, function(d) d$selected, character(1))
    cat("Ridge update\n")
    cat(sprintf("Adaptation: %d rows | Validation: %d rows\n", 
        length(x$adaptation), length(x$validation)))
    cat("Minimum validation MSE: ", strategies[[choices[["F"]]]], 
        "\n", sep = "")
    cat("Conservative selection: ", strategies[[choices[["G"]]]], 
        "\n", sep = "")
    invisible(x)
}

summary.ridge_shift <-
function (object, ...) 
{
    strategies <- ridge_strategy_names()
    mse <- object$decisions$F$validation_mse
    conservative <- object$decisions$G
    candidates <- data.frame(strategy = unname(strategies[names(mse)]), 
        validation_mse = unname(mse), row.names = names(mse))
    candidates$penalty <- unname(
        object$selected_penalties[names(mse)]
    )
    target_risk <- NULL
    if (!is.null(object$risk)) {
        candidates$target_risk <- unname(object$risk$candidate_risk[names(mse)])
        target_risk <- data.frame(rule = names(object$risk$selected_risk), 
            selected_risk = unname(object$risk$selected_risk), 
            oracle_risk = object$risk$oracle_risk, selection_regret = unname(object$risk$selection_regret))
    }
    structure(list(fit = object, candidates = candidates, best_update = unname(strategies[[conservative$best_update]]), 
        mean_improvement = conservative$mean_improvement, standard_error = conservative$standard_error, 
        switched = conservative$selected != "A", target_risk = target_risk), 
        class = "summary.ridge_shift")
}

print.summary.ridge_shift <-
function (x, digits = 5L, ...) 
{
    print(x$fit)
    cat("\nCandidate scores (held-out validation MSE; lower is better)\n")
    print(x$candidates, digits = digits)
    cat("F: minimum MSE; G: conservative one-SE selection.\n")
    cat("\nConservative rule\n")
    cat("Best update: ", x$best_update, "\n", sep = "")
    cat("Mean paired improvement: ", format(x$mean_improvement, 
        digits = digits), "\n", sep = "")
    cat("One-standard-error threshold: ", format(x$standard_error, 
        digits = digits), "\n", sep = "")
    cat("Decision: ", if (x$switched) 
        "Switch to the update"
    else "Retain source model", "\n", sep = "")
    if (!is.null(x$target_risk)) {
        cat("\nExact target risk and selection regret\n")
        print(x$target_risk, row.names = FALSE, digits = digits)
    }
    invisible(x)
}

