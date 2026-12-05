rs_select_candidate <-
function (losses, rule = c("minimum_mse", "conservative")) 
{
    rule <- match.arg(rule)
    candidates <- c("A", "B", "C", "D", "E")
    if (!is.matrix(losses) || !is.numeric(losses) || !identical(colnames(losses), 
        candidates) || nrow(losses) < 2L || any(!is.finite(losses)) || 
        any(losses < 0)) {
        stop("Supply at least two rows of finite squared losses in columns A-E.")
    }
    mse <- colMeans(losses)
    best_update <- candidates[-1L][which.min(mse[-1L])]
    improvement <- losses[, "A"] - losses[, best_update]
    mean_improvement <- mean(improvement)
    standard_error <- stats::sd(improvement)/sqrt(nrow(losses))
    selected <- if (rule == "minimum_mse") {
        candidates[which.min(mse)]
    }
    else if (mean_improvement > standard_error) {
        best_update
    }
    else {
        "A"
    }
    list(selected = selected, rule = rule, validation_mse = mse, 
        best_update = best_update, mean_improvement = mean_improvement, 
        standard_error = standard_error)
}

