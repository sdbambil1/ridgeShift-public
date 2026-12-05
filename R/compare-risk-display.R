print.ridge_risk_comparison <-
function (x, digits = 5L, ...) 
{
    number <- function(value) trimws(format(value, digits = digits))
    percent <- function(value) paste0(number(100 * value), "%")
    rule_names <- c(F = "Minimum MSE", G = "Conservative", minimum_mse = "Minimum MSE", 
        conservative = "Conservative")
    method <- if (is.null(x$method)) "normal" else x$method
    method_label <- switch(method,
      normal = "Normal",
      student_t = "Student-t",
      bootstrap_t = "Bootstrap-t",
      method
    )
    cat("Paired target-risk comparison\n")
    cat("Interval method: ", method_label, " (Bonferroni)\n", sep = "")
    cat("Adaptation: ", percent(x$allocations[2L]), " minus ", 
        percent(x$allocations[1L]), "\n", sep = "")
    cat(percent(x$conf_level), " Bonferroni simultaneous intervals", 
        " across ", x$family_size, " settings.\n", sep = "")
    tab <- x$summary
    for (i in seq_len(nrow(tab))) {
        row <- tab[i, , drop = FALSE]
        rule <- as.character(row$rule)
        label <- unname(rule_names[rule])
        if (is.na(label)) 
            label <- rule
        cat("\n", row$scenario, " | Budget ", row$budget, " | ", 
            label, " | ", row$n_pairs, " pairs\n", sep = "")
        cat("  Selected risk: ", number(row$selected_risk_difference), 
            " [", number(row$simultaneous_lower), ", ", number(row$simultaneous_upper), 
            "]\n", sep = "")
        cat("  Descriptive: oracle risk ", number(row$oracle_risk_difference), 
            "; regret ", number(row$regret_difference), "\n", 
            sep = "")
    }
    cat("\nNegative selected-risk differences favor the higher allocation.\n")
    invisible(x)
}

