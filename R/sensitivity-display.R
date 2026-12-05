ridge_sensitivity_tables <- function(object) {
    strategies <- ridge_strategy_names()
    rules <- c(F = "Minimum MSE", G = "Conservative")
    decisions <- object$decisions
    decisions$rule <- unname(rules[decisions$rule])
    decisions$selected <- unname(strategies[decisions$selected])
    candidates <- object$candidates
    candidates$candidate <- unname(strategies[candidates$candidate])
    list(decisions = decisions, candidates = candidates)
}

print_ridge_sensitivity_decisions <- function(decisions, digits) {
    has_risk <- "selected_risk" %in% names(decisions)
    number <- function(x) trimws(format(x, digits = digits))
    risk <- NULL
    columns <- c("allocation", "adaptation_n", "validation_n", 
        "rule", "selected")
    choices <- decisions[columns]
    names(choices) <- c("Share", "Adapt", "Validate", "Rule", 
        "Strategy")
    choices$Share <- paste0(number(100 * choices$Share), "%")
    if (has_risk) {
        risk <- decisions[c("allocation", "rule", "selected_risk", 
            "oracle_risk", "selection_regret")]
        names(risk) <- c("Share", "Rule", "Selected", "Oracle", 
            "Regret")
        risk$Share <- choices$Share
    }
    table_lines <- function(x) {
        utils::capture.output(print(x, row.names = FALSE, digits = digits), 
            file = NULL)
    }
    table_width <- function(x) {
        values <- lapply(x, function(column) format(column, digits = digits))
        sum(vapply(seq_along(values), function(i) {
            as.integer(max(nchar(c(names(x)[i], values[[i]]), 
                type = "width")))
        }, integer(1))) + ncol(x) + 1L
    }
    width <- getOption("width")
    if (table_width(choices) <= width && (!has_risk || table_width(risk) <= 
        width)) {
        cat(table_lines(choices), sep = "\n")
        if (has_risk) {
            cat("\nExact target risk and selection regret\n\n")
            cat(table_lines(risk), sep = "\n")
        }
    }
    else {
        for (i in seq_len(nrow(choices))) {
            cat(choices$Share[i], " | ", choices$Rule[i], "\n", 
                sep = "")
            cat("  ", choices$Adapt[i], " adapt / ", choices$Validate[i], 
                " validate\n", sep = "")
            cat("  ", choices$Strategy[i], "\n", sep = "")
            if (has_risk) {
                cat("  Selected risk: ", number(risk$Selected[i]), 
                  "\n", "  Oracle risk:   ", number(risk$Oracle[i]), 
                  "\n", "  Regret:        ", number(risk$Regret[i]), 
                  "\n", sep = "")
            }
            cat("\n")
        }
    }
    invisible(NULL)
}

print.ridge_sensitivity <- function(x, digits = 5L, ...) {
    cat("Ridge allocation sensitivity\n\n")
    print_ridge_sensitivity_decisions(ridge_sensitivity_tables(x)$decisions, 
        digits)
    invisible(x)
}

summary.ridge_sensitivity <- function(object, ...) {
    structure(ridge_sensitivity_tables(object), class = "summary.ridge_sensitivity")
}

print.summary.ridge_sensitivity <- function(x, digits = 5L, ...) {
    cat("Decisions by allocation and rule\n\n")
    print_ridge_sensitivity_decisions(x$decisions, digits)
    cat("\nCandidate scores by allocation\n\n")
    print(x$candidates, row.names = FALSE, digits = digits)
    cat("\nValidation rows can differ across allocations.\n")
    invisible(x)
}

