plot.ridge_risk_comparison <-
function (x, ..., by_scenario = FALSE) 
{
    stopifnot(is.logical(by_scenario), length(by_scenario) == 
        1L, !is.na(by_scenario))
    tab <- x$summary
    stopifnot(is.data.frame(tab), nrow(tab) > 0L)
    scenario <- as.character(tab$scenario)
    groups <- if (by_scenario) {
        split(seq_len(nrow(tab)), factor(scenario, levels = unique(scenario)))
    }
    else {
        list(seq_len(nrow(tab)))
    }
    limits <- range(0, tab$simultaneous_lower, tab$simultaneous_upper, 
        tab$selected_risk_difference)
    span <- diff(limits)
    limits <- if (span > 0) 
        limits + c(-0.04, 0.08) * span
    else c(-0.01, 0.01)
    shares <- paste0(format(100 * x$allocations, trim = TRUE), 
        "%")
    heading <- paste(shares[2L], "minus", shares[1L], "adaptation")
    coverage <- paste0(format(100 * x$conf_level, trim = TRUE), 
        "%")
    method <- if (is.null(x$method)) "normal" else x$method
    method_label <- switch(method,
      normal = "normal",
      student_t = "Student-t",
      bootstrap_t = "bootstrap-t",
      method
    )
    interval_label <- paste0(coverage, " ", method_label, " simultaneous intervals (",
        x$family_size, " contrasts)")
    size <- graphics::par("fin")
    if (any(size < 1.5)) {
        stop("Enlarge the RStudio Plots pane or click Zoom.")
    }
    previous <- graphics::par(c("mai", "mgp"))
    on.exit(graphics::par(previous), add = TRUE)
    for (rows in groups) {
        d <- tab[rows, , drop = FALSE]
        rules <- as.character(d$rule)
        rules[rules %in% c("F", "minimum_mse")] <- "Minimum MSE"
        rules[rules %in% c("G", "conservative")] <- "Conservative"
        scenarios <- gsub("_", " ", scenario[rows], fixed = TRUE)
        shares_scenario <- length(unique(scenarios)) == 1L
        shares_budget <- length(unique(d$budget)) == 1L
        budget_labels <- paste0("n = ", d$budget)
        if (shares_scenario && shares_budget) {
            labels <- rules
            context <- paste(scenarios[1L], budget_labels[1L], 
                sep = " | ")
        }
        else if (shares_scenario) {
            labels <- paste(budget_labels, rules, sep = " | ")
            context <- scenarios[1L]
        }
        else {
            labels <- paste(scenarios, budget_labels, rules, 
                sep = " | ")
            context <- NULL
        }
        subtitle <- paste(c(context, interval_label), collapse = " | ")
        n <- nrow(d)
        positions <- rev(seq_len(n))
        left <- if (shares_scenario && shares_budget) {
            min(1.55, 0.32 * size[1L])
        }
        else {
            min(3.05, 0.44 * size[1L])
        }
        graphics::par(mai = c(min(0.62, 0.23 * size[2L]), left, 
            min(0.65, 0.25 * size[2L]), min(0.38, 0.09 * size[1L])), 
            mgp = c(1.9, 0.55, 0))
        defaults <- list(x = d$selected_risk_difference, y = positions, 
            type = "n", xlim = limits, ylim = c(0.5, n + 0.5), 
            yaxt = "n", ylab = "", las = 1, main = "", xlab = "Difference in selected target risk", 
            cex.lab = 0.85, cex.axis = 0.85)
        do.call(graphics::plot.default, utils::modifyList(defaults, 
            list(...)))
        fit_text <- function(text, cex, width) {
            measured <- max(graphics::strwidth(text, units = "inches", 
                cex = cex))
            if (measured > 0) 
                cex * min(1, width/measured)
            else cex
        }
        panel <- graphics::par("pin")
        label_cex <- fit_text(labels, min(0.95, 4.5 * panel[2L]/n), 
            left - 0.17)
        color <- ifelse(d$simultaneous_lower > 0 | d$simultaneous_upper < 
            0, "#17548A", "grey45")
        graphics::abline(v = 0, lty = 2, col = "grey65")
        graphics::axis(2L, at = positions, labels = labels, las = 1, 
            cex.axis = label_cex, tick = FALSE, gap.axis = -1)
        graphics::segments(d$simultaneous_lower, positions, d$simultaneous_upper, 
            positions, col = color, lwd = 2)
        graphics::points(d$selected_risk_difference, positions, 
            pch = 16, col = color)
        graphics::mtext(heading, side = 3, line = 1.2, font = 2, 
            cex = fit_text(heading, 0.9, panel[1L]))
        graphics::mtext(subtitle, side = 3, line = 0.15, cex = fit_text(subtitle, 
            0.75, panel[1L]))
    }
    invisible(x)
}

