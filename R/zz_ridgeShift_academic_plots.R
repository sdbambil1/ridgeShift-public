plot.ridge_shift <- structure(function(x, ...) {
    navy <- "#174A78"
    orange <- "#B65B2A"
    grey <- "#BFC8D0"
    scores <- x$decisions$F$validation_mse
    if (is.null(scores) || is.null(names(scores)) || any(!is.finite(scores))) {
        stop("Candidate validation MSE is unavailable.")
    }
    ids <- names(scores)
    get_choice <- function(rule) {
        z <- x$decisions[[rule]]
        if (is.null(z)) 
            NA_character_
        else z$selected
    }
    f <- get_choice("F")
    g <- get_choice("G")
    cols <- rep(grey, length(scores))
    cols[ids == f] <- navy
    cols[ids == g] <- orange
    if (identical(f, g)) {
        cols[ids == f] <- navy
    }
    rs_m2_draw_candidates(scores, ids, cols, f, g, ...)
    invisible(x)
}, ridgeShift_plot_version = "academic-v3")

attr(plot.ridge_shift, "ridgeShift_plot_version") <- "academic-v3"

plot.ridge_sensitivity <- structure(function(x, ...) {
    navy <- "#174A78"
    orange <- "#B65B2A"
    grey <- "#BFC8D0"
    d <- x$decisions
    required <- c("allocation", "rule", "selected")
    if (!is.data.frame(d) || !all(required %in% names(d))) {
        stop("Allocation decisions are unavailable.")
    }
    ids <- c("A", "B", "C", "D", "E")
    f <- d[d$rule == "F", , drop = FALSE]
    g <- d[d$rule == "G", , drop = FALSE]
    f <- f[order(f$allocation), , drop = FALSE]
    g <- g[order(g$allocation), , drop = FALSE]
    if (!nrow(f) || !nrow(g) || !identical(as.numeric(f$allocation), as.numeric(g$allocation))) {
        stop("F/G allocation grids are incompatible.")
    }
    shares <- 100 * f$allocation
    yf <- match(f$selected, ids)
    yg <- match(g$selected, ids)
    if (anyNA(yf) || anyNA(yg)) {
        stop("Unknown selected strategy.")
    }
    xr <- range(shares)
    if (diff(xr) == 0) {
        xr <- xr + c(-5, 5)
    }
    padding <- max(2, diff(xr) * 0.06)
    risk_data <- rs_m4_risk_data(f, g)
    if (!is.null(risk_data)) {
        rs_m4_draw_risk(risk_data, ...)
        return(invisible(x))
    }
    rs_m2_draw_sensitivity(shares, yf, yg, ids, xr, padding, navy, orange, ...)
    invisible(x)
}, ridgeShift_plot_version = "academic-v3")

attr(plot.ridge_sensitivity, "ridgeShift_plot_version") <- "academic-v3"

plot.ridge_risk_comparison <- structure(function(x, ..., by_scenario = FALSE) {
    if (!is.logical(by_scenario) || length(by_scenario) != 1L || is.na(by_scenario)) {
        stop("'by_scenario' must be TRUE or FALSE.", call. = FALSE)
    }
    d <- x$summary
    required <- c("rule", "selected_risk_difference", "simultaneous_lower", "simultaneous_upper")
    if (!is.data.frame(d) || !nrow(d) || !all(required %in% names(d))) {
        stop("Paired comparison results unavailable.", call. = FALSE)
    }
    estimate <- d$selected_risk_difference
    lower <- d$simultaneous_lower
    upper <- d$simultaneous_upper
    if (any(!is.finite(c(estimate, lower, upper)))) {
        stop("Nonfinite comparison quantities.", call. = FALSE)
    }
    if (any(lower > upper)) {
        stop("Reversed confidence interval bounds.", call. = FALSE)
    }
    interval_method <- if (is.null(x$method)) {
        "normal"
    } else x$method
    if (!identical(interval_method, "bootstrap_t") &&
        any(lower > estimate | estimate > upper)) {
        stop("Point estimates fall outside intervals.", call. = FALSE)
    }
    if (by_scenario && (!"scenario" %in% names(d) || anyNA(d$scenario))) {
        stop("Scenario information is unavailable.", call. = FALSE)
    }
    if (by_scenario) {
        scenario_names <- unique(as.character(d$scenario))
        panels <- lapply(scenario_names, function(s) {
            which(as.character(d$scenario) == s)
        })
    }
    else {
        panels <- list(seq_len(nrow(d)))
    }
    navy <- "#173B68"
    orange <- "#B44924"
    method <- if (is.null(x$method)) {
        "normal"
    }
    else {
        x$method
    }
    method_label <- switch(method, normal = "Normal", student_t = "Student-t", bootstrap_t = "Bootstrap-t", 
        as.character(method))
    allocation_label <- ""
    if (is.numeric(x$allocations) && length(x$allocations) == 2L && all(is.finite(x$allocations))) {
        allocation_label <- sprintf("%g%% minus %g%% adaptation", 100 * x$allocations[2L], 100 * x$allocations[1L])
    }
    coverage <- if (is.numeric(x$conf_level) && length(x$conf_level) == 1L && is.finite(x$conf_level)) {
        sprintf("%g%%", 100 * x$conf_level)
    }
    else {
        ""
    }
    subtitle <- paste(Filter(nzchar, c(allocation_label, paste(coverage, method_label, "simultaneous intervals"))), 
        collapse = " | ")
    for (indices in panels) {
        tab <- d[indices, , drop = FALSE]
        rule <- as.character(tab$rule)
        rule_label <- ifelse(rule %in% c("F", "minimum_mse"), "F", ifelse(rule %in% c("G", "conservative"), 
            "G", rule))
        labels <- rule_label
        if ("scenario" %in% names(tab)) {
            scenarios <- gsub("_", " ", as.character(tab$scenario), fixed = TRUE)
            if (length(unique(scenarios)) > 1L || !by_scenario) {
                labels <- paste(scenarios, rule_label, sep = "  -  ")
            }
        }
        if ("budget" %in% names(tab) && length(unique(tab$budget)) > 1L) {
            labels <- paste0(labels, " (n=", tab$budget, ")")
        }
        n <- nrow(tab)
        positions <- rev(seq_len(n))
        old_par <- graphics::par(no.readonly = TRUE)
        draw_panel <- function() {
            rs_m2_draw_comparison(tab = tab, labels = labels, rule_label = rule_label, positions = positions, 
                subtitle = subtitle, by_scenario = by_scenario, navy = navy, orange = orange, ...)
        }
        draw_panel()
    }
    invisible(x)
}, ridgeShift_plot_version = "academic-v3")

attr(plot.ridge_risk_comparison, "ridgeShift_plot_version") <- "academic-v3"


rs_m4_risk_data <- function (f, g) 
{
    fields <- c("selected_risk", "oracle_risk", "selection_regret")
    present <- fields %in% names(f)
    if (!any(present)) {
        return(NULL)
    }
    if (!all(present) || !all(fields %in% names(g))) {
        stop("Stored population-risk information is incomplete.", call. = FALSE)
    }
    if (!nrow(f) || nrow(f) != nrow(g) || !identical(as.numeric(f$allocation), as.numeric(g$allocation)) || 
        anyDuplicated(f$allocation) || any(!is.finite(f$allocation)) || any(f$allocation <= 0 | f$allocation >= 
        1)) {
        stop("Stored allocation grids are invalid.", call. = FALSE)
    }
    valid <- function(z) {
        is.numeric(z) && is.null(dim(z)) && length(z) == nrow(f) && all(is.finite(z)) && all(z >= 0)
    }
    for (field in fields) {
        if (!valid(f[[field]]) || !valid(g[[field]])) {
            stop("Stored population-risk quantities must be ", "finite and nonnegative.", call. = FALSE)
        }
    }
    if (!identical(as.numeric(f$oracle_risk), as.numeric(g$oracle_risk))) {
        stop("F and G have incompatible stored oracle risks.", call. = FALSE)
    }
    rs_m2_validate_risk_records(f)
    rs_m2_validate_risk_records(g)
    list(allocation = as.numeric(f$allocation), shares = 100 * as.numeric(f$allocation), F_risk = as.numeric(f$selected_risk), 
        G_risk = as.numeric(g$selected_risk), oracle = as.numeric(f$oracle_risk), F_regret = as.numeric(f$selection_regret), 
        G_regret = as.numeric(g$selection_regret))
}

rs_m4_emit <- function (kind, arguments) 
{
    fun <- switch(kind, plot = graphics::plot.default, lines = graphics::lines, points = graphics::points, 
        legend = graphics::legend, axis = graphics::axis, abline = graphics::abline, box = graphics::box, 
        stop("Unknown graphical operation."))
    do.call(fun, arguments)
}

rs_m4_draw_risk <- function (d, ...) 
{
    size <- grDevices::dev.size("in")
    if (any(!is.finite(size)) || size[1L] < 4.5 || size[2L] < 4.5) {
        stop("Enlarge the RStudio Plots pane ", "to display both risk panels.", call. = FALSE)
    }
    old <- graphics::par(c("mfrow", "mfg", "mar", "oma", "mgp", "family", "cex", "mex", "las", "xpd", 
        "cex.axis", "cex.lab"))
    on.exit({
        graphics::par(mfrow = old$mfrow)
        graphics::par(old[setdiff(names(old), c("mfrow", "mfg"))])
        if (prod(old$mfrow) > 1L) {
            graphics::par(mfg = old$mfg)
        }
        graphics::par(new = FALSE)
    }, add = TRUE)
    navy <- "#174A78"
    orange <- "#B65B2A"
    grey <- "#707780"
    graphics::par(mfrow = c(2L, 1L), oma = c(0, 0, 0, 0), mar = c(3.2, 4.4, 2.2, 0.8), family = "serif", 
        mgp = c(2.15, 0.6, 0), las = 1, cex = 0.95, mex = 1)
    graphics::par(new = FALSE)
    shares <- d$shares
    xr <- range(shares)
    span <- diff(xr)
    if (span == 0) 
        span <- 10
    xlim <- xr + c(-0.05, 0.05) * span
    risk <- c(d$F_risk, d$G_risk, d$oracle)
    risk_range <- range(risk)
    risk_span <- diff(risk_range)
    if (risk_span == 0) {
        risk_span <- max(abs(risk_range), 0.01) * 0.1
    }
    risk_limits <- c(max(0, risk_range[1L] - 0.08 * risk_span), risk_range[2L] + 0.12 * risk_span)
    regret_max <- max(d$F_regret, d$G_regret)
    regret_limits <- c(0, if (regret_max > 0) {
        1.12 * regret_max
    } else {
        0.01
    })
    dots <- list(...)
    permitted <- c("cex.axis", "cex.lab", "font.axis", "font.lab", "col.axis", "col.lab")
    if (length(dots)) {
        if (is.null(names(dots)) || any(!names(dots) %in% permitted)) {
            stop("For known-risk plots, additional arguments ", "may adjust axis and label styling only.", 
                call. = FALSE)
        }
    }
    curve <- function(y, colour, line, symbol, cex) {
        rs_m4_emit("lines", list(x = shares, y = y, col = colour, lty = line, lwd = 1.8))
        rs_m4_emit("points", list(x = shares, y = y, col = colour, pch = symbol, cex = cex, lwd = 1.5))
    }
    draw_panel <- function(y, limits, label, first = FALSE) {
        defaults <- list(x = shares, y = y, type = "n", xlim = xlim, ylim = limits, xaxt = "n", xlab = "Adaptation allocation (%)", 
            ylab = label, main = "", cex.axis = 0.82, cex.lab = 0.9, bty = "l")
        if (first) {
            defaults <- utils::modifyList(defaults, dots)
        }
        rs_m4_emit("plot", defaults)
        rs_m4_emit("axis", list(side = 1L, at = shares, labels = format(shares, trim = TRUE, digits = 5L), 
            cex.axis = 0.82))
        if (any(!is.finite(graphics::par("pin"))) || any(graphics::par("pin") <= 0)) {
            stop("Insufficient plotting area.")
        }
    }
    draw_panel(d$F_risk, risk_limits, "Population prediction MSE", first = TRUE)
    curve(d$oracle, grey, 3L, 3L, 1.18)
    curve(d$F_risk, navy, 1L, 16L, 0.75)
    curve(d$G_risk, orange, 2L, 1L, 1.32)
    usr <- graphics::par("usr")
    legend_arguments <- list(x = mean(usr[1:2]), y = usr[4L] + 0.045 * diff(usr[3:4]), legend = c("Policy F", 
        "Policy G", "Candidate-set oracle"), col = c(navy, orange, grey), lty = c(1L, 2L, 3L), pch = c(16L, 
        1L, 3L), lwd = 1.7, horiz = TRUE, bty = "n", xjust = 0.5, yjust = 0, xpd = NA, cex = 0.76)
    measured <- do.call(graphics::legend, c(legend_arguments, list(plot = FALSE)))
    legend_arguments$cex <- legend_arguments$cex * min(1, 0.96 * diff(usr[1:2])/measured$rect$w)
    if (legend_arguments$cex < 0.58) {
        stop("Enlarge the RStudio Plots pane ", "to accommodate the risk legend.")
    }
    rs_m4_emit("legend", legend_arguments)
    draw_panel(d$F_regret, regret_limits, "Selection regret")
    rs_m4_emit("abline", list(h = 0, col = grey, lty = 3L))
    curve(d$F_regret, navy, 1L, 16L, 0.75)
    curve(d$G_regret, orange, 2L, 1L, 1.32)
    invisible(NULL)
}
