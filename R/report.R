rs_report <- function (fit = NULL, profile = NULL, comparison = NULL, digits = 5L, display = interactive(), plots = interactive()) 
{
    if (all(vapply(list(fit, profile, comparison), is.null, logical(1)))) {
        stop("Supply at least one ridgeShift result.")
    }
    stopifnot(is.numeric(digits), length(digits) == 1L, is.finite(digits), digits >= 1, digits <= 12)
    strategies <- c(A = "Retain source", B = "Recalibrate intercept", C = "Retune source penalty", D = "Pooled ridge", E = "Target-only ridge")
    rule_names <- c(F = "Minimum MSE (F)", G = "Conservative (G)")
    strategy_name <- function(z) {
        z <- as.character(z)
        ans <- unname(strategies[z])
        ans[is.na(ans)] <- z[is.na(ans)]
        ans
    }
    rule_name <- function(z) {
        z <- as.character(z)
        ans <- unname(rule_names[z])
        ans[is.na(ans)] <- z[is.na(ans)]
        ans
    }
    get_column <- function(tab, name, default = NA_real_) {
        if (name %in% names(tab)) {
            tab[[name]]
        }
        else {
            rep(default, nrow(tab))
        }
    }
    tables <- list()
    if (!is.null(fit)) {
        stopifnot(inherits(fit, "ridge_shift"))
        scores <- fit$decisions$F$validation_mse
        ids <- names(scores)
        choices <- vapply(fit$decisions[c("F", "G")], function(z) z$selected, character(1))
        selected_by <- vapply(ids, function(id) {
            found <- names(choices)[choices == id]
            if (!length(found)) 
                "-"
            else {
                paste(found, collapse = ", ")
            }
        }, character(1))
        penalty <- unname(fit$selected_penalties[ids])
        t1 <- data.frame(Strategy = ids, Description = strategy_name(ids), Validation_MSE = unname(scores), Ridge_Penalty = penalty, Selected_By = unname(selected_by), stringsAsFactors = FALSE)
        if (!is.null(fit$risk)) {
            t1$Exact_Target_Risk <- unname(fit$risk$candidate_risk[ids])
        }
        tables[["1. Candidate performance"]] <- t1
        t2 <- data.frame(Rule = unname(rule_names), Selected = unname(choices[c("F", "G")]), Strategy = strategy_name(choices[c("F", "G")]), Validation_MSE = unname(scores[choices[c("F", "G")]]), stringsAsFactors = FALSE)
        if (!is.null(fit$risk)) {
            t2$Selected_Risk <- unname(fit$risk$selected_risk[c("F", "G")])
            t2$Oracle_Risk <- rep(fit$risk$oracle_risk, 2L)
            t2$Selection_Regret <- unname(fit$risk$selection_regret[c("F", "G")])
        }
        tables[["2. Model selection"]] <- t2
    }
    if (!is.null(profile)) {
        stopifnot(inherits(profile, "ridge_sensitivity"))
        d <- profile$decisions
        stopifnot(is.data.frame(d), all(c("allocation", "adaptation_n", "validation_n", "rule", "selected") %in% names(d)))
        t3 <- data.frame(Allocation = paste0(format(100 * d$allocation, trim = TRUE, digits = 5), "%"), Adaptation_N = d$adaptation_n, Validation_N = d$validation_n, Rule = rule_name(d$rule), Selected = d$selected, Strategy = strategy_name(d$selected), stringsAsFactors = FALSE)
        for (field in c("selected_risk", "oracle_risk", "selection_regret", "risk_difference_vs_retention")) {
            if (field %in% names(d)) {
                t3[[field]] <- d[[field]]
            }
        }
        tables[["3. Allocation decisions"]] <- t3
        d <- profile$candidates
        stopifnot(is.data.frame(d), all(c("allocation", "candidate", "validation_mse", "penalty") %in% names(d)))
        t4 <- data.frame(Allocation = paste0(format(100 * d$allocation, trim = TRUE, digits = 5), "%"), Candidate = d$candidate, Strategy = strategy_name(d$candidate), Validation_MSE = d$validation_mse, Ridge_Penalty = d$penalty, stringsAsFactors = FALSE)
        if ("target_risk" %in% names(d)) {
            t4$Exact_Target_Risk <- d$target_risk
        }
        tables[["4. Allocation candidate performance"]] <- t4
    }
    if (!is.null(comparison)) {
        stopifnot(inherits(comparison, "ridge_risk_comparison"))
        d <- comparison$summary
        required <- c("scenario", "budget", "rule", "n_pairs", "selected_risk_difference", "selected_risk_mcse", "simultaneous_lower", "simultaneous_upper", "oracle_risk_difference", "regret_difference")
        stopifnot(is.data.frame(d), all(required %in% names(d)))
        method <- if (is.null(comparison$method)) {
            "normal"
        }
        else {
            comparison$method
        }
        t5 <- data.frame(Scenario = d$scenario, Budget = d$budget, Rule = rule_name(d$rule), Replications = d$n_pairs, Risk_Difference = d$selected_risk_difference, MCSE = d$selected_risk_mcse, CI_Lower = d$simultaneous_lower, CI_Upper = d$simultaneous_upper, Oracle_Difference = d$oracle_risk_difference, Regret_Difference = d$regret_difference, Method = rep(method, nrow(d)), stringsAsFactors = FALSE)
        tables[["5. Paired risk comparison"]] <- t5
    }
    cat("\n")
    cat(paste(rep("=", 64), collapse = ""), "\n")
    cat("ridgeShift -- CONSOLIDATED STATISTICAL RESULTS\n")
    cat(paste(rep("=", 64), collapse = ""), "\n")
    for (name in names(tables)) {
        cat("\n", name, "\n", sep = "")
        cat(paste(rep("-", 50), collapse = ""), "\n")
        tab <- tables[[name]]
        view <- tab
        number_columns <- vapply(view, is.numeric, logical(1))
        view[number_columns] <- lapply(view[number_columns], function(z) round(z, digits))
        print(view, row.names = FALSE, digits = digits, max = .Machine$integer.max)
    }
    escape_html <- function(z) {
        z <- as.character(z)
        z[is.na(z)] <- ""
        z <- gsub("&", "&amp;", z, fixed = TRUE)
        z <- gsub("<", "&lt;", z, fixed = TRUE)
        z <- gsub(">", "&gt;", z, fixed = TRUE)
        z <- gsub("\"", "&quot;", z, fixed = TRUE)
        z
    }
    make_table <- function(tab) {
        shown <- tab
        for (j in seq_along(shown)) {
            if (is.numeric(shown[[j]])) {
                shown[[j]] <- ifelse(is.na(shown[[j]]), "", formatC(shown[[j]], format = "fg", digits = digits + 1L))
            }
        }
        header <- paste0("<th>", escape_html(names(shown)), "</th>", collapse = "")
        rows <- vapply(seq_len(nrow(shown)), function(i) {
            cells <- paste0("<td>", escape_html(unlist(shown[i, , drop = FALSE], use.names = FALSE)), "</td>", collapse = "")
            paste0("<tr>", cells, "</tr>")
        }, character(1))
        paste0("<div class='scroll'><table><thead><tr>", header, "</tr></thead><tbody>", paste(rows, collapse = "\n"), "</tbody></table></div>")
    }
    if (isTRUE(display)) {
        sections <- unlist(lapply(names(tables), function(name) {
            c(paste0("<h2>", escape_html(name), "</h2>"), make_table(tables[[name]]))
        }), use.names = FALSE)
        html <- c("<!DOCTYPE html>", "<html><head><meta charset='UTF-8'>", "<title>ridgeShift Results</title>", "<style>", "body{font-family:Georgia,serif;margin:22px;color:#253247}", "h1{font-size:23px;margin-bottom:4px}", ".subtitle{color:#677689;margin-bottom:18px}", "h2{font-size:16px;margin-top:26px;margin-bottom:10px;", "border-bottom:1px solid #ccd4dc;padding-bottom:7px}", ".scroll{overflow-x:auto;border:1px solid #d8dfe7}", "table{border-collapse:collapse;width:100%;", "font-size:12px;white-space:nowrap}", 
            "th{background:#173b61;color:white;text-align:left;", "padding:10px;position:sticky;top:0}", "td{padding:8px 10px;border-bottom:1px solid #e3e8ef}", "tr:nth-child(even){background:#f5f7fa}", "tr:hover{background:#e9f0f8}", ".note{font-size:12px;color:#687786;margin-top:24px}", "</style></head><body>", "<h1>ridgeShift -- Statistical Results</h1>", paste0(paste0("<div class='subtitle'>Version ", as.character(base::getNamespaceVersion("ridgeShift")), " | "), length(tables), " statistical tables | Existing analysis results</div>"), sections, "<p class='note'>", 
            "Validation MSE and exact target risk are distinct quantities.", "Exact risk requires known target-population parameters.", "Paired intervals refer to the stated simultaneous family.", "</p>", "</body></html>")
        page <- tempfile("ridgeShift_report_", fileext = ".html")
        writeLines(html, page, useBytes = TRUE)
        in_rstudio <- (is.function(getOption("viewer")) && isTRUE(tryCatch(is.function(getOption("viewer")), error = function(e) FALSE)))
        if (in_rstudio) {
            tryCatch(getOption("viewer")(normalizePath(page, mustWork = TRUE)), error = function(e) {
                utils::browseURL(page)
            })
        }
        else {
            utils::browseURL(page)
        }
    }
    if (isTRUE(plots)) {
        blue <- "#17548A"
        orange <- "#B65324"
        plot_one <- function(fun, title) {
            tryCatch({
                fun()
                cat("\nDisplayed plot:", title, "\n")
            }, error = function(e) {
                warning(title, ": ", conditionMessage(e), call. = FALSE)
            })
        }
        if (!is.null(fit)) {
            plot_one(function() {
                t <- tables[["1. Candidate performance"]]
                old <- graphics::par(no.readonly = TRUE)
                on.exit(graphics::par(old), add = TRUE)
                graphics::par(mar = c(3.5, 5, 2.8, 1.2), mgp = c(2, 0.6, 0), family = "serif", las = 1)
                values <- t$Validation_MSE
                ids <- t$Strategy
                selected <- t$Selected_By
                colors <- ifelse(grepl("F", selected), blue, ifelse(grepl("G", selected), orange, "#C4CBD2"))
                limit <- max(values) * 1.35
                if (limit <= 0) 
                  limit <- 1
                y <- graphics::barplot(rev(values), names.arg = rev(t$Strategy), horiz = TRUE, col = rev(colors), border = NA, xlim = c(0, limit), cex.names = 0.7, cex.axis = 0.8, xlab = "Validation MSE", main = "Candidate performance")
                graphics::text(rev(values) + 0.02 * max(values), y, sprintf("%.4f", rev(values)), adj = 0, cex = 0.75)
            }, "Candidate validation MSE")
        }
        if (!is.null(profile)) {
            plot_one(function() {
                d <- profile$decisions
                f <- d[d$rule == "F", , drop = FALSE]
                g <- d[d$rule == "G", , drop = FALSE]
                f <- f[order(f$allocation), , drop = FALSE]
                g <- g[order(g$allocation), , drop = FALSE]
                stopifnot(nrow(f) == nrow(g), identical(f$allocation, g$allocation))
                ids <- c("A", "B", "C", "D", "E")
                shares <- 100 * f$allocation
                yf <- match(f$selected, ids)
                yg <- match(g$selected, ids)
                old <- graphics::par(no.readonly = TRUE)
                on.exit(graphics::par(old), add = TRUE)
                graphics::par(mar = c(3.6, 3.5, 2.8, 1), mgp = c(2, 0.6, 0), family = "serif")
                xr <- range(shares)
                if (diff(xr) == 0) {
                  xr <- xr + c(-5, 5)
                }
                graphics::plot(shares, yf, type = "n", xlim = xr + c(-3, 3), ylim = c(0.5, 5.5), xlab = "Adaptation share (%)", ylab = "Selected strategy", yaxt = "n", main = "Allocation sensitivity")
                graphics::axis(2, at = 1:5, labels = ids)
                graphics::abline(h = 1:5, col = "#E5E9EF", lty = 3)
                graphics::points(shares, yg, pch = 1, cex = 1.5, lwd = 2, col = orange)
                graphics::points(shares, yf, pch = 16, cex = 0.85, col = blue)
                graphics::legend("top", legend = c("F: Minimum MSE", "G: Conservative"), pch = c(16, 1), col = c(blue, orange), horiz = TRUE, bty = "n", cex = 0.65)
            }, "Allocation sensitivity")
        }
        if (!is.null(comparison)) {
            plot_one(function() {
                d <- comparison$summary
                n <- nrow(d)
                y <- rev(seq_len(n))
                lower <- d$simultaneous_lower
                upper <- d$simultaneous_upper
                est <- d$selected_risk_difference
                bounds <- range(0, lower, upper)
                span <- diff(bounds)
                if (span <= 0) 
                  span <- 0.01
                colors <- ifelse(d$rule %in% c("F", "minimum_mse"), blue, orange)
                labels <- ifelse(d$rule %in% c("F", "minimum_mse"), "Minimum MSE (F)", "Conservative (G)")
                if (length(unique(d$scenario)) > 1L || length(unique(d$budget)) > 1L) {
                  labels <- paste(d$scenario, d$budget, labels, sep = " | ")
                }
                old <- graphics::par(no.readonly = TRUE)
                on.exit(graphics::par(old), add = TRUE)
                graphics::par(mar = c(3.6, 4.7, 2.8, 1), mgp = c(2, 0.6, 0), family = "serif", las = 1)
                graphics::plot(NA_real_, NA_real_, xlim = c(bounds[1] - 0.1 * span, bounds[2] + 0.95 * span), ylim = c(0.4, n + 0.6), xlab = "Difference in selected target risk", ylab = "", yaxt = "n", main = "Paired risk comparison", bty = "l")
                graphics::axis(2, at = y, labels = labels, las = 1, tick = FALSE, cex.axis = 0.7)
                graphics::abline(v = 0, lty = 2, col = "#888888")
                graphics::segments(lower, y, upper, y, col = colors, lwd = 2.7)
                graphics::points(est, y, pch = ifelse(d$rule %in% c("G", "conservative"), 17, 16), col = colors, cex = 1.15)
                graphics::text(bounds[2] + 0.1 * span, y, labels = sprintf("%.4f [%.4f, %.4f]", est, lower, upper), adj = 0, col = colors, cex = 0.66)
            }, "Paired risk comparison")
        }
    }
    invisible(tables)
}

# RIDGESHIFT INTERPRETED REPORTING INTERFACE
rs_report_interpret <-
function (tables, digits = 5L) 
{
    fmt <- function(x) {
        formatC(x, format = "f", digits = digits)
    }
    interpretations <- list()
    key <- "1. Candidate performance"
    if (key %in% names(tables)) {
        d <- tables[[key]]
        valid <- which(is.finite(d$Validation_MSE))
        if (length(valid)) {
            best_value <- min(d$Validation_MSE[valid])
            best <- valid[d$Validation_MSE[valid] == best_value]
            best_names <- paste(d$Strategy[best], collapse = ", ")
            interpretations[[key]] <- paste0("Strategy ", best_names, if (length(best) > 1L) " share the exact minimum held-out validation MSE (" else " has the lowest held-out validation MSE (", fmt(best_value), "). ", "The reported ridge penalties describe the ", "regularization selected for each candidate. ", "These values assess validation performance ", "within this fitted split; they are not ", "exact target-population risks.")
        }
    }
    key <- "2. Model selection"
    if (key %in% names(tables)) {
        d <- tables[[key]]
        f <- d[grepl("Minimum MSE", d$Rule, fixed = TRUE), , drop = FALSE]
        g <- d[grepl("Conservative", d$Rule, fixed = TRUE), , drop = FALSE]
        if (nrow(f) == 1L && nrow(g) == 1L) {
            if (identical(as.character(f$Selected), as.character(g$Selected))) {
                interpretation <- paste0("Both selection rules choose Strategy ", f$Selected, " (", f$Strategy, "). ", "The minimum-MSE and conservative rules ", "agree for this fitted split.")
            }
            else {
                interpretation <- paste0("Rule F chooses Strategy ", f$Selected, " (", f$Strategy, "), with validation MSE ", fmt(f$Validation_MSE), ". ", "Rule G chooses Strategy ", g$Selected, " (", g$Strategy, "), with validation MSE ", fmt(g$Validation_MSE), ". ", "Rule F minimizes the observed validation ", "criterion, whereas Rule G applies the ", "package's conservative selection rule. ", "Their disagreement does not, by itself, ", "establish a statistically significant ", "difference in target risk.")
            }
            interpretations[[key]] <- interpretation
        }
    }
    key <- "3. Allocation decisions"
    if (key %in% names(tables)) {
        d <- tables[[key]]
        allocations <- unique(d$Allocation)
        summaries <- character()
        for (a in allocations) {
            z <- d[d$Allocation == a, , drop = FALSE]
            choices <- unique(as.character(z$Selected))
            if (length(choices) == 1L) {
                summaries <- c(summaries, paste0("At ", a, ", both rules select Strategy ", choices, "."))
            }
            else {
                summaries <- c(summaries, paste0("At ", a, ", the selection rules choose ", paste(paste0(z$Rule, ": Strategy ", z$Selected), collapse = "; "), "."))
            }
        }
        interpretations[[key]] <- paste(paste(summaries, collapse = " "), paste("These results describe how the selected", "strategy changes with the adaptation-validation", "allocation in this example.", "They do not establish an optimal allocation."))
    }
    key <- "4. Allocation candidate performance"
    if (key %in% names(tables)) {
        d <- tables[[key]]
        allocations <- unique(d$Allocation)
        summaries <- character()
        for (a in allocations) {
            z <- d[d$Allocation == a & is.finite(d$Validation_MSE), , drop = FALSE]
            if (!nrow(z)) 
                next
            minimum <- min(z$Validation_MSE)
            winners <- z[z$Validation_MSE == minimum, , drop = FALSE]
            summaries <- c(summaries, paste0("At ", a, ", Strategy ", paste(winners$Candidate, collapse = ", "), if (nrow(winners) > 1L) " share the exact minimum validation MSE (" else " has the lowest validation MSE (", fmt(minimum), ")."))
        }
        interpretations[[key]] <- paste(paste(summaries, collapse = " "), paste("Each comparison is made among candidates", "evaluated at the same allocation.", "Validation losses across different allocations", "should not automatically be interpreted as", "comparable estimates of population risk."))
    }
    key <- "5. Paired risk comparison"
    if (key %in% names(tables)) {
        d <- tables[[key]]
        statements <- character()
        for (i in seq_len(nrow(d))) {
            z <- d[i, , drop = FALSE]
            includes_zero <- (z$CI_Lower <= 0 && z$CI_Upper >= 0)
            interval_text <- paste0("[", fmt(z$CI_Lower), ", ", fmt(z$CI_Upper), "]")
            if (includes_zero) {
                conclusion <- paste("The simultaneous confidence interval", "includes zero, so this comparison does", "not establish a nonzero selected-risk", "difference.")
            }
            else {
                conclusion <- paste("The simultaneous confidence interval", "excludes zero, providing evidence of a", "nonzero selected-risk difference under", "the stated inferential procedure.")
            }
            statements <- c(statements, paste0(z$Rule, ": estimated risk difference = ", fmt(z$Risk_Difference), ", simultaneous interval = ", interval_text, ". ", conclusion))
        }
        replication_note <- ""
        if ("Replications" %in% names(d)) {
            n <- unique(d$Replications)
            if (length(n) == 1L && is.finite(n)) {
                replication_note <- paste0(" The comparison uses ", n, " paired replications.")
                if (n < 30L) {
                  replication_note <- paste0(replication_note, " With relatively few replications,", " interval precision may be limited.")
                }
            }
        }
        interpretations[[key]] <- paste0(paste(statements, collapse = " "), replication_note, " Oracle-risk and regret differences are ", "reported separately because they measure ", "different components of performance.")
    }
    interpretations
}

rs_report_base <- rs_report

#' @noMd
#' @title Consolidated Ridge Updating Results
#' @description Consolidate ridge updating, model selection, allocation
#' sensitivity and paired risk comparison into compact
#' tables with optional graphics.
#' @param fit Optional fitted \code{rs_update()} result.
#' @param profile Optional \code{rs_sensitivity()} result.
#' @param comparison Optional \code{rs_compare_risk()} result.
#' @param digits Displayed numerical precision.
#' @param display Display the tables in an HTML viewer.
#' @param plots Display graphs on the active R graphics device.
#' @details No statistical quantities are recomputed.
#' The supplied objects are summarized as they stand.
#' Validation MSE differs from exact population risk.
#' Plots use the active R graphics device.
#' No PDF or other result export is performed.
#' @returns A named list of data frames, returned invisibly.
#' @usage rs_report(fit = NULL, profile = NULL, comparison = NULL,
#'           digits = 5L, display = interactive(),
#'           plots = interactive())
#' @rawRd \section{Statistical interpretation}{
#' Each available results table is followed by a
#' short interpretation derived from its numerical
#' values. Interpretations distinguish validation
#' performance from exact population risk.
#'
#' For paired comparisons, the report identifies
#' whether simultaneous intervals include zero.
#' It does not interpret a single split as evidence
#' of an optimal allocation.
#' }
#' @rawRd \section{Legacy predictor identities}{
#' When fitted coefficient identities are available,
#' ambiguous legacy predictor names produce an
#' informative error. Existing valid fitted objects
#' retain their original result structures.
#' No silent predictor-name repair is performed.
#' }
#' @examples set.seed(2001)
#' x <- matrix(rnorm(100), ncol = 2)
#' y <- x[, 1] - x[, 2] + rnorm(50)
#' fit <- rs_update(x, y, x, y + 0.3)
#' tables <- rs_report(fit, display = FALSE, plots = FALSE)

#'
#' @section Report version:
#' Displayed report subtitles identify the version of the
#' loaded ridgeShift namespace. Version information is
#' retrieved dynamically from package metadata.
#' The report continues to summarize the supplied analysis
#' objects without changing their statistical results.
rs_report <- function (fit = NULL, profile = NULL, comparison = NULL, digits = 5L, display = interactive(), plots = interactive()) 
{
    rs_m3_check_result_identities(fit, profile)
    invisible(utils::capture.output({
        tables <- rs_report_base(fit = fit, profile = profile, comparison = comparison, digits = digits, 
            display = FALSE, plots = FALSE)
    }))
    interpretation_tables <- tables
    if (!is.null(profile)) {
        for (entry in c("3. Allocation decisions", "4. Allocation candidate performance")) {
            raw <- if (entry == "3. Allocation decisions") {
                profile$decisions$allocation
            } else profile$candidates$allocation
            tab <- interpretation_tables[[entry]]
            if (!is.null(tab) && length(raw) == nrow(tab)) {
                mapping <- unique(data.frame(
                    raw = raw, label = tab$Allocation))
                if (anyDuplicated(mapping$label)) {
                    tab$Allocation <- paste0("allocation ", sprintf("%.17g", raw))
                    interpretation_tables[[entry]] <- tab
                }
            }
        }
    }
    interpretations <- rs_report_interpret(interpretation_tables, digits = digits)
    cat("\n")
    cat(paste(rep("=", 64), collapse = ""), "\n")
    cat("ridgeShift - STATISTICAL RESULTS AND INTERPRETATION\n")
    cat(paste(rep("=", 64), collapse = ""), "\n")
    for (name in names(tables)) {
        cat("\n", name, "\n", sep = "")
        cat(paste(rep("-", 52), collapse = ""), "\n")
        tab <- tables[[name]]
        shown <- tab
        numeric_columns <- vapply(shown, is.numeric, logical(1))
        shown[numeric_columns] <- lapply(shown[numeric_columns], function(z) round(z, digits))
        print(shown, row.names = FALSE)
        if (name %in% names(interpretations)) {
            cat("\nInterpretation:\n")
            cat(paste(strwrap(interpretations[[name]], width = 85L), collapse = "\n"), "\n")
        }
    }
    escape_html <- function(x) {
        x <- as.character(x)
        x[is.na(x)] <- ""
        x <- gsub("&", "&amp;", x, fixed = TRUE)
        x <- gsub("<", "&lt;", x, fixed = TRUE)
        x <- gsub(">", "&gt;", x, fixed = TRUE)
        x <- gsub("\"", "&quot;", x, fixed = TRUE)
        x
    }
    make_table <- function(tab) {
        shown <- tab
        for (j in seq_along(shown)) {
            if (is.numeric(shown[[j]])) {
                shown[[j]] <- ifelse(is.na(shown[[j]]), "", formatC(shown[[j]], format = "fg", digits = digits + 
                  1L))
            }
        }
        header <- paste0("<th>", escape_html(names(shown)), "</th>", collapse = "")
        rows <- vapply(seq_len(nrow(shown)), function(i) {
            values <- unlist(shown[i, , drop = FALSE], use.names = FALSE)
            cells <- paste0("<td>", escape_html(values), "</td>", collapse = "")
            paste0("<tr>", cells, "</tr>")
        }, character(1))
        paste0("<div class='scroll'><table>", "<thead><tr>", header, "</tr></thead>", "<tbody>", paste(rows, 
            collapse = "\n"), "</tbody></table></div>")
    }
    if (isTRUE(display)) {
        sections <- unlist(lapply(names(tables), function(name) {
            interpretation <- if (name %in% names(interpretations)) {
                interpretations[[name]]
            }
            else {
                "No automatic interpretation available."
            }
            c(paste0("<h2>", escape_html(name), "</h2>"), make_table(tables[[name]]), paste0("<p class='interpretation'><strong>", 
                "Interpretation. ", "</strong>", escape_html(interpretation), "</p>"))
        }), use.names = FALSE)
        html <- c("<!DOCTYPE html>", "<html lang='en'>", "<head>", "<meta charset='UTF-8'>", "<title>ridgeShift Statistical Report</title>", 
            "<style>", "body{font-family:Georgia,serif;", "margin:24px;color:#243247;background:white}", 
            "h1{font-size:23px;margin-bottom:5px}", ".subtitle{color:#667789;margin-bottom:20px}", "h2{font-size:17px;margin-top:28px;", 
            "border-bottom:1px solid #cdd6df;", "padding-bottom:7px}", ".scroll{overflow-x:auto;", "border:1px solid #d9e0e7}", 
            "table{border-collapse:collapse;width:100%;", "font-size:12px;white-space:nowrap}", "th{background:#173b61;color:white;", 
            "text-align:left;padding:10px}", "td{padding:9px 10px;", "border-bottom:1px solid #e3e8ee}", 
            "tr:nth-child(even){background:#f5f7fa}", "tr:hover{background:#eaf0f8}", ".interpretation{font-size:13px;", 
            "line-height:1.65;margin:13px 0 24px;", "max-width:1000px;color:#344254}", ".note{font-size:12px;color:#687786;", 
            "margin-top:25px}", "</style>", "</head><body>", "<h1>ridgeShift - Statistical Results</h1>", 
            paste0(paste0("<div class='subtitle'>Version ", as.character(base::getNamespaceVersion("ridgeShift")), 
                " | "), length(tables), " tables | Automatic statistical interpretation</div>"), sections, 
            "<p class='note'>", "All interpretations are based on the supplied ", "statistical results. Validation performance, ", 
            "exact risk and statistical inference are ", "distinguished throughout.", "</p>", "</body></html>")
        page <- tempfile("ridgeShift_interpreted_", fileext = ".html")
        writeLines(html, page, useBytes = TRUE)
        viewer <- getOption("viewer")
        if (is.function(viewer)) {
            viewer(normalizePath(page, mustWork = TRUE))
        }
        else {
            utils::browseURL(page)
        }
    }
    if (isTRUE(plots)) {
        figures <- list(`Candidate performance` = fit, `Allocation sensitivity` = profile, `Paired risk comparison` = comparison)
        for (name in names(figures)) {
            object <- figures[[name]]
            if (is.null(object)) 
                next
            tryCatch({
                plot(object)
            }, error = function(e) {
                warning("Could not display ", name, ": ", conditionMessage(e), call. = FALSE)
            })
        }
    }
    invisible(tables)
}
