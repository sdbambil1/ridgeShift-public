plot.ridge_stability <- function (x, type = c("improvement", "frequency", "transition", "switching", "agreement", "regret"), 
    comparison = 1L, allocation = NULL, ...) 
{
    type <- match.arg(type)
    if (Sys.getenv("RSTUDIO") != "1") {
        stop("D1 plots require an RStudio session.")
    }
    if (grDevices::dev.cur() != 1L && names(grDevices::dev.cur()) != "RStudioGD") {
        stop("Select the RStudio Plots device first.")
    }
    if (grDevices::dev.cur() == 1L) {
        graphics::plot.new()
        if (names(grDevices::dev.cur()) != "RStudioGD") {
            stop("RStudio Plots device is unavailable.")
        }
    }
    old <- graphics::par(no.readonly = TRUE)
    on.exit(graphics::par(old), add = TRUE)
    if (type == "improvement") {
        z <- x$candidates
        if (is.null(z)) {
            stop("Candidate validation diagnostics unavailable.")
        }
        if ("allocation" %in% names(z)) {
            if (is.null(allocation)) {
                stop("Specify one allocation.")
            }
            z <- z[z$allocation == allocation, , drop = FALSE]
        }
        z <- z[is.finite(z$absolute_improvement), , drop = FALSE]
        if (!nrow(z)) {
            stop("No available improvement values.")
        }
        limits <- range(c(0, z$absolute_improvement, x$thresholds$absolute), finite = TRUE)
        if (diff(limits) == 0) {
            limits <- limits + c(-1, 1)
        }
        # Reserve both axis margins independently of the preceding plot.
        graphics::par(mar = c(5.8, 5.8, 2, 1), mgp = c(3.4, .7, 0),
            las = 1, cex.axis = .82, cex.lab = .88)
        rs_m2_dimensions()
        rs_m2_plot_space()

        graphics::barplot(z$absolute_improvement, names.arg = z$candidate, col = "#526D87", border = NA,
            ylim = limits, xlab = "", ylab = "Validation MSE improvement", ...)

        # Position the horizontal axis title in physical device coordinates.
        # Its measured text box must be contained within the figure and
        # separated from the candidate labels.
        x_title <- "Updating strategy"
        b <- rs_m2_bounds()
        fig <- graphics::par("fig")
        dev <- grDevices::dev.size("in")

        x_cex <- rs_m2_fit_text(
            x_title, .88, graphics::par("pin")[1L] - .10,
            minimum = .60
        )

        x_height <- rs_m2_height(x_title, x_cex)
        x_width <- rs_m2_width(x_title, x_cex)

        x_center <- mean(b[c("left", "right")])
        fig_bottom <- fig[3L] * dev[2L]
        fig_left <- fig[1L] * dev[1L]
        fig_right <- fig[2L] * dev[1L]

        y_center <- fig_bottom + .14 + x_height / 2

        line_inches <- graphics::par("csi") * graphics::par("mex")

        candidate_height <- max(
            rs_m2_height(z$candidate, graphics::par("cex.axis"))
        )

        axis_reserve <- (
            abs(graphics::par("mgp")[2L]) + 1.6
        ) * line_inches + candidate_height

        rs_m2_geometry(
            "improvement x-title lower boundary",
            fig_bottom + .08,
            y_center - x_height / 2
        )

        rs_m2_geometry(
            "improvement x-title and candidate-label separation",
            y_center + x_height / 2 + .06,
            b["bottom"] - axis_reserve
        )

        rs_m2_geometry(
            "improvement x-title left boundary",
            fig_left + .04,
            x_center - x_width / 2
        )

        rs_m2_geometry(
            "improvement x-title right boundary",
            x_center + x_width / 2,
            fig_right - .04
        )

        rs_m2_inch_text(
            x_center, y_center, x_title, cex = x_cex
        )
        graphics::abline(h = 0)
        if (!is.null(x$thresholds$absolute)) {
            graphics::abline(h = x$thresholds$absolute, lty = 2, col = "#9A633D")
        }
    }
    else if (type == "frequency") {
        z <- x$frequencies
        if (is.null(z) || !nrow(z)) {
            stop("Replication frequencies unavailable.")
        }
        group <- interaction(z$design_id, z$configuration_id, z$rule, drop = TRUE)
        matrix <- tapply(z$proportion, list(z$candidate, group), identity)
        graphics::barplot(matrix, beside = TRUE, ylim = c(0, 1), col = grDevices::gray.colors(5L, 0.25, 
            0.8), border = NA, legend.text = rownames(matrix), ylab = "Empirical selection proportion", 
            ...)
    }
    else if (type == "switching") {
        if (!length(x$comparisons)) {
            stop("Paired comparisons unavailable.")
        }
        values <- vapply(x$comparisons, function(z) z$transition$switching_proportion, numeric(1L))
        if (!any(is.finite(values))) {
            stop("No valid paired comparisons.")
        }
        graphics::barplot(values, names.arg = seq_along(values), ylim = c(0, 1), col = "#526D87", border = NA, 
            xlab = "Declared comparison", ylab = "Switching proportion", ...)
    }
    else {
        if (length(comparison) != 1L || !is.numeric(comparison) || !is.finite(comparison) || comparison != 
            floor(comparison) || comparison < 1L || comparison > length(x$comparisons)) {
            stop("Invalid comparison index.")
        }
        z <- x$comparisons[[comparison]]
        if (type == "transition") {
            m <- z$transition$joint
            if (!any(is.finite(m))) {
                stop("No eligible matched pairs.")
            }
            graphics::image(1:5, 1:5, m, axes = FALSE, xlab = "From strategy", ylab = "To strategy", 
                col = grDevices::gray.colors(20L, 0.95, 0.2), zlim = c(0, 1), ...)
            graphics::axis(1, 1:5, LETTERS[1:5])
            graphics::axis(2, 1:5, LETTERS[1:5])
            for (i in 1:5) {
                for (j in 1:5) {
                  graphics::text(i, j, sprintf("%.2f", m[i, j]), col = if (m[i, j] > 0.5) {
                    "white"
                  }
                  else "black")
                }
            }
        }
        else if (type == "agreement") {
            a <- z$FG_agreement
            if (is.null(a) || !any(is.finite(a$proportion))) {
                stop("F/G comparison unavailable.")
            }
            graphics::barplot(a$proportion, names.arg = seq_len(nrow(a)), ylim = c(0, 1), col = "#526D87", 
                border = NA, ylab = "F/G agreement category proportion", ...)
            graphics::legend("topright", legend = paste(seq_len(nrow(a)), a$category), bty = "n", cex = 0.7)
        }
        else if (type == "regret") {
            r <- z$risk
            valid <- is.finite(r$regret_from) & is.finite(r$regret_to)
            if (!any(valid)) {
                stop("Comparable oracle regret unavailable.")
            }
            graphics::plot(r$regret_from[valid], r$regret_to[valid], pch = ifelse(r$switched[valid], 
                19, 1), col = "#526D87", xlab = "Oracle regret: from configuration", ylab = "Oracle regret: to configuration", 
                ...)
            graphics::abline(0, 1, lty = 2)
            graphics::legend("topleft", c("Unchanged", "Switched"), pch = c(1, 19), bty = "n")
        }
    }
    invisible(x)
}

print.ridge_stability <- function (x, ...) 
{
    cat("ridgeShift decision stability\n")
    cat("Input mode:", x$mode, "\n\n")
    if (!is.null(x$decisions)) {
        print(x$decisions, row.names = FALSE)
    }
    if (!is.null(x$candidates)) {
        cat("\nCandidate validation diagnostics\n")
        print(x$candidates, row.names = FALSE)
    }
    if (!is.null(x$frequencies)) {
        cat("\nEmpirical selection frequencies\n")
        print(x$frequencies, row.names = FALSE)
    }
    if (length(x$comparisons)) {
        for (i in seq_along(x$comparisons)) {
            z <- x$comparisons[[i]]
            cat("\nComparison", i, "\n")
            cat("Matched:", z$transition$matched, "\n")
            cat("Switching:", z$transition$switching, "\n")
            cat("Switching proportion:", z$transition$switching_proportion, "\n")
            print(z$transition$counts)
        }
    }
    cat("\nInterpretation: descriptive, not inferential.\n")
    invisible(x)
}

rs_d1_agreement <- function (f, g) 
{
    if (is.na(f) || is.na(g)) {
        return("missing")
    }
    if (f == "A" && g == "A") {
        return("both_retain")
    }
    if (f == g) {
        return("same_update")
    }
    if (f != "A" && g == "A") {
        return("F_updates_G_retains")
    }
    if (f == "A" && g != "A") {
        return("F_retains_G_updates")
    }
    "different_updates"
}

rs_d1_candidates <- function (mse, near_tie = NULL, materiality = NULL, relative_materiality = NULL) 
{
    strategies <- rs_d1_strategies()
    if (!is.numeric(mse) || !is.null(dim(mse)) || is.null(names(mse)) || anyDuplicated(names(mse)) || !all(names(mse) %in% 
        strategies)) {
        stop("Invalid named candidate MSE vector.")
    }
    if (any(is.nan(mse)) || any(is.infinite(mse)) || any(mse < 0, na.rm = TRUE)) {
        stop("Candidate MSE must be finite and nonnegative.")
    }
    values <- stats::setNames(rep(NA_real_, 5L), strategies)
    values[names(mse)] <- mse
    available <- !is.na(values)
    if (!any(available)) {
        stop("No available candidate MSE.")
    }
    minimum <- min(values[available])
    gap <- values - minimum
    improvement <- values["A"] - values
    relative <- rs_d1_ratio(improvement, unname(values["A"]))
    data.frame(candidate = strategies, available = available, validation_mse = unname(values), gap_to_minimum = unname(gap), 
        exact_tie = unname(gap == 0), near_tie = if (is.null(near_tie)) {
            rep(NA, 5L)
        }
        else unname(gap <= near_tie), absolute_improvement = unname(improvement), relative_improvement = unname(relative), 
        material_absolute = if (is.null(materiality)) {
            rep(NA, 5L)
        }
        else unname(improvement > materiality), material_relative = if (is.null(relative_materiality)) {
            rep(NA, 5L)
        }
        else unname(relative > relative_materiality), risk_type = "validation", row.names = NULL)
}

rs_d1_fit <- function (fit, near_tie, materiality, relative_materiality) 
{
    if (!inherits(fit, "ridge_shift")) {
        stop("Expected a ridge_shift object.")
    }
    decisions <- fit$decisions
    if (!is.list(decisions) || !all(c("F", "G") %in% names(decisions))) {
        stop("Unsupported fitted decision structure.")
    }
    selected <- vapply(c("F", "G"), function(rule) {
        value <- decisions[[rule]]$selected
        if (!is.character(value) || length(value) != 1L || (!is.na(value) && !value %in% rs_d1_strategies())) {
            stop("Unsupported selected strategy.")
        }
        value
    }, character(1L))
    mse <- decisions$F$validation_mse
    candidates <- rs_d1_candidates(mse, near_tie, materiality, relative_materiality)
    if (any(!is.na(selected) & !selected %in% candidates$candidate[candidates$available])) {
        stop("Selected candidate has unavailable loss.")
    }
    if (!is.null(decisions$G$validation_mse)) {
        other <- decisions$G$validation_mse
        if (!is.numeric(other) || !is.null(dim(other)) || anyDuplicated(names(other)) || !setequal(names(other), names(mse)) || !identical(unname(other[names(mse)]), 
            unname(mse))) {
            stop("F/G candidate loss contracts disagree.")
        }
    }
    list(decisions = data.frame(rule = c("F", "G"), selected = unname(selected), stringsAsFactors = FALSE), 
        candidates = candidates, agreement = rs_d1_agreement(selected[1L], selected[2L]), population_risk = fit$risk, 
        validation_indices = fit$validation)
}

rs_d1_frequencies <- function (x) 
{
    groups <- unique(x[c("design_id", "configuration_id", "rule")])
    output <- vector("list", nrow(groups))
    for (i in seq_len(nrow(groups))) {
        group <- groups[i, , drop = FALSE]
        keep <- x$design_id == group$design_id & x$configuration_id == group$configuration_id & x$rule == 
            group$rule
        z <- x[keep, , drop = FALSE]
        observed <- !is.na(z$selected)
        denominator <- sum(observed)
        strategies <- rs_d1_strategies()
        counts <- vapply(strategies, function(k) sum(z$selected == k, na.rm = TRUE), integer(1L))
        availability <- vapply(strategies, function(k) {
            sum(vapply(z$available, function(a) k %in% a, logical(1L)))
        }, integer(1L))
        output[[i]] <- data.frame(design_id = group$design_id, configuration_id = group$configuration_id, 
            rule = group$rule, candidate = strategies, total_records = nrow(z), effective_replications = denominator, 
            missing_selections = sum(!observed), available_count = unname(availability), selection_count = unname(counts), 
            proportion = if (denominator > 0L) {
                unname(counts/denominator)
            }
            else rep(NA_real_, 5L), availability_status = ifelse(availability == 0L, "never_available", 
                ifelse(counts == 0L, "available_not_selected", "selected")), row.names = NULL)
    }
    if (!length(output))
        return(data.frame(
            design_id = character(),
            configuration_id = character(),
            rule = character(),
            candidate = character(),
            total_records = integer(),
            effective_replications = integer(),
            missing_selections = integer(),
            available_count = integer(),
            selection_count = integer(),
            proportion = numeric(),
            availability_status = character(),
            stringsAsFactors = FALSE))
    do.call(rbind, output)
}

rs_d1_pair <- function (x, comparison) 
{
    required <- c("design_id", "from_configuration", "to_configuration", "from_rule", "to_rule", "matching_design")
    if (!all(required %in% names(comparison))) {
        stop("Incomplete comparison declaration.")
    }
    if (anyDuplicated(names(comparison)) ||
        any(!vapply(comparison[required],
            function(v) is.atomic(v) && is.null(dim(v)),
            logical(1L))))
        stop("Invalid comparison declaration.")
    if (anyNA(comparison[required]) || any(!nzchar(unlist(comparison[required], use.names = FALSE)))) {
        stop("Empty comparison declaration.")
    }
    if (!all(c(comparison$from_rule, comparison$to_rule) %in% c("F", "G"))) {
        stop("Invalid comparison rule.")
    }
    if (!"pair_id" %in% names(x)) {
        stop("Explicit pair_id is required for pairing.")
    }
    left <- x[x$design_id == comparison$design_id & x$configuration_id == comparison$from_configuration & 
        x$rule == comparison$from_rule, , drop = FALSE]
    right <- x[x$design_id == comparison$design_id & x$configuration_id == comparison$to_configuration & 
        x$rule == comparison$to_rule, , drop = FALSE]
    if (!nrow(left) || !nrow(right)) {
        stop("Comparison configuration is absent.")
    }
    for (z in list(left, right)) {
        if (anyNA(z$pair_id) || any(!nzchar(as.character(z$pair_id))) || anyDuplicated(z$pair_id)) {
            stop("Missing or ambiguous pairing identifier.")
        }
    }
    common <- sort(intersect(as.character(left$pair_id), as.character(right$pair_id)))
    unmatched_left <- setdiff(as.character(left$pair_id), common)
    unmatched_right <- setdiff(as.character(right$pair_id), common)
    left <- left[match(common, as.character(left$pair_id)), , drop = FALSE]
    right <- right[match(common, as.character(right$pair_id)), , drop = FALSE]
    if (any(left$replication_id != right$replication_id)) {
        stop("Matched pair has inconsistent replication ID.")
    }
    valid <- !is.na(left$selected) & !is.na(right$selected)
    exclusions <- data.frame(pair_id = c(unmatched_left, unmatched_right, common[!valid]), reason = c(rep("unmatched_from", 
        length(unmatched_left)), rep("unmatched_to", length(unmatched_right)), rep("missing_selection", 
        sum(!valid))), stringsAsFactors = FALSE)
    left <- left[valid, , drop = FALSE]
    right <- right[valid, , drop = FALSE]
    pairs <- data.frame(pair_id = common[valid], replication_id = left$replication_id, from = left$selected, 
        to = right$selected, switched = left$selected != right$selected, stringsAsFactors = FALSE)
    transition <- rs_d1_transition(pairs$from, pairs$to)
    agreement <- NULL
    if (comparison$from_configuration == comparison$to_configuration && comparison$from_rule != comparison$to_rule) {
        f <- if (comparison$from_rule == "F") {
            pairs$from
        }
        else pairs$to
        g <- if (comparison$from_rule == "G") {
            pairs$from
        }
        else pairs$to
        categories <- c("both_retain", "same_update", "F_updates_G_retains", "F_retains_G_updates", "different_updates")
        classification <- mapply(rs_d1_agreement, f, g, USE.NAMES = FALSE)
        counts <- table(factor(classification, levels = categories))
        agreement <- data.frame(category = categories, count = as.integer(counts), proportion = if (nrow(pairs)) {
            as.integer(counts)/nrow(pairs)
        }
        else rep(NA_real_, length(categories)))
    }
    list(declaration = comparison, matched_pairs = pairs, unmatched_from = length(unmatched_left), unmatched_to = length(unmatched_right), 
        missing_selection_pairs = sum(!valid), exclusions = exclusions, transition = transition, FG_agreement = agreement, 
        risk = rs_d1_risk(left, right, pairs), pairing_limitation = paste("Identifiers establish structural alignment;", 
            "scientific validity depends on the declared design."))
}

rs_d1_ratio <- function (numerator, denominator) 
{
    if (length(denominator) != 1L || is.na(denominator) || denominator == 0) {
        return(rep(NA_real_, length(numerator)))
    }
    ratio <- numerator/denominator
    ratio[!is.finite(ratio)] <- NA_real_
    ratio
}

rs_d1_records <- function (x) 
{
    required <- c("design_id", "replication_id", "configuration_id", "rule", "selected", "available")
    if (!is.data.frame(x) || !all(required %in% names(x))) {
        stop("Replication records require: ", paste(required, collapse = ", "))
    }
    if (anyDuplicated(names(x)))
        stop("Duplicate replication column names.")

    identifiers <- c("design_id", "replication_id",
        "configuration_id", "rule")

    optional_ids <- c("selected", "pair_id",
        "assessment_id", "population_id")

    for (name in intersect(c(identifiers, optional_ids), names(x))) {
        v <- x[[name]]
        if (!is.atomic(v) || !is.null(dim(v)) ||
            length(v) != nrow(x) ||
            (is.numeric(v) &&
             any(is.nan(v) | is.infinite(v))))
            stop("Invalid identifier column: ", name)
    }

    rs_d1_validate_risks(x)
    for (name in identifiers) {
        x[[name]] <- as.character(x[[name]])
        if (anyNA(x[[name]]) || any(!nzchar(x[[name]])) || any(grepl("\r", x[[name]], fixed = TRUE))) {
            stop("Invalid identifier: ", name)
        }
    }
    if (!all(x$rule %in% c("F", "G"))) {
        stop("Rules must be F or G.")
    }
    x$selected <- as.character(x$selected)
    if (any(!is.na(x$selected) & !x$selected %in% rs_d1_strategies())) {
        stop("Invalid selected strategy.")
    }
    if (!is.list(x$available) || !is.null(dim(x$available))) {
        stop("available must be a list-column.")
    }
    x$available <- lapply(x$available, function(a) {
        if (!is.character(a) || anyNA(a) || anyDuplicated(a) || !all(a %in% rs_d1_strategies())) {
            stop("Invalid candidate availability.")
        }
        sort(a)
    })
    for (i in seq_len(nrow(x))) {
        if (!is.na(x$selected[i]) && !x$selected[i] %in% x$available[[i]]) {
            stop("Selected strategy was unavailable.")
        }
    }
    if (anyDuplicated(x[identifiers])) {
        stop("Duplicate replication/configuration/rule key.")
    }
    ordering <- do.call(order, unname(as.list(x[identifiers])))
    x <- x[ordering, , drop = FALSE]
    rownames(x) <- NULL
    x
}



rs_d1_regret <- function(z) {

    out <- rep(NA_real_, nrow(z))

    required <- c("population_risk", "oracle_risk")

    if (!all(required %in% names(z))) {
        return(out)
    }

    valid <- !is.na(z$population_risk) &
        !is.na(z$oracle_risk)

    if (!any(valid)) {
        return(out)
    }

    selected <- z$population_risk[valid]
    oracle <- z$oracle_risk[valid]

    scale <- pmax(selected, oracle)
    scale[scale == 0] <- 1

    delta <- selected / scale - oracle / scale

    allowance <- 64 * .Machine$double.eps *
        (abs(selected / scale) + abs(oracle / scale))

    if (any(delta < -allowance)) {
        stop("Oracle risk exceeds selected risk.")
    }

    out[valid] <- pmax(selected - oracle, 0)

    if ("selection_regret" %in% names(z)) {

        supplied <- z$selection_regret[valid]

        scale <- pmax(
            selected, oracle, supplied, na.rm = TRUE
        )

        scale[scale == 0] <- 1

        discrepancy <- abs(
            supplied / scale -
            (selected / scale - oracle / scale)
        )

        allowance <- 64 * .Machine$double.eps *
            (
                abs(selected / scale) +
                abs(oracle / scale) +
                abs(supplied / scale)
            )

        if (any(discrepancy > allowance, na.rm = TRUE)) {
            stop("Inconsistent supplied selection regret.")
        }
    }

    out
}

rs_d1_validate_risks <- function(z) {

    fields <- intersect(
        c(
            "assessment_risk",
            "population_risk",
            "oracle_risk",
            "selection_regret"
        ),
        names(z)
    )

    for (field in fields) {

        value <- z[[field]]

        if (!is.numeric(value) ||
            !is.null(dim(value)) ||
            any(is.nan(value)) ||
            any(is.infinite(value)) ||
            any(value < 0, na.rm = TRUE)) {

            stop("Invalid risk field: ", field)
        }
    }

    if ("assessment_independent" %in% names(z)) {

        value <- z$assessment_independent

        if (!is.logical(value) || !is.null(dim(value))) {
            stop("assessment_independent must be logical.")
        }
    }

    if ("selection_regret" %in% names(z) &&
        any(!is.na(z$selection_regret))) {

        if (!all(c("population_risk", "oracle_risk") %in% names(z))) {
            stop("Supplied selection regret requires selected population and oracle risks.")
        }

        if (any(
            !is.na(z$selection_regret) &
            (is.na(z$population_risk) | is.na(z$oracle_risk))
        )) {
            stop("Supplied selection regret requires selected population and oracle risks.")
        }
    }

    invisible(rs_d1_regret(z))
}



rs_d1_risk <- function (left, right, pairs) 
{
    result <- pairs
    result$assessment_difference <- rep(NA_real_, nrow(pairs))
    result$population_difference <- rep(NA_real_, nrow(pairs))
    result$regret_from <- rep(NA_real_, nrow(pairs))
    result$regret_to <- rep(NA_real_, nrow(pairs))
    result$assessment_status <- rep("unavailable", nrow(pairs))
    result$population_status <- rep("unavailable", nrow(pairs))
    if (!nrow(pairs)) 
        return(result)
    rs_d1_validate_risks(left)
    rs_d1_validate_risks(right)
    valid_id <- function(a, b) {
        !is.na(a) & !is.na(b) & nzchar(as.character(a)) & nzchar(as.character(b)) & as.character(a) == 
            as.character(b)
    }
    if (all(c("assessment_risk", "assessment_id", "assessment_independent") %in% names(left)) && all(c("assessment_risk", 
        "assessment_id", "assessment_independent") %in% names(right))) {
        if (!is.logical(left$assessment_independent) || !is.logical(right$assessment_independent)) {
            stop("assessment_independent must be logical.")
        }
        valid <- valid_id(left$assessment_id, right$assessment_id) & !is.na(left$assessment_risk) & !is.na(right$assessment_risk) & 
            left$assessment_independent %in% TRUE & right$assessment_independent %in% TRUE
        result$assessment_status[] <- "common_independent_basis_not_established"
        result$assessment_status[valid] <- "comparable"
        result$assessment_difference[valid] <- right$assessment_risk[valid] - left$assessment_risk[valid]
    }
    if (all(c("population_risk", "population_id") %in% names(left)) && all(c("population_risk", "population_id") %in% 
        names(right))) {
        valid <- valid_id(left$population_id, right$population_id) & !is.na(left$population_risk) & !is.na(right$population_risk)
        result$population_status[] <- "common_population_not_established"
        result$population_status[valid] <- "comparable"
        result$population_difference[valid] <- right$population_risk[valid] - left$population_risk[valid]
        result$regret_from[valid] <- rs_d1_regret(left)[valid]
        result$regret_to[valid] <- rs_d1_regret(right)[valid]
    }
    result
}

rs_d1_strategies <- function () 
{
    LETTERS[1:5]
}

rs_d1_threshold <- function (x, name) 
{
    if (is.null(x)) 
        return(NULL)
    if (!is.numeric(x) || length(x) != 1L || !is.finite(x) || x < 0) {
        stop(name, " must be NULL or one finite nonnegative number.", call. = FALSE)
    }
    as.numeric(x)
}

rs_d1_transition <- function (from, to) 
{
    strategies <- rs_d1_strategies()
    if (length(from) != length(to) ||
        anyNA(from) || anyNA(to) ||
        !all(from %in% strategies) ||
        !all(to %in% strategies))
        stop("Invalid transition inputs.")
    counts <- table(factor(from, levels = strategies), factor(to, levels = strategies), dnn = c("from", 
        "to"))
    n <- sum(counts)
    joint <- matrix(NA_real_, 5L, 5L, dimnames = dimnames(counts))
    row_conditional <- joint
    column_conditional <- joint
    if (n > 0L) {
        joint[] <- counts/n
    }
    for (i in seq_len(5L)) {
        r <- sum(counts[i, ])
        c <- sum(counts[, i])
        if (r > 0L) {
            row_conditional[i, ] <- counts[i, ]/r
        }
        if (c > 0L) {
            column_conditional[, i] <- counts[, i]/c
        }
    }
    switching <- n - sum(diag(counts))
    list(counts = counts, joint = joint, row_conditional = row_conditional, column_conditional = column_conditional, 
        matched = n, switching = switching, switching_proportion = if (n > 0L) {
            switching/n
        } else NA_real_, from_marginal = rowSums(counts), to_marginal = colSums(counts))
}

rs_stability <- function (object, rule = c("F", "G"), near_tie = NULL, materiality = NULL, relative_materiality = NULL, 
    comparisons = NULL) 
{
    if (!is.character(rule) || !length(rule) || anyNA(rule) || anyDuplicated(rule) || !all(rule %in% 
        c("F", "G"))) {
        stop("rule must contain F, G, or both.")
    }
    near_tie <- rs_d1_threshold(near_tie, "near_tie")
    materiality <- rs_d1_threshold(materiality, "materiality")
    relative_materiality <- rs_d1_threshold(relative_materiality, "relative_materiality")
    result <- list(rules = rule, thresholds = list(near_tie = near_tie, absolute = materiality, relative = relative_materiality), 
        limitations = c("Descriptive post-processing only.", "Selection stability does not establish optimality.", 
            "Validation loss is not independent assessment risk.", "No cross-allocation validation-risk comparison.", 
            "Materiality exceedance is not statistical significance.", "Rule G remains a predictive selection heuristic."), 
        definitions = list(improvement = "Retention MSE minus candidate MSE", relative = "Improvement divided by retention MSE", 
            switching = "Off-diagonal transitions / valid pairs", frequency = "Selection count / nonmissing selections", 
            threshold = "Strict exceedance"))
    if (inherits(object, "ridge_shift")) {
        if (!is.null(comparisons)) {
            stop("Comparisons require explicit replication records.")
        }
        result$mode <- "A"
        fit <- rs_d1_fit(object, near_tie, materiality, relative_materiality)
        result$decisions <- fit$decisions[fit$decisions$rule %in% rule, , drop = FALSE]
        result$candidates <- fit$candidates
        result$FG_agreement <- fit$agreement
        result$population_risk <- fit$population_risk
    }
    else if (inherits(object, "ridge_sensitivity")) {
        if (!is.null(comparisons)) {
            stop("A single profile is not a replicated experiment.")
        }
        if (!is.list(object$fits) || !length(object$fits)) {
            stop("Unsupported sensitivity fit structure.")
        }
        if (!is.data.frame(object$decisions) || !"allocation" %in% names(object$decisions)) {
            stop("Unsupported sensitivity allocation structure.")
        }
        allocations <- unique(object$decisions$allocation)
        if (length(allocations) != length(object$fits)) {
            stop("Cannot align sensitivity fits and allocations.")
        }
        result$mode <- "B"
        result$profiles <- lapply(seq_along(object$fits), function(i) {
            z <- rs_d1_fit(object$fits[[i]], near_tie, materiality, relative_materiality)
            a <- allocations[i]
            if (!is.numeric(a) || length(a) != 1L ||
                !is.finite(a) ||
                !identical(
                    as.numeric(object$fits[[i]]$allocation),
                    as.numeric(a)))
                stop("Sensitivity fit allocation alignment failed.")
            expected <- object$decisions[object$decisions$allocation == a, , drop = FALSE]
            if (!all(c("rule", "selected") %in% names(expected))) {
                stop("Missing sensitivity decision fields.")
            }
            if (anyDuplicated(expected$rule) || !all(c("F", "G") %in% expected$rule)) {
                stop("Ambiguous sensitivity rule alignment.")
            }
            expected <- expected[match(c("F", "G"), expected$rule), , drop = FALSE]
            if (!identical(as.character(expected$selected), z$decisions$selected)) {
                stop("Sensitivity fit alignment failed.")
            }
            z$allocation <- a
            z$decisions <- z$decisions[z$decisions$rule %in% rule, , drop = FALSE]
            z
        })
        result$decisions <- do.call(rbind, lapply(result$profiles, function(z) {
            data.frame(allocation = z$allocation, z$decisions, row.names = NULL)
        }))
        result$candidates <- do.call(rbind, lapply(result$profiles, function(z) {
            data.frame(allocation = z$allocation, z$candidates, row.names = NULL)
        }))
        result$allocation_changes <- do.call(rbind, lapply(rule, function(q) {
            z <- result$decisions[result$decisions$rule == q, , drop = FALSE]
            z <- z[order(z$allocation), , drop = FALSE]
            n <- nrow(z)
            if (n < 2L) 
                return(NULL)
            data.frame(rule = q, from_allocation = head(z$allocation, -1L), to_allocation = tail(z$allocation, 
                -1L), from = head(z$selected, -1L), to = tail(z$selected, -1L), changed = head(z$selected, 
                -1L) != tail(z$selected, -1L))
        }))
        result$limitations <- c(result$limitations, "One sensitivity profile; no replication frequency.")
    }
    else if (is.data.frame(object)) {
        result$mode <- "C"
        x <- rs_d1_records(object)
        x <- x[x$rule %in% rule, , drop = FALSE]
        result$records <- x
        result$frequencies <- rs_d1_frequencies(x)
        result$comparisons <- list()
        if (!is.null(comparisons)) {
            if (!is.data.frame(comparisons)) {
                stop("comparisons must be a data frame.")
            }
            result$comparisons <- lapply(seq_len(nrow(comparisons)), function(i) {
                rs_d1_pair(x, comparisons[i, , drop = FALSE])
            })
        }
        result$risk_mode <- if (any(c("assessment_risk", "population_risk") %in% names(x))) {
            "D_optional"
        }
        else "unavailable"
        result$limitations <- c(result$limitations, "Frequencies describe the supplied repetition design.", 
            "Matching identifiers are not proof of valid pairing.")
    }
    else {
        stop("Unsupported rs_stability input class.")
    }
    class(result) <- "ridge_stability"
    result
}

summary.ridge_stability <- function (object, ...) 
{
    object
}

