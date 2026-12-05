
rs_q7_prepare <-
function (args, cfg, grid) 
{
    stopifnot(inherits(cfg, "ridgeShift_validation"))
    do.call(rs_validation, unclass(cfg))
    S <- rs_predictor_matrix(args$source_x, "source_x")
    T <- rs_predictor_matrix(args$target_x, "target_x")
    sy <- args$source_y
    ty <- args$target_y
    lambda <- args$lambda
    ns <- nrow(S)
    nt <- nrow(T)
    stopifnot(is.numeric(S), is.numeric(T), all(is.finite(S)), all(is.finite(T)), ncol(S) == ncol(T), identical(colnames(S), colnames(T)), is.numeric(sy), is.numeric(ty), is.null(dim(sy)), is.null(dim(ty)), length(sy) == ns, length(ty) == nt, all(is.finite(sy)), all(is.finite(ty)), is.numeric(lambda), is.null(dim(lambda)), length(lambda) > 0L, all(is.finite(lambda) & lambda > 0), !anyDuplicated(lambda), is.numeric(grid), length(grid) > 0L, all(is.finite(grid) & grid > 0 & grid < 1), !anyDuplicated(grid))
    size <- vapply(grid, function(a) as.integer(rs_allocation_size(nt, a)), integer(1))
    if (ns < 5L || any(size < 5L | nt - size < 2L)) 
        stop("Insufficient source, adaptation or validation observations.")
    sm <- rs_q7_metadata(cfg$source_meta, ns, "S")
    tm <- rs_q7_metadata(cfg$target_meta, nt, "T")
    if (length(intersect(sm$ids, tm$ids))) 
        stop("Source and target observation identities overlap.")
    mode <- cfg$partition_mode
    if (mode == "chronological") {
        rs_q7_temporal(sm)
        rs_q7_temporal(tm)
    }
    if (mode == "grouped" && (is.null(sm$groups) || is.null(tm$groups))) 
        stop("Grouped outer validation requires domain groups.")
    registry <- cfg$registry
    source_stream <- order_stream <- NULL
    if (!is.null(registry)) {
        rs_q7_validate_registry(registry)
        mapped <- vapply(grid, rs_q7_match, integer(1), available = registry$allocations)
        stopifnot(!anyDuplicated(mapped))
        source_stream <- registry$source
        order_stream <- registry$order
    }
    order <- args$target_order
    if (is.null(order)) {
        if (!is.null(cfg$partitions)) {
            first <- rs_q7_record(cfg$partitions, grid[1])
            order <- c(first$adaptation, first$validation)
        }
        else {
            if (mode != "ordinary") 
                stop("Nonordinary outer validation requires explicit partitions or target_order.")
            order <- rs_q7_draw(nt, order_stream)
        }
    }
    rs_m3_target_order(order, nt)
    source_plan <- rs_q7_plan(cfg$source, sm, "source", function(n) rs_q7_draw(n, source_stream))
    source <- list(role = "source", allocation = NULL, x = S, y = sy, lambda = lambda, configuration = source_plan)
    entries <- vector("list", length(grid))
    for (i in seq_along(grid)) {
        a <- grid[i]
        m <- size[i]
        if (is.null(cfg$partitions)) {
            ai <- order[seq_len(m)]
            vi <- order[seq.int(m + 1L, nt)]
        }
        else {
            partition <- rs_q7_record(cfg$partitions, a)
            ai <- partition$adaptation
            vi <- partition$validation
            stopifnot(is.numeric(ai), is.numeric(vi), all(is.finite(c(ai, vi))), all(c(ai, vi) == floor(c(ai, vi))))
            ai <- as.integer(ai)
            vi <- as.integer(vi)
            if (!is.null(args$target_order) && !identical(as.integer(args$target_order), c(ai, vi))) 
                stop("Explicit partition conflicts with target_order.")
        }
        stopifnot(length(ai) == m, length(vi) == nt - m, !anyDuplicated(c(ai, vi)), setequal(c(ai, vi), seq_len(nt)))
        ai <- as.integer(ai)
        vi <- as.integer(vi)
        outer <- rs_q7_q4$outer_partition(sm$ids, tm$ids, ai, vi, mode = mode, source_groups = sm$groups, target_groups = tm$groups, source_time = sm$time, target_time = tm$time, source_label_available = sm$label_available, target_label_available = tm$label_available)
        if (mode == "chronological") {
            origin <- min(tm$time[vi])
            if (any(sm$predictor_available > origin) || any(tm$predictor_available[ai] > origin)) 
                stop("Unavailable predictor information in outer partition.")
        }
        am <- lapply(tm, function(z) z[ai])
        shared <- intersect(names(sm), names(am))
        pm <- stats::setNames(lapply(shared, function(nm) c(sm[[nm]], am[[nm]])), shared)
        ps <- ts <- NULL
        if (!is.null(registry)) {
            ps <- registry$streams[[rs_q7_match(a, registry$allocations)]]
            ts <- parallel::nextRNGSubStream(ps)
        }
        pooled <- rs_q7_plan(rs_q7_specification(cfg$pooled, a), pm, "pooled", function(n) rs_q7_draw(n, ps))
        target <- rs_q7_plan(rs_q7_specification(cfg$target, a), am, "target", function(n) rs_q7_draw(n, ts))
        entries[[i]] <- list(allocation = a, adaptation = ai, validation = vi, outer = outer, pooled = list(role = "pooled", allocation = a, x = rbind(S, T[ai, , drop = FALSE]), y = c(sy, ty[ai]), lambda = lambda, configuration = pooled), target = list(role = "target", allocation = a, x = T[ai, , drop = FALSE], y = ty[ai], lambda = lambda, configuration = target))
    }
    args$source_x <- S
    args$target_x <- T
    args$target_order <- as.integer(order)
    list(args = args, grid = grid, source = source, entries = entries, configuration = cfg, target_meta = tm, target_n = nt)
}

rs_q7_pack <-
function (cfg, audit) 
{
    if (audit == "full") 
        return(cfg)
    plan <- cfg$plan
    packed <- rs_q7_q6$compact_plan(plan)
    expanded <- rs_q7_q6$expand_plan(packed)
    stopifnot(identical(rs_q7_q4$validate_plan(plan), rs_q7_q4$validate_plan(expanded)), length(plan$splits) == length(expanded$splits))
    for (i in seq_along(plan$splits)) {
        stopifnot(identical(as.integer(plan$splits[[i]]$train), as.integer(expanded$splits[[i]]$train)), identical(as.integer(plan$splits[[i]]$assess), as.integer(expanded$splits[[i]]$assess)))
    }
    cfg$plan <- NULL
    cfg$compact_plan <- packed
    cfg
}

rs_q7_identity <-
function (source) 
{
    p <- tempfile(fileext = ".rds")
    on.exit(unlink(p), add = TRUE)
    saveRDS(list(x = source$x, y = source$y, predictors = colnames(source$x), lambda = source$lambda, configuration = source$configuration, objective = "centered ridge, unpenalized intercept"), p, version = 3)
    unname(tools::md5sum(p))
}

rs_q7_engine <-
function (prepared, sensitivity) 
{
    namespace <- asNamespace("ridgeShift")
    execution <- new.env(parent = namespace)
    for (nm in ls(namespace, all.names = TRUE)) {
        f <- get(nm, namespace, inherits = FALSE)
        if (is.function(f) && identical(environment(f), namespace)) {
            environment(f) <- execution
            assign(nm, f, execution)
        }
    }
    legacy_update <- rs_q7_legacy_update
    legacy_sensitivity <- rs_q7_legacy_sensitivity
    environment(legacy_update) <- execution
    environment(legacy_sensitivity) <- execution
    execution$rs_update <- legacy_update
    execution$rs_sensitivity <- legacy_sensitivity
    queue <- list(prepared$source)
    for (z in prepared$entries) queue <- c(queue, list(z$pooled, z$target))
    trace <- list()
    cursor <- 0L
    execution$rs_cv_penalty <- function(x, y, lambda) {
        cursor <<- cursor + 1L
        if (cursor > length(queue)) 
            stop("Unexpected internal tuning operation.")
        entry <- queue[[cursor]]
        if (!identical(unname(as.matrix(x)), unname(entry$x)) || !identical(as.numeric(y), as.numeric(entry$y)) || !identical(as.numeric(lambda), as.numeric(entry$lambda))) 
            stop("Incompatible ", entry$role, " tuning information set.")
        plan <- entry$configuration$plan
        result <- if (prepared$configuration$audit == "full") 
            rs_q7_q4$tune_plan(x, y, lambda, plan)
        else rs_q7_q6$compact_tuning(x, y, lambda, plan)
        stopifnot(all(is.finite(result$mse)))
        trace[[cursor]] <<- list(role = entry$role, allocation = entry$allocation, mse = result$mse, index = result$index, full = if (prepared$configuration$audit == "full") result else NULL)
        list(index = result$index, mse = result$mse, fold_id = result$fold_id)
    }
    execution$rs_q7_current_order <- function(allocation) {
        i <- rs_q7_match(allocation, prepared$grid)
        z <- prepared$entries[[i]]
        c(z$adaptation, z$validation)
    }
    core <- execution$rs_update_core
    original <- as.list(base::body(core))
    stopifnot("allocation" %in% names(formals(core)), "target_order" %in% names(formals(core)))
    base::body(core) <- as.call(c(original[1], list(quote(target_order <- rs_q7_current_order(allocation))), original[-1]))
    environment(core) <- execution
    execution$rs_update_core <- core
    result <- if (sensitivity) 
        do.call(execution$rs_sensitivity, prepared$args)
    else do.call(execution$rs_update, prepared$args)
    if (cursor != length(queue)) 
        stop("Source-reuse operation count does not match 1 + 2K.")
    list(result = result, trace = trace)
}

rs_q7_run <-
function (args, validation, uncertainty, sensitivity = FALSE) 
{
    initial_rng <- rs_q7_get_rng()
    success <- FALSE
    on.exit({
        if (!success) rs_q7_restore_rng(initial_rng)
    }, add = TRUE)
    prepared <- NULL
    trace <- NULL
    if (is.null(validation)) {
        result <- if (sensitivity) 
            do.call(rs_q7_legacy_sensitivity, args)
        else do.call(rs_q7_legacy_update, args)
        target_meta <- list()
        target_n <- nrow(args$target_x)
    }
    else {
        grid <- if (sensitivity) 
            args$allocations
        else args$allocation
        prepared <- rs_q7_prepare(args, validation, grid)
        output <- rs_q7_engine(prepared, sensitivity)
        result <- output$result
        trace <- output$trace
        target_meta <- prepared$target_meta
        target_n <- prepared$target_n
    }
    attach_metadata <- function(fit) {
        metadata <- list(schema = 1L, package_version = "0.3.0", allocation = fit$allocation, adaptation = fit$adaptation, validation = fit$validation, penalties = fit$selected_penalties, selection = fit$decisions, tuning_aggregation = "Observation-weighted assessment-occurrence MSE", RNG_initial = initial_rng)
        if (!is.null(prepared)) {
            i <- rs_q7_match(fit$allocation, prepared$grid)
            z <- prepared$entries[[i]]
            stopifnot(identical(as.integer(fit$adaptation), z$adaptation), identical(as.integer(fit$validation), z$validation))
            audit <- validation$audit
            metadata$plans <- list(source = rs_q7_pack(prepared$source$configuration, audit), pooled = rs_q7_pack(z$pooled$configuration, audit), target = rs_q7_pack(z$target$configuration, audit))
            metadata$outer_partition <- z$outer
            metadata$partition_mode <- validation$partition_mode
            metadata$randomization <- validation$randomization
            metadata$registry <- validation$registry
            metadata$audit <- audit
            metadata$source_identity <- rs_q7_identity(prepared$source)
            metadata$tuning_trace <- Filter(function(x) x$role == "source" || isTRUE(x$allocation == fit$allocation), trace)
        }
        else {
            metadata$partition_mode <- "legacy ordinary"
            metadata$randomization <- "legacy sequential"
            metadata$plan_limitation <- "No additional realized plan metadata requested."
        }
        metadata$uncertainty <- rs_q7_uncertainty(fit, uncertainty, target_meta, target_n)
        metadata$RNG_final <- rs_q7_get_rng()
        fit$q7 <- metadata
        fit
    }
    if (sensitivity) {
        result$fits <- lapply(result$fits, attach_metadata)
        result$q7 <- list(schema = 1L, tuning_calls = trace, source_reused = if (is.null(prepared)) NULL else TRUE, registry = if (is.null(prepared)) NULL else validation$registry)
    }
    else {
        result <- attach_metadata(result)
    }
    success <- TRUE
    result
}

rs_q7_find_metadata <-
function (x) 
{
    if (is.null(x) || !is.list(x)) 
        return(NULL)
    if (!is.null(x$fits)) {
        z <- lapply(x$fits, function(f) f$q7)
        if (all(vapply(z, is.null, logical(1)))) 
            return(NULL)
        return(list(profile = x$q7, fits = z))
    }
    x$q7
}

rs_q7_reporting <-
function (args, type) 
{
    metadata <- NULL
    for (nm in intersect(c("fit", "profile"), names(args))) {
        candidate <- rs_q7_find_metadata(args[[nm]])
        if (!is.null(candidate)) {
            metadata <- candidate
            break
        }
    }
    original <- if (type == "audit") 
        rs_q7_legacy_audit
    else rs_q7_legacy_report
    result <- do.call(original, args)
    if (is.null(metadata)) 
        return(result)
    if (type == "audit") {
        attr(result, "ridgeShift_Q7") <- metadata
    }
    else {
        records <- if (is.null(metadata$fits)) 
            list(metadata)
        else metadata$fits
        table <- do.call(rbind, lapply(records, function(z) {
            if (is.null(z)) 
                return(NULL)
            u <- z$uncertainty
            data.frame(allocation = z$allocation, adaptation_n = length(z$adaptation), validation_n = length(z$validation), design = z$partition_mode, randomization = z$randomization, policy_F = z$selection$F$selected, policy_G = z$selection$G$selected, mean_improvement = z$selection$G$mean_improvement, covariance = if (is.null(u)) 
                "not requested"
            else u$method, experimental_G = if (is.null(u) || is.null(u$experimental_G)) 
                NA_character_
            else u$experimental_G$selected)
        }))
        attr(result, "ridgeShift_Q7") <- table
        if (isTRUE(args$display)) {
            cat("\nValidation and uncertainty diagnostics\n")
            print(table, row.names = FALSE)
            cat("\nExperimental G is not a formal hypothesis test.", "\nCovariance estimation does not eliminate selection optimism.\n")
        }
    }
    result
}

rs_q7_legacy_update <-
function (source_x, source_y, target_x, target_y, allocation = 0.5, target_order = NULL, lambda = 10^seq(-4, 2, length.out = 25L), target_parameters = NULL) 
{
    rs_update_core(source_x = source_x, source_y = source_y, target_x = target_x, target_y = target_y, allocation = allocation, target_order = target_order, lambda = lambda, target_parameters = target_parameters, reuse_source = FALSE)
}

rs_q7_legacy_sensitivity <-
function (source_x, source_y, target_x, target_y, allocations = c(0.5, 0.8), target_order = NULL, lambda = 10^seq(-4, 2, length.out = 25L), target_parameters = NULL) 
{
    if (!is.numeric(allocations) || !is.null(dim(allocations)) || !length(allocations) || any(!is.finite(allocations) | allocations <= 0 | allocations >= 1) || anyDuplicated(allocations)) {
        stop("Supply distinct adaptation fractions strictly between zero and one.")
    }
    source_x <- rs_predictor_matrix(source_x, "source_x")
    target_x <- rs_predictor_matrix(target_x, "target_x")
    valid_data <- function(x, y) {
        is.matrix(x) && is.numeric(x) && ncol(x) > 0L && all(is.finite(x)) && is.numeric(y) && is.null(dim(y)) && length(y) == nrow(x) && all(is.finite(y))
    }
    if (!valid_data(source_x, source_y) || !valid_data(target_x, target_y) || ncol(source_x) != ncol(target_x) || !identical(colnames(source_x), colnames(target_x))) {
        stop("Supply finite numeric responses and predictor matrices with matching columns.")
    }
    if (!is.numeric(lambda) || !is.null(dim(lambda)) || !length(lambda) || any(!is.finite(lambda) | lambda <= 0) || anyDuplicated(lambda)) {
        stop("Supply distinct finite positive penalties.")
    }
    m <- nrow(target_x)
    sizes <- rs_allocation_size(m, allocations)
    if (nrow(source_x) < 5L || any(sizes < 5L | m - sizes < 2L)) {
        stop("Need five source rows and at least five adaptation and two validation rows per split.")
    }
    if (is.null(target_order)) 
        target_order <- sample.int(m)
    rs_m3_target_order(target_order, m)
    source_fit <- list(cv = rs_cv_penalty(source_x, source_y, lambda), path = rs_ridge_path(source_x, source_y, lambda))
    fits <- lapply(allocations, function(allocation) {
        rs_split_from_source(source_x, source_y, target_x, target_y, allocation, target_order, lambda, target_parameters, source_fit)
    })
    decisions <- do.call(rbind, lapply(fits, function(fit) {
        rules <- names(fit$decisions)
        row <- data.frame(allocation = fit$allocation, adaptation_n = length(fit$adaptation), validation_n = length(fit$validation), rule = rules, selected = unname(vapply(fit$decisions, function(x) x$selected, "")), stringsAsFactors = FALSE)
        if (!is.null(fit$risk)) {
            row$selected_risk <- unname(fit$risk$selected_risk[rules])
            row$oracle_risk <- fit$risk$oracle_risk
            row$selection_regret <- unname(fit$risk$selection_regret[rules])
            row$risk_difference_vs_retention <- unname(fit$risk$risk_difference_vs_retention[rules])
        }
        row
    }))
    candidates <- do.call(rbind, lapply(fits, function(fit) {
        mse <- fit$decisions$F$validation_mse
        row <- data.frame(allocation = fit$allocation, candidate = names(mse), penalty = unname(fit$selected_penalties[names(mse)]), validation_mse = unname(mse), stringsAsFactors = FALSE)
        if (!is.null(fit$risk)) {
            row$target_risk <- unname(fit$risk$candidate_risk[names(mse)])
        }
        row
    }))
    structure(list(target_order = target_order, decisions = decisions, candidates = candidates, fits = fits), class = "ridge_sensitivity")
}

rs_q7_legacy_report <-
function (fit = NULL, profile = NULL, comparison = NULL, digits = 5L, display = interactive(), plots = interactive()) 
{
    rs_m3_check_result_identities(fit, profile)
    invisible(utils::capture.output({
        tables <- rs_report_base(fit = fit, profile = profile, comparison = comparison, digits = digits, display = FALSE, plots = FALSE)
    }))
    interpretation_tables <- tables
    if (!is.null(profile)) {
        for (entry in c("3. Allocation decisions", "4. Allocation candidate performance")) {
            raw <- if (entry == "3. Allocation decisions") {
                profile$decisions$allocation
            }
            else profile$candidates$allocation
            tab <- interpretation_tables[[entry]]
            if (!is.null(tab) && length(raw) == nrow(tab)) {
                mapping <- unique(data.frame(raw = raw, label = tab$Allocation))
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
                shown[[j]] <- ifelse(is.na(shown[[j]]), "", formatC(shown[[j]], format = "fg", digits = digits + 1L))
            }
        }
        header <- paste0("<th>", escape_html(names(shown)), "</th>", collapse = "")
        rows <- vapply(seq_len(nrow(shown)), function(i) {
            values <- unlist(shown[i, , drop = FALSE], use.names = FALSE)
            cells <- paste0("<td>", escape_html(values), "</td>", collapse = "")
            paste0("<tr>", cells, "</tr>")
        }, character(1))
        paste0("<div class='scroll'><table>", "<thead><tr>", header, "</tr></thead>", "<tbody>", paste(rows, collapse = "\n"), "</tbody></table></div>")
    }
    if (isTRUE(display)) {
        sections <- unlist(lapply(names(tables), function(name) {
            interpretation <- if (name %in% names(interpretations)) {
                interpretations[[name]]
            }
            else {
                "No automatic interpretation available."
            }
            c(paste0("<h2>", escape_html(name), "</h2>"), make_table(tables[[name]]), paste0("<p class='interpretation'><strong>", "Interpretation. ", "</strong>", escape_html(interpretation), "</p>"))
        }), use.names = FALSE)
        html <- c("<!DOCTYPE html>", "<html lang='en'>", "<head>", "<meta charset='UTF-8'>", "<title>ridgeShift Statistical Report</title>", "<style>", "body{font-family:Georgia,serif;", "margin:24px;color:#243247;background:white}", "h1{font-size:23px;margin-bottom:5px}", ".subtitle{color:#667789;margin-bottom:20px}", "h2{font-size:17px;margin-top:28px;", "border-bottom:1px solid #cdd6df;", "padding-bottom:7px}", ".scroll{overflow-x:auto;", "border:1px solid #d9e0e7}", "table{border-collapse:collapse;width:100%;", 
            "font-size:12px;white-space:nowrap}", "th{background:#173b61;color:white;", "text-align:left;padding:10px}", "td{padding:9px 10px;", "border-bottom:1px solid #e3e8ee}", "tr:nth-child(even){background:#f5f7fa}", "tr:hover{background:#eaf0f8}", ".interpretation{font-size:13px;", "line-height:1.65;margin:13px 0 24px;", "max-width:1000px;color:#344254}", ".note{font-size:12px;color:#687786;", "margin-top:25px}", "</style>", "</head><body>", "<h1>ridgeShift - Statistical Results</h1>", paste0(paste0("<div class='subtitle'>Version ", 
                as.character(base::getNamespaceVersion("ridgeShift")), " | "), length(tables), " tables | Automatic statistical interpretation</div>"), sections, "<p class='note'>", "All interpretations are based on the supplied ", "statistical results. Validation performance, ", "exact risk and statistical inference are ", "distinguished throughout.", "</p>", "</body></html>")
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

rs_q7_legacy_audit <-
function (fit = NULL, profile = NULL, comparison = NULL, seed = NULL) 
{
    rs_m3_check_result_identities(fit, profile)
    if (is.null(fit) && is.null(profile) && is.null(comparison)) {
        stop("Supply at least one ridgeShift result.", call. = FALSE)
    }
    if (!is.null(fit) && !inherits(fit, "ridge_shift")) {
        stop("'fit' must be a ridge_shift object.", call. = FALSE)
    }
    if (!is.null(profile) && !inherits(profile, "ridge_sensitivity")) {
        stop("'profile' must be a ridge_sensitivity object.", call. = FALSE)
    }
    if (!is.null(comparison) && !inherits(comparison, "ridge_risk_comparison")) {
        stop("'comparison' must be a ", "ridge_risk_comparison object.", call. = FALSE)
    }
    if (!is.null(seed)) {
        if (!is.numeric(seed) || length(seed) != 1L || !is.finite(seed) || seed != floor(seed) || seed < 0 || seed > .Machine$integer.max) {
            stop("'seed' must be a nonnegative integer.", call. = FALSE)
        }
        seed <- as.integer(seed)
    }
    metadata <- list(package = "ridgeShift", package_version = as.character(utils::packageVersion("ridgeShift")), R_version = R.version.string, R_platform = R.version$platform, audit_time = as.character(Sys.time()), declared_seed = seed, seed_verified = FALSE)
    selections <- NULL
    candidate_mse <- NULL
    if (!is.null(fit)) {
        decisions <- fit$decisions
        if (!is.list(decisions) || !all(c("F", "G") %in% names(decisions))) {
            stop("F/G decisions are missing from 'fit'.", call. = FALSE)
        }
        selections <- data.frame(Rule = c("F", "G"), Selected = vapply(c("F", "G"), function(rule) {
            value <- decisions[[rule]]$selected
            if (length(value) != 1L || is.na(value) || !value %in% c("A", "B", "C", "D", "E")) {
                stop("Invalid selected strategy for rule ", rule, ".", call. = FALSE)
            }
            as.character(value)
        }, character(1)), row.names = NULL, stringsAsFactors = FALSE)
        candidate_mse <- decisions$F$validation_mse
        if (!is.numeric(candidate_mse) || is.null(names(candidate_mse)) || !setequal(names(candidate_mse), c("A", "B", "C", "D", "E")) || anyNA(candidate_mse) || any(!is.finite(candidate_mse))) {
            stop("Candidate validation MSE values ", "are incomplete or invalid.", call. = FALSE)
        }
        candidate_mse <- data.frame(Strategy = c("A", "B", "C", "D", "E"), Validation_MSE = as.numeric(candidate_mse[c("A", "B", "C", "D", "E")]), row.names = NULL)
    }
    allocation_results <- NULL
    if (!is.null(profile)) {
        allocation_results <- profile$decisions
        if (!is.data.frame(allocation_results)) {
            stop("Allocation decisions are unavailable.", call. = FALSE)
        }
    }
    comparison_results <- NULL
    if (!is.null(comparison)) {
        comparison_results <- comparison$summary
        if (!is.data.frame(comparison_results)) {
            stop("Paired comparison summary is unavailable.", call. = FALSE)
        }
    }
    audit <- list(metadata = metadata, model_selections = selections, candidate_validation_mse = candidate_mse, allocation_decisions = allocation_results, paired_risk_comparison = comparison_results, session_info = utils::capture.output(utils::sessionInfo()), limitations = c("The declared seed is supplied by the user.", "The audit does not verify the historical RNG seed.", "Validation MSE is not population target risk.", "The audit records existing results; it does not refit models."))
    class(audit) <- "ridge_shift_audit"
    audit
}

rs_update <-
function (source_x, source_y, target_x, target_y, allocation = 0.5, target_order = NULL, lambda = 10^seq(-4, 2, length.out = 25L), target_parameters = NULL, validation = NULL, uncertainty = NULL) 
if (is.null(validation) && is.null(uncertainty)) {
    rs_update_core(source_x = source_x, source_y = source_y, target_x = target_x, target_y = target_y, allocation = allocation, target_order = target_order, lambda = lambda, target_parameters = target_parameters, reuse_source = FALSE)
} else {
    args <- mget(c("source_x", "source_y", "target_x", "target_y", "allocation", "target_order", "lambda", "target_parameters"), envir = environment(), inherits = FALSE)
    rs_q7_run(args, validation, uncertainty, sensitivity = FALSE)
}

rs_sensitivity <-
function (source_x, source_y, target_x, target_y, allocations = c(0.5, 0.8), target_order = NULL, lambda = 10^seq(-4, 2, length.out = 25L), target_parameters = NULL, validation = NULL, uncertainty = NULL) 
if (is.null(validation) && is.null(uncertainty)) {
    if (!is.numeric(allocations) || !is.null(dim(allocations)) || !length(allocations) || any(!is.finite(allocations) | allocations <= 0 | allocations >= 1) || anyDuplicated(allocations)) {
        stop("Supply distinct adaptation fractions strictly between zero and one.")
    }
    source_x <- rs_predictor_matrix(source_x, "source_x")
    target_x <- rs_predictor_matrix(target_x, "target_x")
    valid_data <- function(x, y) {
        is.matrix(x) && is.numeric(x) && ncol(x) > 0L && all(is.finite(x)) && is.numeric(y) && is.null(dim(y)) && length(y) == nrow(x) && all(is.finite(y))
    }
    if (!valid_data(source_x, source_y) || !valid_data(target_x, target_y) || ncol(source_x) != ncol(target_x) || !identical(colnames(source_x), colnames(target_x))) {
        stop("Supply finite numeric responses and predictor matrices with matching columns.")
    }
    if (!is.numeric(lambda) || !is.null(dim(lambda)) || !length(lambda) || any(!is.finite(lambda) | lambda <= 0) || anyDuplicated(lambda)) {
        stop("Supply distinct finite positive penalties.")
    }
    m <- nrow(target_x)
    sizes <- rs_allocation_size(m, allocations)
    if (nrow(source_x) < 5L || any(sizes < 5L | m - sizes < 2L)) {
        stop("Need five source rows and at least five adaptation and two validation rows per split.")
    }
    if (is.null(target_order)) 
        target_order <- sample.int(m)
    rs_m3_target_order(target_order, m)
    source_fit <- list(cv = rs_cv_penalty(source_x, source_y, lambda), path = rs_ridge_path(source_x, source_y, lambda))
    fits <- lapply(allocations, function(allocation) {
        rs_split_from_source(source_x, source_y, target_x, target_y, allocation, target_order, lambda, target_parameters, source_fit)
    })
    decisions <- do.call(rbind, lapply(fits, function(fit) {
        rules <- names(fit$decisions)
        row <- data.frame(allocation = fit$allocation, adaptation_n = length(fit$adaptation), validation_n = length(fit$validation), rule = rules, selected = unname(vapply(fit$decisions, function(x) x$selected, "")), stringsAsFactors = FALSE)
        if (!is.null(fit$risk)) {
            row$selected_risk <- unname(fit$risk$selected_risk[rules])
            row$oracle_risk <- fit$risk$oracle_risk
            row$selection_regret <- unname(fit$risk$selection_regret[rules])
            row$risk_difference_vs_retention <- unname(fit$risk$risk_difference_vs_retention[rules])
        }
        row
    }))
    candidates <- do.call(rbind, lapply(fits, function(fit) {
        mse <- fit$decisions$F$validation_mse
        row <- data.frame(allocation = fit$allocation, candidate = names(mse), penalty = unname(fit$selected_penalties[names(mse)]), validation_mse = unname(mse), stringsAsFactors = FALSE)
        if (!is.null(fit$risk)) {
            row$target_risk <- unname(fit$risk$candidate_risk[names(mse)])
        }
        row
    }))
    structure(list(target_order = target_order, decisions = decisions, candidates = candidates, fits = fits), class = "ridge_sensitivity")
} else {
    args <- mget(c("source_x", "source_y", "target_x", "target_y", "allocations", "target_order", "lambda", "target_parameters"), envir = environment(), inherits = FALSE)
    rs_q7_run(args, validation, uncertainty, sensitivity = TRUE)
}

rs_report <-
function (fit = NULL, profile = NULL, comparison = NULL, digits = 5L, display = interactive(), plots = interactive()) 
{
    args <- mget(c("fit", "profile", "comparison", "digits", "display", "plots"), envir = environment(), inherits = FALSE)
    rs_q7_reporting(args, "report")
}

rs_audit <-
function (fit = NULL, profile = NULL, comparison = NULL, seed = NULL) 
{
    args <- mget(c("fit", "profile", "comparison", "seed"), envir = environment(), inherits = FALSE)
    rs_q7_reporting(args, "audit")
}

# D1 optional reporting integration
rs_d1_original_report <- rs_report
rs_d1_original_audit <- rs_audit

rs_report <- function(
  fit = NULL, profile = NULL, comparison = NULL,
  digits = 5L, display = interactive(),
  plots = interactive(), stability = NULL
) {
  if (is.null(stability)) {
    return(rs_d1_original_report(
      fit, profile, comparison, digits, display, plots
    ))
  }
  if (!inherits(stability, 'ridge_stability'))
    stop('Invalid stability object.')
  existing <- NULL
  if (!is.null(fit) || !is.null(profile) ||
      !is.null(comparison)) {
    existing <- rs_d1_original_report(
      fit, profile, comparison, digits, display, plots
    )
  }
  if (isTRUE(display)) print(stability)
  invisible(list(existing = existing,
                 stability = stability))
}

rs_audit <- function(
  fit = NULL, profile = NULL, comparison = NULL,
  seed = NULL, stability = NULL
) {
  if (is.null(stability)) {
    return(rs_d1_original_audit(
      fit, profile, comparison, seed
    ))
  }
  if (!inherits(stability, 'ridge_stability'))
    stop('Invalid stability object.')
  existing <- NULL
  if (!is.null(fit) || !is.null(profile) ||
      !is.null(comparison)) {
    existing <- rs_d1_original_audit(
      fit, profile, comparison, seed
    )
  }
  list(existing = existing,
       mode = stability$mode,
       definitions = stability$definitions,
       thresholds = stability$thresholds,
       rules = stability$rules,
       limitations = stability$limitations,
       comparisons = lapply(
         stability$comparisons, function(z) {
           list(declaration = z$declaration,
                exclusions = z$exclusions,
                matched = z$transition$matched)
         }
       ))
}
