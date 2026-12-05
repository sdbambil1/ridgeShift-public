rs_q7_q4 <- local({
    TOL <- 1e-08
    SEED <- 2001L
    candidates <- LETTERS[1:5]
    updates <- LETTERS[2:5]
    check <- function(x, msg) {
        if (!isTRUE(x)) 
            stop(msg, call. = FALSE)
        invisible(TRUE)
    }
    near <- function(x, y, tol = TOL) {
        identical(dim(x), dim(y)) && length(x) == length(y) && all(is.finite(x)) && all(is.finite(y)) && all(abs(x - y) <= tol * pmax(1, abs(x), abs(y)))
    }
    ridge_path <- function(x, y, lambda) rs_ridge_path(x, y, lambda)
    get_rng <- function() rs_q7_get_rng()
    integer_scalar <- function(x, minimum = 1L) {
        is.numeric(x) && length(x) == 1L && is.finite(x) && x >= minimum && x <= .Machine$integer.max && x == floor(x)
    }
    valid_indices <- function(x, n, minimum = 1L) {
        is.numeric(x) && length(x) >= minimum && all(is.finite(x)) && all(x == floor(x)) && all(x >= 1 & x <= n) && !anyDuplicated(x)
    }
    valid_ids <- function(ids, n) {
        is.character(ids) && length(ids) == n && !anyNA(ids) && all(nzchar(ids)) && !anyDuplicated(ids)
    }
    validate_plan <- function(plan) {
        if (!is.list(plan)) {
            stop("Validation plan must be a list")
        }
        if (!integer_scalar(plan$n, 3L)) {
            stop("Invalid observation count")
        }
        n <- as.integer(plan$n)
        if (!valid_ids(plan$ids, n)) {
            stop("Invalid or duplicate observation identifiers")
        }
        if (!is.list(plan$splits) || length(plan$splits) < 2L) {
            stop("At least two nonempty resamples are required")
        }
        if (!identical(plan$aggregation, "assessment_occurrence_weighted_MSE")) {
            stop("Unsupported tuning aggregation")
        }
        if (!plan$method %in% c("kfold", "custom", "grouped", "expanding", "sliding")) {
            stop("Unsupported validation method")
        }
        groups <- plan$groups
        if (!is.null(groups)) {
            if (length(groups) != n || anyNA(groups) || any(!nzchar(as.character(groups)))) {
                stop("Missing or incompatible group identifiers")
            }
            groups <- as.character(groups)
            if (length(unique(groups)) < 2L) {
                stop("Too few distinct groups")
            }
        }
        if (plan$method == "grouped" && is.null(groups)) {
            stop("Grouped plan requires group identifiers")
        }
        time <- plan$time
        decision_time <- plan$decision_time
        label_available <- plan$label_available
        predictor_available <- plan$predictor_available
        gap <- plan$gap
        temporal <- !is.null(time)
        if (plan$method %in% c("expanding", "sliding") && !temporal) {
            stop("Chronological plan requires temporal metadata")
        }
        if (temporal) {
            fields <- list(time, decision_time, label_available, predictor_available)
            if (!all(vapply(fields, function(x) {
                is.numeric(x) && length(x) == n && all(is.finite(x))
            }, logical(1L)))) {
                stop("Invalid information-availability metadata")
            }
            if (!is.numeric(gap) || length(gap) != 1L || !is.finite(gap) || gap < 0) {
                stop("Invalid temporal gap")
            }
            if (any(predictor_available > decision_time)) {
                stop("Predictors unavailable at their decision time")
            }
            if (any(decision_time < time) || any(label_available < time)) {
                stop("Inconsistent temporal information metadata")
            }
        }
        coverage <- integer(n)
        for (b in seq_along(plan$splits)) {
            split <- plan$splits[[b]]
            tr <- split$train
            va <- split$assess
            if (!valid_indices(tr, n, 2L) || !valid_indices(va, n, 1L)) {
                stop("Invalid training or assessment indices")
            }
            if (length(intersect(tr, va))) {
                stop("Training-assessment overlap")
            }
            if (!is.null(groups) && length(intersect(groups[tr], groups[va]))) {
                stop("Group leakage")
            }
            if (temporal) {
                origin <- min(decision_time[va])
                if (max(time[tr]) + gap >= min(time[va])) {
                  stop("Training observation violates temporal gap")
                }
                if (any(label_available[tr] >= origin)) {
                  stop("Training labels unavailable at assessment origin")
                }
                if (any(predictor_available[tr] > origin)) {
                  stop("Training predictors unavailable at assessment origin")
                }
            }
            coverage[va] <- coverage[va] + 1L
        }
        if (plan$method %in% c("kfold", "grouped")) {
            if (!all(coverage == 1L)) {
                stop("K-fold assessment must cover each row once")
            }
            for (split in plan$splits) {
                if (!setequal(split$train, setdiff(seq_len(n), split$assess))) {
                  stop("K-fold training must complement assessment")
                }
            }
            if (!is.null(plan$fold_id)) {
                id <- plan$fold_id
                if (!is.numeric(id) || length(id) != n || anyNA(id) || !all(id == floor(id)) || !identical(sort(unique(as.integer(id))), seq_along(plan$splits))) {
                  stop("Invalid compact fold representation")
                }
                for (b in seq_along(plan$splits)) {
                  if (!setequal(which(id == b), plan$splits[[b]]$assess)) {
                    stop("Fold vector and explicit indices disagree")
                  }
                }
            }
        }
        list(n = n, resamples = length(plan$splits), assessed_occurrences = sum(coverage), unique_assessed = sum(coverage > 0L), coverage = coverage, training_sizes = vapply(plan$splits, function(s) length(s$train), integer(1L)), assessment_sizes = vapply(plan$splits, function(s) length(s$assess), integer(1L)))
    }
    make_plan <- function(ids, splits, method = "custom", fold_id = NULL, groups = NULL, time = NULL, decision_time = NULL, label_available = NULL, predictor_available = NULL, gap = 0, metadata = list()) {
        plan <- list(schema_version = 1L, n = length(ids), ids = ids, method = method, splits = splits, fold_id = fold_id, groups = groups, time = time, decision_time = decision_time, label_available = label_available, predictor_available = predictor_available, gap = gap, aggregation = "assessment_occurrence_weighted_MSE", metadata = metadata)
        validate_plan(plan)
        plan
    }
    fold_plan <- function(ids, fold_id, groups = NULL) {
        n <- length(ids)
        if (!is.numeric(fold_id) || length(fold_id) != n || anyNA(fold_id) || any(!is.finite(fold_id)) || any(fold_id != floor(fold_id)) || any(fold_id < 1) || max(fold_id) > n) {
            stop("Invalid fold identifiers")
        }
        labels <- sort(unique(as.integer(fold_id)))
        if (length(labels) < 2L || !identical(labels, seq_along(labels))) {
            stop("Fold identifiers must be consecutive positive integers")
        }
        splits <- lapply(labels, function(k) {
            list(train = which(fold_id != k), assess = which(fold_id == k))
        })
        make_plan(ids = ids, splits = splits, method = if (is.null(groups)) {
            "kfold"
        }
        else {
            "grouped"
        }, fold_id = as.integer(fold_id), groups = groups)
    }
    group_plan <- function(ids, groups, k = 3L, random = FALSE) {
        if (length(groups) != length(ids) || anyNA(groups) || any(!nzchar(as.character(groups)))) {
            stop("Invalid group identifiers")
        }
        g <- unique(as.character(groups))
        if (!integer_scalar(k, 2L) || length(g) < k) {
            stop("Insufficient distinct groups for requested folds")
        }
        if (isTRUE(random)) {
            g <- g[sample.int(length(g))]
        }
        assignment <- stats::setNames(rep(seq_len(k), length.out = length(g)), g)
        fold_plan(ids, unname(assignment[as.character(groups)]), groups = groups)
    }
    chronological_plan <- function(ids, time, label_available, predictor_available, decision_time = time, initial, horizon, step = horizon, gap = 0, window = NULL) {
        n <- length(ids)
        stopifnot(integer_scalar(initial, 2L), integer_scalar(horizon), integer_scalar(step), initial + horizon <= n, length(time) == n, length(label_available) == n, length(predictor_available) == n, length(decision_time) == n, all(is.finite(c(time, label_available, predictor_available, decision_time))), !is.unsorted(time, strictly = TRUE))
        if (!is.null(window)) {
            stopifnot(integer_scalar(window, 2L), window >= initial)
        }
        starts <- seq.int(initial + 1L, n - horizon + 1L, by = step)
        splits <- list()
        for (start in starts) {
            assessment <- seq.int(start, start + horizon - 1L)
            origin <- min(decision_time[assessment])
            training <- which(time + gap < min(time[assessment]) & label_available < origin & predictor_available <= origin)
            if (!is.null(window)) {
                training <- utils::tail(training, window)
            }
            if (length(training) < initial) {
                next
            }
            splits[[length(splits) + 1L]] <- list(train = training, assess = assessment)
        }
        make_plan(ids = ids, splits = splits, method = if (is.null(window)) {
            "expanding"
        }
        else {
            "sliding"
        }, time = time, decision_time = decision_time, label_available = label_available, predictor_available = predictor_available, gap = gap, metadata = list(initial = initial, horizon = horizon, step = step, window = window, incomplete_final_window = "discard", minimum_resamples = 2L))
    }
    outer_partition <- function(source_ids, target_ids, adaptation, validation, mode = "ordinary", source_groups = NULL, target_groups = NULL, source_time = NULL, target_time = NULL, source_label_available = NULL, target_label_available = NULL, target_decision_time = target_time) {
        m <- length(target_ids)
        stopifnot(valid_ids(source_ids, length(source_ids)), valid_ids(target_ids, m), !length(intersect(source_ids, target_ids)), valid_indices(adaptation, m, 2L), valid_indices(validation, m, 2L), !length(intersect(adaptation, validation)), setequal(c(adaptation, validation), seq_len(m)))
        if (mode == "grouped") {
            stopifnot(length(source_groups) == length(source_ids), length(target_groups) == m, !anyNA(c(source_groups, target_groups)))
            fitted_groups <- unique(c(source_groups, target_groups[adaptation]))
            if (length(intersect(fitted_groups, target_groups[validation]))) {
                stop("Outer validation groups appear in fitting data")
            }
        }
        if (mode == "chronological") {
            stopifnot(length(source_time) == length(source_ids), length(target_time) == m, length(source_label_available) == length(source_ids), length(target_label_available) == m, length(target_decision_time) == m)
            origin <- min(target_decision_time[validation])
            if (max(c(source_time, target_time[adaptation])) >= min(target_time[validation]) || max(c(source_label_available, target_label_available[adaptation])) >= origin) {
                stop("Outer validation has future-informed fitting data")
            }
        }
        list(adaptation = as.integer(adaptation), validation = as.integer(validation), adaptation_ids = target_ids[adaptation], validation_ids = target_ids[validation], mode = mode)
    }
    tune_plan <- function(x, y, lambda, plan) {
        contract <- validate_plan(plan)
        stopifnot(is.matrix(x), nrow(x) == plan$n, length(y) == plan$n, length(lambda) >= 2L, all(is.finite(c(x, y, lambda))), all(lambda > 0))
        records <- vector("list", length(plan$splits))
        for (b in seq_along(plan$splits)) {
            s <- plan$splits[[b]]
            coefficients <- ridge_path(x[s$train, , drop = FALSE], y[s$train], lambda)
            predictions <- cbind(1, x[s$assess, , drop = FALSE]) %*% coefficients
            losses <- (y[s$assess] - predictions)^2
            records[[b]] <- list(train = s$train, assess = s$assess, train_ids = plan$ids[s$train], assess_ids = plan$ids[s$assess], coefficients = coefficients, predictions = predictions, losses = losses)
        }
        if (all(contract$coverage == 1L)) {
            errors <- matrix(NA_real_, nrow(x), length(lambda))
            for (r in records) {
                errors[r$assess, ] <- r$losses
            }
        }
        else {
            errors <- do.call(rbind, lapply(records, function(r) r$losses))
        }
        stopifnot(all(is.finite(errors)), nrow(errors) == contract$assessed_occurrences)
        mse <- colMeans(errors)
        list(index = which.min(mse), mse = mse, fold_id = plan$fold_id, records = records, contract = contract, assessed_losses = errors)
    }
    qr_ridge_path <- function(x, y, lambda) {
        n <- nrow(x)
        p <- ncol(x)
        design <- cbind(1, x)
        result <- matrix(NA_real_, p + 1L, length(lambda))
        for (j in seq_along(lambda)) {
            penalty_rows <- cbind(rep(0, p), sqrt(n * lambda[j]) * diag(p))
            augmented_x <- rbind(design, penalty_rows)
            augmented_y <- c(y, rep(0, p))
            result[, j] <- qr.solve(augmented_x, augmented_y, tol = 1e-12)
        }
        result
    }
    independent_tuning <- function(x, y, lambda, plan) {
        records <- lapply(plan$splits, function(s) {
            coefficients <- qr_ridge_path(x[s$train, , drop = FALSE], y[s$train], lambda)
            predictions <- cbind(1, x[s$assess, , drop = FALSE]) %*% coefficients
            errors <- sweep(predictions, 1L, y[s$assess], FUN = "-")^2
            list(train = s$train, assess = s$assess, coefficients = coefficients, predictions = predictions, losses = errors)
        })
        count <- sum(vapply(records, function(r) nrow(r$losses), integer(1L)))
        score <- Reduce("+", lapply(records, function(r) colSums(r$losses)))/count
        list(index = which.min(score), mse = score, records = records, occurrences = count)
    }
    environment()
})

rs_validation <-
function (source = NULL, pooled = NULL, target = NULL, partitions = NULL, source_meta = list(), target_meta = list(), partition_mode = c("ordinary", "chronological", "grouped"), randomization = c("sequential", "registry"), registry = NULL, audit = c("compact", "full")) 
{
    partition_mode <- match.arg(partition_mode)
    randomization <- match.arg(randomization)
    audit <- match.arg(audit)
    stopifnot(is.list(source_meta), is.list(target_meta))
    if (!is.null(partitions) && !is.list(partitions)) 
        stop("partitions must be allocation-specific records.")
    if (randomization == "registry") 
        rs_q7_validate_registry(registry)
    else if (!is.null(registry)) 
        stop("A registry requires registry randomization.")
    structure(list(source = source, pooled = pooled, target = target, partitions = partitions, source_meta = source_meta, target_meta = target_meta, partition_mode = partition_mode, randomization = randomization, registry = registry, audit = audit), class = "ridgeShift_validation")
}

rs_q7_metadata <-
function (meta, n, prefix) 
{
    allowed <- c("ids", "time", "groups", "label_available", "predictor_available")
    if (length(setdiff(names(meta), allowed))) 
        stop("Unknown domain metadata field.")
    if (is.null(meta$ids)) 
        meta$ids <- paste0(prefix, seq_len(n))
    if (length(meta$ids) != n || anyNA(meta$ids) || anyDuplicated(meta$ids) || any(!nzchar(as.character(meta$ids)))) 
        stop("Invalid observation identities in ", prefix)
    meta$ids <- as.character(meta$ids)
    for (nm in c("time", "label_available", "predictor_available")) {
        z <- meta[[nm]]
        if (!is.null(z) && (!is.numeric(z) || !is.null(dim(z)) || length(z) != n || any(!is.finite(z)))) 
            stop("Invalid ", prefix, " ", nm)
    }
    if (!is.null(meta$groups)) {
        if (length(meta$groups) != n || anyNA(meta$groups) || any(!nzchar(as.character(meta$groups)))) 
            stop("Invalid ", prefix, " group identities")
        meta$groups <- as.character(meta$groups)
    }
    meta
}

rs_q7_temporal <-
function (meta) 
{
    required <- c("time", "label_available", "predictor_available")
    if (!all(required %in% names(meta)) || any(vapply(meta[required], is.null, logical(1)))) 
        stop("Temporal validation requires complete availability metadata.")
    if (any(meta$predictor_available > meta$time)) 
        stop("Predictors were unavailable at their decision time.")
}

rs_q7_plan <-
function (spec, meta, role, draw) 
{
    if (is.null(spec)) 
        spec <- list(method = "ordinary")
    if (!is.list(spec)) 
        stop(role, ": validation specification must be a list.")
    method <- if (is.null(spec$method)) 
        "ordinary"
    else spec$method
    gap <- if (is.null(spec$gap)) 
        0
    else spec$gap
    restriction <- if (is.null(spec$restriction)) 
        "ordinary"
    else spec$restriction
    if (!is.null(spec$plan)) {
        plan <- spec$plan
    }
    else if (!is.null(spec$fold_id)) {
        plan <- rs_q7_q4$fold_plan(meta$ids, spec$fold_id)
    }
    else if (!is.null(spec$splits)) {
        plan <- rs_q7_q4$make_plan(meta$ids, spec$splits, method = "custom")
    }
    else if (identical(method, "ordinary")) {
        n <- length(meta$ids)
        k <- if (is.null(spec$k)) 
            5L
        else spec$k
        if (!is.numeric(k) || length(k) != 1L || !is.finite(k) || k != floor(k) || k < 2L || k > n) 
            stop(role, ": invalid fold count.")
        f <- integer(n)
        f[draw(n)] <- rep(seq_len(k), length.out = n)
        plan <- rs_q7_q4$fold_plan(meta$ids, f)
    }
    else if (identical(method, "grouped")) {
        if (is.null(meta$groups)) 
            stop(role, ": groups are required.")
        k <- if (is.null(spec$k)) 
            5L
        else spec$k
        plan <- rs_q7_q4$group_plan(meta$ids, meta$groups, k = k)
        restriction <- "grouped"
    }
    else if (identical(method, "chronological")) {
        rs_q7_temporal(meta)
        args <- list(ids = meta$ids, time = meta$time, label_available = meta$label_available, predictor_available = meta$predictor_available, initial = spec$initial, horizon = spec$horizon, gap = gap)
        for (nm in c("step", "window")) {
            if (!is.null(spec[[nm]])) 
                args[[nm]] <- spec[[nm]]
        }
        plan <- do.call(rs_q7_q4$chronological_plan, args)
        restriction <- "chronological"
    }
    else {
        stop(role, ": unsupported validation method.")
    }
    if (!identical(as.character(plan$ids), meta$ids)) 
        stop(role, ": observation identities do not match.")
    contract <- rs_q7_q4$validate_plan(plan)
    if (!restriction %in% c("ordinary", "chronological", "grouped")) 
        stop("Unsupported validation restriction.")
    if (restriction == "grouped") {
        if (is.null(meta$groups) || length(unique(meta$groups)) < 2L) 
            stop(role, ": insufficient groups.")
        for (s in plan$splits) {
            if (length(intersect(meta$groups[s$train], meta$groups[s$assess]))) 
                stop(role, ": group leakage.")
        }
    }
    if (restriction == "chronological") {
        rs_q7_temporal(meta)
        if (length(gap) != 1L || !is.finite(gap) || gap < 0) 
            stop("Invalid temporal gap.")
        for (s in plan$splits) {
            origin <- min(meta$time[s$assess])
            if (any(meta$time[s$train] + gap >= origin)) 
                stop(role, ": future-informed training.")
            if (any(meta$label_available[s$train] >= origin)) 
                stop(role, ": unavailable training labels.")
            if (any(meta$predictor_available[s$train] > origin)) 
                stop(role, ": unavailable training predictors.")
        }
    }
    list(plan = plan, metadata = meta, restriction = restriction, gap = gap, coverage = contract$coverage, assessed_occurrences = contract$assessed_occurrences)
}

rs_q7_record <-
function (records, allocation) 
{
    values <- vapply(records, function(z) as.numeric(z$allocation), numeric(1))
    records[[rs_q7_match(allocation, values)]]
}

rs_q7_specification <-
function (spec, allocation) 
{
    if (is.null(spec)) 
        return(NULL)
    if (length(spec) && all(vapply(spec, function(z) is.list(z) && !is.null(z$allocation) && !is.null(z$plan), logical(1)))) {
        return(rs_q7_record(spec, allocation)$plan)
    }
    spec
}
