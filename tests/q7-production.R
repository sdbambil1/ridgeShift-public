local({
test <-
function () 
{
    library(ridgeShift)
    RNGkind("L'Ecuyer-CMRG", "Inversion", "Rejection")
    set.seed(2001L)
    assertions <- 0L
    ok <- function(x, name) {
        if (!isTRUE(x)) 
            stop(name, call. = FALSE)
        assertions <<- assertions + 1L
        cat("PASS:", name, "\n")
    }
    near <- function(x, y) {
        isTRUE(all.equal(x, y, tolerance = 1e-08))
    }
    reject <- function(f, name) {
        old <- get(".Random.seed", .GlobalEnv)
        result <- tryCatch(f(), error = function(e) e)
        ok(inherits(result, "error") && identical(old, get(".Random.seed", .GlobalEnv)), name)
    }
    S <- matrix(stats::rnorm(60 * 5), 60, 5)
    T <- matrix(stats::rnorm(48 * 5), 48, 5)
    colnames(S) <- colnames(T) <- paste0("x", 1:5)
    sy <- S[, 1] + stats::rnorm(60)
    ty <- T[, 1] + stats::rnorm(48)
    args <- list(source_x = S, source_y = sy, target_x = T, target_y = ty, target_order = seq_len(48), lambda = c(0.001, 0.01, 0.1, 1), allocation = 0.5)
    run <- function(validation = NULL, uncertainty = NULL, arguments = args) {
        do.call(rs_update, c(arguments, list(validation = validation, uncertainty = uncertainty)))
    }
    plain <- run()
    ok(inherits(plain, "ridge_shift") && is.null(plain$q7), "Legacy fitted-object schema")
    explicit <- rs_validation(source = list(fold_id = rep(1:5, length.out = 60)), pooled = list(fold_id = rep(1:5, length.out = 84)), target = list(fold_id = rep(1:5, length.out = 24)))
    fit <- run(explicit, rs_uncertainty("iid", experimental_G = TRUE))
    d <- fit$validation_losses[, "A"] - fit$validation_losses[, LETTERS[2:5], drop = FALSE]
    ok(near(fit$q7$uncertainty$covariance, stats::cov(d)/nrow(d)), "Independent IID covariance")
    ok(identical(fit$decisions$G, fit$q7$uncertainty$default_G), "Default G preserved")
    changed <- args
    changed$target_y[25:48] <- changed$target_y[25:48] + 10
    altered <- run(explicit, arguments = changed)
    ok(identical(fit$coefficients, altered$coefficients) && identical(fit$selected_penalties, altered$selected_penalties) && identical(fit$tuning, altered$tuning) && identical(fit$validation_predictions, altered$validation_predictions) && !identical(fit$validation_losses, altered$validation_losses), "Validation outcome isolation")
    full <- explicit
    full$audit <- "full"
    full_fit <- run(full)
    ok(identical(fit$tuning, full_fit$tuning), "Compact and full tuning equivalence")
    custom <- explicit
    custom$target <- list(splits = list(list(train = 1:12, assess = 13:18), list(train = 1:18, assess = 19:24)))
    ok(inherits(run(custom), "ridge_shift"), "Partial custom assessment coverage")
    sm <- list(time = 1:60, label_available = 1:60, predictor_available = 1:60)
    tm <- list(time = 61:108, label_available = 61:108, predictor_available = 61:108)
    chronological <- rs_validation(source = list(method = "chronological", initial = 20L, horizon = 5L, step = 5L), pooled = list(method = "chronological", initial = 30L, horizon = 6L, step = 6L), target = list(method = "chronological", initial = 10L, horizon = 3L, step = 3L, window = 10L), source_meta = sm, target_meta = tm, partition_mode = "chronological")
    h <- run(chronological, rs_uncertainty("hac", lag = 2L))
    dh <- h$validation_losses[, "A"] - h$validation_losses[, LETTERS[2:5], drop = FALSE]
    u <- sweep(dh, 2L, colMeans(dh), "-")
    n <- nrow(u)
    distance <- abs(outer(seq_len(n), seq_len(n), "-"))
    W <- pmax(1 - distance/3, 0)
    expected_hac <- crossprod(u, W %*% u)/(n * (n - 1))
    ok(near(unname(h$q7$uncertainty$covariance), unname(expected_hac)), "Independent Bartlett HAC")
    bad <- chronological
    bad$source_meta$label_available[1] <- 1000
    reject(function() run(bad), "Unavailable training labels rejected")
    bad <- chronological
    bad$target_meta$predictor_available[1] <- 1000
    reject(function() run(bad), "Unavailable predictor rejected")
    gs <- rep(paste0("SG", 1:12), each = 5)
    gt <- rep(paste0("TG", 1:8), each = 6)
    grouped <- rs_validation(source = list(method = "grouped", k = 3L), pooled = list(method = "grouped", k = 3L), target = list(method = "grouped", k = 3L), source_meta = list(groups = gs), target_meta = list(groups = gt), partition_mode = "grouped")
    g <- run(grouped, rs_uncertainty("cluster"))
    dg <- g$validation_losses[, "A"] - g$validation_losses[, LETTERS[2:5], drop = FALSE]
    totals <- rowsum(sweep(dg, 2L, colMeans(dg), "-"), gt[g$validation])
    G <- nrow(totals)
    expected_cluster <- G/(G - 1) * crossprod(totals)/nrow(dg)^2
    ok(near(unname(g$q7$uncertainty$covariance), unname(expected_cluster)), "Independent one-way cluster covariance")
    bad <- grouped
    bad$target_meta$groups <- rep("one", 48)
    reject(function() run(bad), "Invalid grouped partition rejected")
    bad <- explicit
    bad$source <- list(splits = list(list(train = 1:30, assess = 25:40), list(train = 31:60, assess = 1:20)))
    reject(function() run(bad), "Training-assessment overlap rejected")
    bad <- explicit
    bad$source_meta$ids <- rep("duplicate", 60)
    reject(function() run(bad), "Duplicate observation IDs rejected")
    reject(function() run(explicit, rs_uncertainty("hac", lag = 100L, time = seq_len(48))), "Invalid HAC lag rejected")
    reject(function() run(explicit, rs_uncertainty("cluster", groups = rep("one", 48))), "One-cluster covariance rejected")
    old <- get(".Random.seed", .GlobalEnv)
    r <- rs_allocation_registry(c(0.25, 0.5, 0.75))
    extended <- rs_allocation_registry(c(0.25, 0.375, 0.5, 0.75), registry = r)
    ok(identical(old, get(".Random.seed", .GlobalEnv)), "Registry construction preserves caller RNG")
    sensitivity <- function(grid, registry) {
        rs_sensitivity(S, sy, T, ty, allocations = grid, target_order = seq_len(48), lambda = args$lambda, validation = rs_validation(randomization = "registry", registry = registry))
    }
    x <- sensitivity(c(0.25, 0.5, 0.75), r)
    y <- sensitivity(c(0.75, 0.5, 0.25), r)
    z <- sensitivity(0.5, r)
    w <- sensitivity(c(0.25, 0.375, 0.5, 0.75), extended)
    focal <- function(profile) {
        i <- which(vapply(profile$fits, function(f) f$allocation == 0.5, logical(1)))
        stopifnot(length(i) == 1L)
        f <- profile$fits[[i]]
        f$q7 <- NULL
        f
    }
    ok(identical(focal(x), focal(y)) && identical(focal(x), focal(z)) && identical(focal(x), focal(w)), "Registry order, removal and extension invariance")
    ok(identical(old, get(".Random.seed", .GlobalEnv)), "Registry fitting preserves caller RNG")
    ok(length(x$q7$tuning_calls) == 7L && sum(vapply(x$q7$tuning_calls, function(z) z$role == "source", logical(1))) == 1L, "Shared source tuning operation count")
    ridge <- getFromNamespace("rs_ridge_path", "ridgeShift")
    xx <- cbind(a = c(-1, -1, 1, 1, -1, -1, 1, 1), b = c(-1, 1, -1, 1, -1, 1, -1, 1), constant = rep(2, 8))
    yy <- 3 + 2 * xx[, 1] - xx[, 2]
    ok(near(drop(ridge(xx, yy, 0.1)), c(3, 2/1.1, -1/1.1, 0)), "Analytical rank-deficient ridge reference")
    reject(function() ridge(xx * 1e+155, yy, 0.1), "Extreme arithmetic rejected")
    bootstrap <- getFromNamespace("rs_q7_bootstrap", "ridgeShift")
    differences <- stats::rnorm(80)
    set.seed(2001L)
    observed <- bootstrap(differences, 999L)
    observed_rng <- get(".Random.seed", .GlobalEnv)
    set.seed(2001L)
    index <- matrix(sample.int(80L, 80L * 999L, replace = TRUE), nrow = 80L)
    draws <- matrix(differences[index], nrow = 80L)
    means <- colMeans(draws)
    centered <- sweep(draws, 2L, means, "-")
    sd <- sqrt(colSums(centered * centered)/79)
    valid <- is.finite(sd) & sd > 0
    tstar <- rep(NA_real_, 999L)
    tstar[valid] <- (means[valid] - mean(differences))/(sd[valid]/sqrt(80))
    ok(identical(observed$statistics, tstar) && identical(observed$valid, valid) && identical(observed_rng, get(".Random.seed", .GlobalEnv)), "Batched bootstrap exact statistics, validity and RNG")
    audit <- rs_audit(fit = fit)
    report_args <- list(fit = fit)
    available <- names(formals(rs_report))
    if ("display" %in% available) 
        report_args$display <- FALSE
    if ("plots" %in% available) 
        report_args$plots <- FALSE
    if ("plot" %in% available) 
        report_args$plot <- FALSE
    report <- do.call(rs_report, report_args)
    ok(!is.null(attr(audit, "ridgeShift_Q7")), "Expanded audit metadata")
    ok(!is.null(attr(report, "ridgeShift_Q7")), "Expanded reporting metadata")
    ok(identical(unserialize(serialize(fit, NULL, version = 3)), fit), "Configured fitted-object serialization")
    cat("Q7_ASSERTIONS:", assertions, "\n", sep = "")
    invisible(assertions)
}
test()
})
