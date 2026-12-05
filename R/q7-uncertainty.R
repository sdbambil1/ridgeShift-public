rs_q7_q5 <- local({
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
    validate_d <- function(d) {
        d <- as.matrix(d)
        if (!is.numeric(d) || nrow(d) < 2L || ncol(d) < 1L || any(!is.finite(d))) {
            stop("Paired improvements require finite numeric observations")
        }
        d
    }
    validate_losses <- function(losses) {
        losses <- as.matrix(losses)
        if (!is.numeric(losses) || nrow(losses) < 2L || !identical(colnames(losses), candidates) || any(!is.finite(losses)) || any(losses < 0)) {
            stop("Losses require finite nonnegative A-E columns")
        }
        losses
    }
    improvements <- function(losses) {
        losses <- validate_losses(losses)
        d <- sweep(-losses[, updates, drop = FALSE], 1L, losses[, "A"], FUN = "+")
        colnames(d) <- updates
        d
    }
    iid_covariance <- function(d) {
        d <- validate_d(d)
        stats::cov(d)/nrow(d)
    }
    validate_time <- function(time, n) {
        if (!is.numeric(time) || length(time) != n || any(!is.finite(time))) {
            stop("Invalid chronological identifiers")
        }
        gaps <- diff(time)
        if (any(gaps <= 0)) {
            stop("Temporal identifiers must be strictly increasing")
        }
        if (length(gaps) > 1L && !near(gaps, rep(gaps[1L], length(gaps)))) {
            stop("Irregular observation times unsupported by this HAC prototype")
        }
        invisible(TRUE)
    }
    valid_integer <- function(x, minimum, maximum) {
        is.numeric(x) && length(x) == 1L && is.finite(x) && x == floor(x) && x >= minimum && x <= maximum
    }
    covariance_guard <- function(V) {
        V <- (V + t(V))/2
        if (any(!is.finite(V))) {
            stop("Nonfinite covariance estimate")
        }
        eig <- eigen(V, symmetric = TRUE, only.values = TRUE)$values
        bound <- 100 * .Machine$double.eps * max(.Machine$double.xmin, max(abs(V))) * nrow(V)
        if (min(eig) < -bound) {
            stop("Materially non-positive-semidefinite covariance")
        }
        diagonal <- diag(V)
        diagonal[diagonal < 0 & diagonal >= -bound] <- 0
        diag(V) <- diagonal
        V
    }
    hac_covariance <- function(d, lag, time) {
        d <- validate_d(d)
        n <- nrow(d)
        validate_time(time, n)
        if (!valid_integer(lag, 0L, n - 1L)) {
            stop("HAC lag must be an integer in 0:(n-1)")
        }
        lag <- as.integer(lag)
        u <- sweep(d, 2L, colMeans(d), "-")
        gamma0 <- crossprod(u)/n
        omega <- gamma0
        autocovariances <- list(lag0 = gamma0)
        if (lag > 0L) {
            for (h in seq_len(lag)) {
                gamma_h <- crossprod(u[(h + 1L):n, , drop = FALSE], u[seq_len(n - h), , drop = FALSE])/n
                weight <- 1 - h/(lag + 1)
                omega <- omega + weight * (gamma_h + t(gamma_h))
                autocovariances[[paste0("lag", h)]] <- gamma_h
            }
        }
        V <- covariance_guard(omega/(n - 1))
        gamma_diagonal <- diag(gamma0)
        omega_diagonal <- diag(omega)
        ess <- rep(NA_real_, ncol(d))
        usable <- gamma_diagonal > 0 & omega_diagonal > 0
        ess[usable] <- n * gamma_diagonal[usable]/omega_diagonal[usable]
        names(ess) <- colnames(d)
        list(covariance = V, long_run_covariance = omega, autocovariances = autocovariances, lag = lag, weights = if (lag > 0L) {
            1 - seq_len(lag)/(lag + 1)
        } else {
            numeric()
        }, effective_n = ess, n = n, finite_sample_multiplier = n/(n - 1), limitations = c(if (n < 30L) {
            "Short validation sample"
        }, if (lag > floor(n/4)) {
            "Bandwidth large relative to sample"
        }, if (any(!usable)) {
            "Degenerate or undefined effective sample size"
        }))
    }
    validate_groups <- function(groups, n) {
        if (!is.atomic(groups) || length(groups) != n || anyNA(groups) || any(!nzchar(as.character(groups)))) {
            stop("Invalid cluster identifiers")
        }
        groups <- as.character(groups)
        if (length(unique(groups)) < 2L) {
            stop("At least two clusters are required")
        }
        groups
    }
    cluster_covariance <- function(d, groups) {
        d <- validate_d(d)
        n <- nrow(d)
        groups <- validate_groups(groups, n)
        G <- length(unique(groups))
        u <- sweep(d, 2L, colMeans(d), "-")
        sums <- rowsum(u, groups, reorder = FALSE)
        V <- covariance_guard(G/(G - 1) * crossprod(sums)/n^2)
        sizes <- table(groups)
        list(covariance = V, cluster_sums = sums, cluster_sizes = sizes, clusters = G, n = n, correction = G/(G - 1), maximum_cluster_share = max(sizes)/n, limitations = c(if (G < 20L) {
            "Few-cluster caution; not an inferential guarantee"
        }, if (max(sizes)/n > 0.25) {
            "Dominant cluster caution"
        }))
    }
    standard_errors <- function(V) {
        V <- covariance_guard(V)
        sqrt(diag(V))
    }
    hac_matrix_reference <- function(d, lag) {
        d <- validate_d(d)
        n <- nrow(d)
        u <- sweep(d, 2L, colMeans(d), "-")
        distance <- abs(outer(seq_len(n), seq_len(n), "-"))
        weights <- pmax(1 - distance/(lag + 1), 0)
        crossprod(u, weights %*% u)/(n * (n - 1))
    }
    cluster_matrix_reference <- function(d, groups) {
        d <- validate_d(d)
        n <- nrow(d)
        groups <- validate_groups(groups, n)
        G <- length(unique(groups))
        u <- sweep(d, 2L, colMeans(d), "-")
        membership <- outer(groups, groups, "==") * 1
        G/(G - 1) * crossprod(u, membership %*% u)/n^2
    }
    environment()
})

rs_uncertainty <-
function (method = c("iid", "hac", "cluster"), lag = NULL, time = NULL, groups = NULL, experimental_G = FALSE) 
{
    method <- match.arg(method)
    stopifnot(is.logical(experimental_G), length(experimental_G) == 1L, !is.na(experimental_G))
    if (method == "hac") {
        if (!is.numeric(lag) || length(lag) != 1L || !is.finite(lag) || lag < 0 || lag != floor(lag)) 
            stop("Supply an explicit nonnegative integer HAC lag.")
    }
    else if (!is.null(lag) || !is.null(time)) {
        stop("lag and time are applicable only to HAC.")
    }
    if (method != "cluster" && !is.null(groups)) 
        stop("groups are applicable only to cluster covariance.")
    structure(list(method = method, lag = lag, time = time, groups = groups, experimental_G = experimental_G), class = "ridgeShift_uncertainty")
}

rs_q7_uncertainty <-
function (fit, cfg, meta, n) 
{
    if (is.null(cfg)) 
        return(NULL)
    stopifnot(inherits(cfg, "ridgeShift_uncertainty"))
    do.call(rs_uncertainty, unclass(cfg))
    d <- rs_q7_q5$improvements(fit$validation_losses)
    index <- fit$validation
    time <- groups <- details <- NULL
    if (cfg$method == "iid") {
        V <- rs_q7_q5$iid_covariance(d)
    }
    else if (cfg$method == "hac") {
        time <- if (is.null(cfg$time)) 
            meta$time
        else cfg$time
        if (length(time) != n) 
            stop("HAC time must align with complete target rows.")
        time <- time[index]
        details <- rs_q7_q5$hac_covariance(d, cfg$lag, time)
        V <- details$covariance
    }
    else {
        groups <- if (is.null(cfg$groups)) 
            meta$groups
        else cfg$groups
        if (length(groups) != n) 
            stop("Cluster groups must align with complete target rows.")
        groups <- groups[index]
        details <- rs_q7_q5$cluster_covariance(d, groups)
        V <- details$covariance
    }
    stopifnot(is.matrix(V), identical(dim(V), c(4L, 4L)), all(is.finite(V)), all(diag(V) >= 0))
    mu <- colMeans(d)
    se <- sqrt(diag(V))
    names(mu) <- names(se) <- LETTERS[2:5]
    experimental <- NULL
    if (cfg$experimental_G) {
        best <- fit$decisions$G$best_update
        experimental <- list(selected = if (mu[[best]] > se[[best]]) best else "A", best_update = best, mean_improvement = mu[[best]], standard_error = se[[best]], threshold = se[[best]], covariance_method = cfg$method, experimental = TRUE, formal_hypothesis_test = FALSE)
    }
    list(method = cfg$method, mean_improvement = mu, covariance = V, standard_errors = se, lag = cfg$lag, time = time, groups = groups, details = details, default_G = fit$decisions$G, experimental_G = experimental, limitations = c("Conditional on fitted candidates and realized validation losses.", "Does not correct selection-induced optimism.", if (cfg$method == "hac") "Ordered dependence, bandwidth and sample-size assumptions apply.", if (cfg$method == "cluster") "Requires sufficiently independent clusters; few clusters may be unreliable."))
}
