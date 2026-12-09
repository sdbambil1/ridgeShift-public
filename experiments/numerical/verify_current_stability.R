run <-
function () 
{
    args <- commandArgs(TRUE)
    root <- args[1L]
    out <- args[2L]
    python <- args[3L]
    archive <- file.path(root, "outputs/ridgeShift-release-0.4.2-final", "ridgeShift_0.4.2.tar.gz")
    evidence_path <- file.path(root, "outputs/ridgeShift_Q6_Evidence.rds")
    driver_path <- file.path(root, "scripts/ridgeShift_Q6_Investigation.R")
    stopifnot(requireNamespace("digest", quietly = TRUE))
    sha <- function(path) {
        digest::digest(file = path, algo = "sha256", serialize = FALSE)
    }
    stopifnot(sha(archive) == "7ffa59ce172a64c0f6f42bbc2fed842ac3e86cee2d25f33d19ace3bef0b0831b", sha(evidence_path) == "cbd8050ef862e786b5b768b7a5395eae868db7e052967919949dcae72b7e1ae8", sha(driver_path) == "ae2649a016e134c167d59e5843b02292b1192e31f330937278a24fbb4712c791")
    work <- tempfile("ridgeShift-current-verification-")
    stopifnot(dir.create(work))
    on.exit(unlink(work, recursive = TRUE, force = TRUE), add = TRUE)
    lib <- file.path(work, "library")
    dir.create(lib)
    .libPaths(unique(c(lib, file.path(dirname(archive), "isolated-library"), .libPaths())))
    stopifnot(!"ridgeShift" %in% loadedNamespaces())
    utils::install.packages(archive, repos = NULL, type = "source", lib = lib, dependencies = FALSE)
    ns <- loadNamespace("ridgeShift", lib.loc = lib)
    stopifnot(as.character(getNamespaceVersion(ns)) == "0.4.2", normalizePath(getNamespaceInfo(ns, "path")) == normalizePath(file.path(lib, "ridgeShift")))
    ridge <- get("rs_ridge_path", ns, inherits = FALSE)
    stopifnot(grepl("Unsupported numerical scale in ridge factorization", paste(deparse(base::body(ridge)), collapse = " "), fixed = TRUE))
    cat("PASS: Active 0.4.2 solver authenticated.\n")
    evidence <- readRDS(evidence_path)
    qualified <- evidence$summaries$conditioning
    qualified <- qualified[qualified$disposition == "QUALIFIED_NUMERICAL_DISCREPANCY", , drop = FALSE]
    stopifnot(nrow(qualified) == 3L, all(qualified$lambda == 1e-12))
    lines <- readLines(driver_path, warn = FALSE)
    helpers <- new.env(parent = globalenv())
    recover <- function(name) {
        pattern <- paste0("^\\s*", name, "\\s*<-\\s*function\\s*\\(")
        indices <- grep(pattern, lines, perl = TRUE)
        stopifnot(length(indices) == 1L)
        start <- indices[1L]
        for (end in seq.int(start, length(lines))) {
            parsed <- tryCatch(parse(text = lines[start:end], keep.source = FALSE), error = function(e) NULL)
            if (!is.null(parsed) && length(parsed) == 1L) {
                expression <- parsed[[1L]]
                stopifnot(identical(expression[[2L]], as.name(name)))
                assign(name, eval(expression[[3L]], envir = helpers), envir = helpers)
                return(invisible(TRUE))
            }
        }
        stop("Unable to recover: ", name)
    }
    for (name in c("centered", "rms", "max_error", "evaluate_solution", "compare_solutions")) {
        recover(name)
    }
    tolerance_line <- unique(grep("^\\s*TOL\\s*<-\\s*[0-9.eE+-]+\\s*$", lines, value = TRUE, perl = TRUE))
    stopifnot(length(tolerance_line) == 1L)
    tolerance <- as.numeric(parse(text = tolerance_line)[[1L]][[3L]])
    stopifnot(tolerance == 1e-08)
    assign("TOL", tolerance, envir = helpers)
    evaluate <- get("evaluate_solution", helpers)
    compare_q6 <- get("compare_solutions", helpers)
    norm2 <- function(x) sqrt(sum(x^2))
    qr_reference <- function(x, y, lambda) {
        n <- nrow(x)
        p <- ncol(x)
        xm <- colMeans(x)
        ym <- mean(y)
        xc <- sweep(x, 2L, xm, "-")
        yc <- y - ym
        A <- rbind(xc, sqrt(n * lambda) * diag(p))
        z <- c(yc, rep(0, p))
        scales <- sqrt(colSums(A^2))
        Aeq <- sweep(A, 2L, scales, "/")
        beta <- drop(qr.coef(qr(Aeq, LAPACK = TRUE), z))/scales
        c(ym - sum(xm * beta), beta)
    }
    backward <- function(x, y, lambda, coef) {
        xc <- sweep(x, 2L, colMeans(x), "-")
        yc <- y - mean(y)
        beta <- coef[-1L]
        penalty <- nrow(x) * lambda
        gradient <- drop(crossprod(xc, drop(xc %*% beta) - yc)) + penalty * beta
        d <- svd(xc, nu = 0L, nv = 0L)$d
        denominator <- (max(d)^2 + penalty) * norm2(beta) + norm2(drop(crossprod(xc, yc)))
        c(absolute_gradient = norm2(gradient), backward_residual = norm2(gradient)/denominator)
    }
    results <- list()
    summaries <- list()
    hex <- function(z) {
        paste(sprintf("%a", z), collapse = " ")
    }
    for (i in seq_len(nrow(qualified))) {
        fixture <- qualified$fixture[i]
        lambda <- qualified$lambda[i]
        stage <- evidence$stages[[paste0("conditioning_", fixture)]]$value
        x <- stage$actual_x
        y <- stage$actual_y
        j <- which(vapply(stage$references, function(z) z$lambda == lambda, logical(1)))
        stopifnot(length(j) == 1L)
        historical <- stage$references[[j]]
        stopifnot(isTRUE(all.equal(compare_q6(historical$production, historical$qr, y), historical$comparison, tolerance = 1e-10)))
        svd_coef <- drop(ridge(x, y, lambda))
        qr_coef <- qr_reference(x, y, lambda)
        stopifnot(all(is.finite(svd_coef)), all(is.finite(qr_coef)))
        q6 <- compare_q6(evaluate(x, y, lambda, svd_coef), historical$qr, y)
        criteria <- c("centered_prediction_relative", "objective_relative", "production_optimality", "reference_optimality")
        stopifnot(all(criteria %in% names(q6)))
        disposition <- if (all(is.finite(q6)) && all(q6[criteria] <= tolerance)) {
            "NUMERICAL_REFERENCE_AGREEMENT"
        }
        else {
            "QUALIFIED_NUMERICAL_DISCREPANCY"
        }
        s <- backward(x, y, lambda, svd_coef)
        q <- backward(x, y, lambda, qr_coef)
        summaries[[fixture]] <- data.frame(fixture = fixture, n = nrow(x), p = ncol(x), lambda = lambda, coefficient_discrepancy = max(abs(svd_coef - qr_coef)), prediction_discrepancy = max(abs(drop(cbind(1, x) %*% (svd_coef - qr_coef)))), SVD_gradient = unname(s[1L]), SVD_backward = unname(s[2L]), QR_gradient = unname(q[1L]), QR_backward = unname(q[2L]), original_disposition = disposition)
        results[[fixture]] <- list(historical_comparison = historical$comparison, current_Q6_comparison = q6, SVD_coefficients = svd_coef, QR_coefficients = qr_coef, SVD_diagnostics = s, QR_diagnostics = q)
        cat("Completed:", fixture, "\n")
        if (fixture == "scale_imbalance") {
            writeLines(apply(cbind(x, y), 1L, hex), file.path(work, "data.txt"))
            writeLines(c(hex(lambda), hex(svd_coef), hex(qr_coef)), file.path(work, "coefficients.txt"))
        }
    }
    comparison_table <- do.call(rbind, summaries)
    utils::write.csv(comparison_table, file.path(out, "current_solver_comparison.csv"), row.names = FALSE)
    print(comparison_table)
    extreme <- evidence$stages[["conditioning_machine_extreme"]]$value
    penalties <- vapply(extreme$references, function(z) z$lambda, numeric(1))
    extreme_table <- do.call(rbind, lapply(penalties, function(lambda) {
        status <- tryCatch({
            value <- ridge(extreme$actual_x, extreme$actual_y, lambda)
            list(rejected = FALSE, message = "Numerical result returned.")
        }, error = function(e) {
            list(rejected = TRUE, message = conditionMessage(e))
        })
        data.frame(lambda = lambda, rejected = status$rejected, informative_guard = status$rejected && identical(status$message, "Unsupported numerical scale in ridge factorization."), message = status$message)
    }))
    utils::write.csv(extreme_table, file.path(out, "current_extreme_rejections.csv"), row.names = FALSE)
    print(extreme_table)
    status <- system2(python, c(shQuote(file.path(out, "reference_decimal.py")), shQuote(file.path(work, "data.txt")), shQuote(file.path(work, "coefficients.txt")), shQuote(out)))
    stopifnot(status == 0L)
    accuracy <- utils::read.csv(file.path(out, "current_forward_accuracy.csv"))
    print(accuracy)
    observed <- c(0.6456691768, 2.1830763451e-11, 7.7575077604e-06, 2.6228961048e-16, 4.2902809238e-06, 1.1741643563e-15, 2.7475974699e-12, 1.9158926019e-31)
    reproduced <- unlist(accuracy[c("coefficient_error", "relative_coefficient_error", "prediction_error", "objective_gap")], use.names = FALSE)
    reconciliation <- data.frame(metric = rep(c("coefficient_error", "relative_coefficient_error", "prediction_error", "objective_gap"), each = 2L), method = rep(accuracy$method, 4L), prior_console = observed, current_execution = reproduced, relative_difference = abs(reproduced - observed)/abs(observed))
    utils::write.csv(reconciliation, file.path(out, "current_console_reconciliation.csv"), row.names = FALSE)
    print(reconciliation)
    qr_better <- all(as.numeric(accuracy[2L, -1L]) < as.numeric(accuracy[1L, -1L]))
    register <- data.frame(criterion = c("Authenticated current package", "Original Q6 diagnostic recovery", "Three current numerical comparisons", "Historical qualifications retained", "Three informative extreme rejections", "80 and 110 digit reference", "Equilibrated QR closer in scale fixture"), status = c("PASS", "PASS", "PASS", if (all(comparison_table$original_disposition == "QUALIFIED_NUMERICAL_DISCREPANCY")) "PASS" else "REVIEW", if (all(extreme_table$informative_guard)) "PASS" else "REVIEW", 
        "PASS", if (qr_better) "PASS" else "REVIEW"))
    utils::write.csv(register, file.path(out, "current_acceptance_register.csv"), row.names = FALSE)
    saveRDS(list(package_version = "0.4.2", package_sha256 = sha(archive), historical_evidence_sha256 = sha(evidence_path), historical_driver_sha256 = sha(driver_path), historical_tolerance = tolerance, numerical_results = results, comparison_table = comparison_table, extreme_rejections = extreme_table, forward_accuracy = accuracy, reconciliation = reconciliation, acceptance = register, evidence_type = "Independent targeted reproduction", session = utils::sessionInfo()), file.path(out, "current_numerical_evidence.rds"))
    writeLines(c("Evidence type: Independent targeted reproduction", "Package: authenticated ridgeShift 0.4.2", paste("Package SHA256:", sha(archive)), paste("Q6 evidence SHA256:", sha(evidence_path)), paste("Q6 driver SHA256:", sha(driver_path)), "Original fixture matrices and responses reused.", "Original Q6 acceptance tolerance: 1e-8.", "Python standard-library decimal reference.", "No Monte Carlo datasets regenerated.", "No production source modified.", "No new numerical dependencies installed."), 
        file.path(out, "current_verification_provenance.txt"))
    writeLines(c(capture.output(utils::sessionInfo()), "", system2(python, "--version", stdout = TRUE)), file.path(out, "current_verification_environment.txt"))
    print(register)
    cat("CURRENT NUMERICAL VERIFICATION COMPLETE\n")
}
run()
