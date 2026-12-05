

# E1R corrective-maintenance regression tests.
# Deterministic synthetic observations.
# No external data, graphics or historical simulations.

local({

    library(ridgeShift)

    ns <- asNamespace("ridgeShift")

    internal <- function(name) {
        get(name, envir = ns, inherits = FALSE)
    }

    set.seed(2001)

    results <- list()

    near <- function(label, actual, expected, tolerance = 1e-8) {

        stopifnot(
            length(actual) == length(expected),
            all(is.finite(actual)),
            all(is.finite(expected))
        )

        a <- as.numeric(actual)
        b <- as.numeric(expected)

        absolute <- max(abs(a - b))

        scaled <- max(
            abs(a - b) / pmax(1, abs(a), abs(b))
        )

        stopifnot(scaled <= tolerance)

        results[[length(results) + 1L]] <<- data.frame(
            comparison = label,
            maximum_absolute = absolute,
            maximum_scaled = scaled,
            tolerance = tolerance,
            status = "PASS",
            stringsAsFactors = FALSE
        )

        invisible(TRUE)
    }

    reject <- function(expr, pattern) {

        e <- tryCatch(force(expr), error = identity)

        stopifnot(
            inherits(e, "error"),
            grepl(
                pattern,
                conditionMessage(e),
                ignore.case = TRUE
            )
        )
    }

    k <- seq_len(80L)

    x <- cbind(
        x1 = sin(k * .43),
        x2 = cos(k * .31)
    )

    sx <- cbind(
        x1 = sin(k * .37) - .2,
        x2 = cos(k * .29)
    )

    h <- cbind(
        x1 = sin(k * .41) + .1,
        x2 = cos(k * .27)
    )

    y <- rep(c(0, 1, 1, 0), length.out = length(k))

    hy <- rep(c(1, 0, 0, 1), length.out = length(k))

    lambda <- c(.05, .2, 1)

    ids <- paste0("H", k)
    source_ids <- paste0("S-assess-", k)

    b0 <- -3
    beta <- c(x1 = .2, x2 = -.3)

    source <- rs_source_model(
        coefficients = beta,
        intercept = b0,
        family = "binomial",
        provenance = "E1R deterministic retained reference"
    )

    fit <- rs_update(
        source,
        target_x = x,
        target_y = y,
        lambda = lambda
    )

    # ----------------------------------------------------
    # A. Genuine distinct retained and selected models
    # ----------------------------------------------------

    stopifnot(
        inherits(fit, "ridge_logistic_fit"),
        fit$eligibility$available[
            fit$eligibility$candidate == "A"
        ],
        !is.na(fit$decisions$F$selected),
        fit$decisions$F$selected != "A"
    )

    expected_eta <- b0 + drop(h %*% beta)
    expected_p <- stats::plogis(expected_eta)

    selected_p <- predict(
        fit, h, candidate = "F",
        type = "response"
    )

    stopifnot(
        max(abs(expected_p - selected_p)) > .2
    )

    snapshot <- unserialize(serialize(fit, NULL))

    d <- rs_shift(
        source_x = sx,
        target_x = h,
        source_y = hy,
        target_y = hy,
        fit = fit,
        source_ids = source_ids,
        target_ids = ids,
        source_role = "independent_assessment",
        target_role = "independent_assessment"
    )

    stopifnot(
        identical(d$reference$candidate, "A"),
        identical(d$reference$status, "available"),
        identical(
            d$reference$origin,
            "retained_source_candidate"
        ),
        identical(
            d$reference$provenance,
            source$provenance
        ),
        identical(
            d$source_model,
            summary(fit$candidate_models$A)
        ),
        identical(fit, snapshot)
    )

    near(
        "Retained target link",
        d$target_link,
        expected_eta
    )

    near(
        "Retained target probability",
        d$target_probability,
        expected_p
    )

    near(
        "Retained source probability",
        d$source_probability,
        stats::plogis(b0 + drop(sx %*% beta))
    )

    stopifnot(
        max(abs(d$target_probability - selected_p)) > .2
    )

    independently_assess <- function(
        assessment, outcome, eta, label
    ) {

        p <- stats::plogis(eta)

        ll <- -outcome * log(p) -
            (1 - outcome) * log1p(-p)

        bs <- (outcome - p)^2

        near(
            paste(label, "observation log loss"),
            assessment$observations$log_loss,
            ll
        )

        near(
            paste(label, "mean log loss"),
            assessment$log_loss,
            mean(ll)
        )

        near(
            paste(label, "observation Brier loss"),
            assessment$observations$brier,
            bs
        )

        near(
            paste(label, "mean Brier loss"),
            assessment$brier,
            mean(bs)
        )

        near(
            paste(label, "prevalence"),
            assessment$prevalence,
            mean(outcome)
        )

        near(
            paste(label, "mean probability"),
            assessment$mean_probability,
            mean(p)
        )

        near(
            paste(label, "mean calibration difference"),
            assessment$calibration_in_large_difference,
            mean(outcome) - mean(p)
        )

        # Independent offset and joint calibration fits.

        df <- data.frame(
            outcome = outcome,
            eta = eta
        )

        offset_glm <- stats::glm(
            outcome ~ 1,
            offset = eta,
            data = df,
            family = stats::binomial(),
            control = stats::glm.control(
                epsilon = 1e-12,
                maxit = 100L
            )
        )

        joint_glm <- stats::glm(
            outcome ~ eta,
            data = df,
            family = stats::binomial(),
            control = stats::glm.control(
                epsilon = 1e-12,
                maxit = 100L
            )
        )

        stopifnot(
            offset_glm$converged,
            joint_glm$converged,
            assessment$calibration$status == "available"
        )

        near(
            paste(label, "offset calibration intercept"),
            assessment$calibration$intercept,
            unname(stats::coef(offset_glm)[1L]),
            tolerance = 1e-7
        )

        near(
            paste(label, "joint calibration intercept"),
            assessment$calibration$joint_intercept,
            unname(stats::coef(joint_glm)[1L]),
            tolerance = 1e-6
        )

        near(
            paste(label, "calibration slope"),
            assessment$calibration$slope,
            unname(stats::coef(joint_glm)[2L]),
            tolerance = 1e-6
        )

        # Independent pairwise AUC computation.

        auc <- mean(outer(
            p[outcome == 1],
            p[outcome == 0],
            function(a, b) {
                (a > b) + .5 * (a == b)
            }
        ))

        near(
            paste(label, "pairwise AUC"),
            assessment$ROC$auc,
            auc
        )

        bin <- cut(
            p,
            breaks = seq(0, 1, by = .1),
            right = FALSE,
            include.lowest = TRUE,
            labels = FALSE
        )

        expected_n <- tabulate(bin, nbins = 10L)

        stopifnot(
            identical(
                as.integer(assessment$reliability$n),
                expected_n
            )
        )

        for (i in which(expected_n > 0L)) {

            keep <- bin == i

            near(
                paste(label, "bin", i, "probability"),
                assessment$reliability$predicted[i],
                mean(p[keep])
            )

            near(
                paste(label, "bin", i, "event proportion"),
                assessment$reliability$observed[i],
                mean(outcome[keep])
            )
        }
    }

    independently_assess(
        d$target_assessment,
        hy, expected_eta,
        "Independent target assessment"
    )

    independently_assess(
        d$source_assessment,
        hy, b0 + drop(sx %*% beta),
        "Independent source assessment"
    )

    # Candidate-specific assessment is intentionally separate.

    pairs <- d$candidate_assessment$comparisons

    stopifnot(
        nrow(pairs) > 0L,
        all(pairs$reference == "A"),
        all(pairs$common_n == length(k))
    )

    for (i in seq_len(nrow(pairs))) {

        p <- predict(
            fit, h,
            candidate = pairs$candidate[i],
            type = "response"
        )

        expected <- if (pairs$loss[i] == "brier") {

            mean(
                (hy - p)^2 -
                    (hy - expected_p)^2
            )

        } else {

            mean(
                -hy * log(p) -
                    (1 - hy) * log1p(-p) +
                    hy * log(expected_p) +
                    (1 - hy) * log1p(-expected_p)
            )
        }

        near(
            paste(
                "Separate candidate comparison",
                pairs$candidate[i],
                pairs$loss[i]
            ),
            pairs$mean_difference[i],
            expected
        )
    }

    # Explicitly supplied updated references are preserved.

    explicit_model <-
        fit$candidate_models[[fit$decisions$F$selected]]

    explicit <- rs_shift(
        source_x = sx,
        target_x = h,
        target_y = hy,
        source_model = explicit_model,
        source_ids = source_ids,
        target_ids = ids,
        target_role = "independent_assessment"
    )

    near(
        "Explicit selected-model reference preserved",
        explicit$target_probability,
        selected_p
    )

    stopifnot(
        explicit$reference$origin == "explicit_source_model",
        is.na(explicit$reference$candidate),
        identical(explicit$source_model, summary(explicit_model))
    )

    reject(
        rs_shift(
            target_x = x,
            target_y = y,
            fit = fit,
            target_ids = fit$target_ids,
            target_role = "independent_assessment"
        ),
        "overlaps"
    )

    reject(
        rs_shift(
            target_x = h,
            target_y = hy,
            fit = fit,
            target_role = "independent_assessment"
        ),
        "explicit new target IDs"
    )

    cat("E1R: retained reference and independent assessment PASS\n")

    # ----------------------------------------------------
    # B. Genuine unavailable retention
    # ----------------------------------------------------

    xx <- x
    rownames(xx) <- paste0("Stored-", k)

    stored_source <- rs_source_model(
        predictions = stats::setNames(
            rep(0, length(k)),
            rownames(xx)
        ),
        predictors = colnames(xx),
        prediction_type = "response",
        family = "binomial",
        provenance = "E1R unavailable retained probability model"
    )

    unavailable_fit <- rs_update(
        stored_source,
        target_x = xx,
        target_y = stats::setNames(y, rownames(xx)),
        lambda = lambda
    )

    stopifnot(
        !unavailable_fit$eligibility$available[1L],
        is.null(unavailable_fit$candidate_models$A),
        !is.na(unavailable_fit$decisions$F$selected),
        is.na(unavailable_fit$decisions$G$selected)
    )

    missing_reference <- rs_shift(
        source_x = sx,
        target_x = h,
        target_y = hy,
        fit = unavailable_fit,
        source_ids = source_ids,
        target_ids = ids,
        target_role = "independent_assessment"
    )

    predictor_only <- rs_shift(
        source_x = sx,
        target_x = h,
        source_ids = source_ids,
        target_ids = ids,
        target_role = "independent_assessment"
    )

    stopifnot(
        missing_reference$reference$status == "unavailable",
        missing_reference$reference$candidate == "A",
        nzchar(missing_reference$reference$reason),
        missing_reference$reference$target_prediction_n == 0L,
        missing_reference$reference$source_prediction_n == 0L,
        all(is.na(missing_reference$target_link)),
        all(is.na(missing_reference$target_probability)),
        all(is.na(missing_reference$source_probability)),
        is.null(missing_reference$target_assessment),
        is.null(missing_reference$source_assessment),
        is.null(missing_reference$source_model),
        nrow(
            missing_reference$candidate_assessment$comparisons
        ) == 0L
    )

    near(
        "Predictor diagnostics preserved without retention",
        summary(missing_reference$predictors)$predictors$
            standardized_mean_difference,
        summary(predictor_only)$predictors$
            standardized_mean_difference
    )

    near(
        "Independent predictor mean difference",
        summary(missing_reference$predictors)$predictors$
            standardized_mean_difference,
        (colMeans(h) - colMeans(sx)) /
            apply(sx, 2L, stats::sd)
    )

    # An available stored reference still cannot predict
    # observations whose IDs are absent from its representation.

    stored_valid <- rs_source_model(
        predictions = stats::setNames(
            rep(.4, length(k)), rownames(xx)
        ),
        predictors = colnames(xx),
        prediction_type = "response",
        family = "binomial"
    )

    stored_fit <- rs_update(
        stored_valid,
        target_x = xx,
        target_y = stats::setNames(y, rownames(xx)),
        lambda = lambda
    )

    stopifnot(stored_fit$eligibility$available[1L])

    unknown_ids <- rs_shift(
        source_x = sx,
        target_x = h,
        target_y = hy,
        fit = stored_fit,
        source_ids = source_ids,
        target_ids = ids,
        target_role = "independent_assessment"
    )

    stopifnot(
        unknown_ids$reference$candidate == "A",
        unknown_ids$reference$target_prediction_n == 0L,
        all(is.na(unknown_ids$target_probability)),
        nrow(unknown_ids$target_assessment$observations) == 0L,
        unknown_ids$target_assessment$excluded_n == length(k),
        is.na(unknown_ids$target_assessment$log_loss)
    )

    reject(
        predict(stored_valid, newdata = h),
        "arbitrary new data"
    )

    cat("E1R: unavailable and prediction-only reference safeguards PASS\n")

    # ----------------------------------------------------
    # C. Gaussian reference and actual return classes
    # ----------------------------------------------------

    sy <- 1 + drop(sx %*% beta) + sin(k) / 10

    gy <- 2 + drop(x %*% beta) + cos(k) / 10

    set.seed(2001)

    gf <- rs_update(
        sx, sy, x, gy,
        target_order = k,
        lambda = lambda
    )

    gaussian_shift <- internal("rs_d5_gaussian_shift")

    g1 <- rs_shift(
        source_x = sx,
        target_x = x,
        source_y = sy,
        target_y = gy,
        fit = gf
    )

    g2 <- gaussian_shift(
        source_x = sx,
        target_x = x,
        source_y = sy,
        target_y = gy,
        fit = gf
    )

    stopifnot(
        identical(g1, g2),
        g1$provenance$model$candidate == "A"
    )

    near(
        "Unchanged Gaussian retained predictions",
        gf$validation_predictions[, "A"],
        drop(
            cbind(1, x[gf$validation, , drop = FALSE]) %*%
                gf$coefficients[, "A"]
        )
    )

    raw_gaussian <- rs_source_model(
        source_x = sx,
        source_y = sy
    )

    set.seed(2001)

    gr <- rs_update(
        raw_gaussian,
        target_x = x,
        target_y = gy,
        target_order = k,
        lambda = lambda
    )

    external_gaussian <- rs_source_model(
        coefficients = beta,
        intercept = 1
    )

    set.seed(2001)

    ge <- rs_update(
        external_gaussian,
        target_x = x,
        target_y = gy,
        target_order = k,
        lambda = lambda
    )

    stopifnot(
        identical(class(gf), "ridge_shift"),
        identical(class(gr), "ridge_shift"),
        identical(class(ge), c("ridge_d2_fit", "ridge_shift")),
        identical(class(fit), "ridge_logistic_fit"),
        inherits(source, "ridge_logistic_source"),
        inherits(source, "ridge_source_model"),
        !inherits(fit, "ridge_shift"),
        !is.null(gf$decisions$F$validation_mse),
        !is.null(ge$decisions$F$validation_mse),
        is.null(fit$decisions$F$validation_mse),
        !is.null(fit$decisions$F$validation_loss)
    )

    for (cl in c(
        "ridge_shift",
        "ridge_d2_fit",
        "ridge_logistic_fit"
    )) {

        for (generic in c(
            "print", "summary", "plot", "predict"
        )) {

            method <- utils::getS3method(
                generic, cl,
                optional = TRUE,
                envir = ns
            )

            stopifnot(is.function(method))
        }
    }

    cat("E1R: Gaussian reference and return-class contracts PASS\n")

    # ----------------------------------------------------
    # D. Documented partitioning behavior
    # ----------------------------------------------------

    stopifnot(
        identical(
            as.integer(fit$adaptation),
            seq_len(40L)
        ),
        identical(
            as.integer(fit$validation),
            41:80
        ),
        identical(
            as.integer(fit$tuning$target$plan$fold_id),
            rep(seq_len(5L), length.out = 40L)
        )
    )

    reversed <- rs_update(
        source,
        target_x = x,
        target_y = y,
        target_order = rev(k),
        lambda = lambda
    )

    stopifnot(
        identical(
            as.integer(reversed$adaptation),
            head(rev(k), 40L)
        ),
        identical(
            as.integer(reversed$validation),
            tail(rev(k), 40L)
        )
    )

    cfg <- rs_validation(
        target = list(method = "ordinary", k = 4L)
    )

    four_folds <- rs_update(
        source,
        target_x = x,
        target_y = y,
        lambda = lambda,
        validation = cfg
    )

    stopifnot(
        identical(
            as.integer(four_folds$tuning$target$plan$fold_id),
            rep(seq_len(4L), length.out = 40L)
        )
    )

    cat("E1R: unchanged deterministic partitioning verified\n")

    # ----------------------------------------------------
    # E. Chronological maintenance reference preservation
    # ----------------------------------------------------

    meta <- data.frame(
        id = paste0("T", k),
        observation = k,
        predictor_available = k,
        response_available = k
    )

    meta$response_available[19:20] <- 30

    schedule <- data.frame(
        period = c("P1", "P2", "P3"),
        decision = c(20, 40, 60),
        deployment = c(20, 40, 60),
        assessment_start = c(21, 41, 61),
        assessment_end = c(25, 45, 65),
        assessment_date = c(25, 45, 65),
        allocation = .5,
        window_start = c(1, 21, 41),
        window_end = c(20, 40, 60)
    )

    maintenance <- rs_maintain(
        source_model = source,
        target_x = x,
        target_y = y,
        metadata = meta,
        schedule = schedule,
        source_date = 0,
        lambda = lambda,
        reference = "deployed",
        insufficient = "carry",
        diagnostic = "original"
    )

    stopifnot(
        inherits(
            maintenance,
            "ridge_logistic_maintenance"
        ),
        maintenance$periods[[2L]]$reference_id ==
            maintenance$periods[[1L]]$deployed_model_id,
        all(c("T19", "T20") %in%
            maintenance$periods[[1L]]$pending_response_ids)
    )

    for (period in maintenance$periods) {

        diag <- period$diagnostic

        if (is.null(diag)) next

        rows <- match(diag$target_ids, meta$id)

        stopifnot(
            !anyNA(rows),
            all(meta$predictor_available[rows] <= period$decision),
            diag$reference$origin == "explicit_source_model",
            identical(diag$source_model, summary(source)),
            is.null(diag$target_assessment)
        )

        near(
            paste("Maintenance reference", period$period),
            diag$target_link,
            b0 + drop(x[rows, , drop = FALSE] %*% beta)
        )
    }

    recent <- rs_maintain(
        source_model = source,
        target_x = x,
        target_y = y,
        metadata = meta,
        schedule = schedule,
        source_date = 0,
        lambda = lambda,
        reference = "deployed",
        insufficient = "carry",
        diagnostic = "recent"
    )

    stopifnot(
        recent$periods[[2L]]$reference_id ==
            recent$periods[[1L]]$deployed_model_id,
        is.null(recent$periods[[1L]]$diagnostic),
        !is.null(recent$periods[[2L]]$diagnostic)
    )

    # D5's established recent-window diagnostic compares
    # predictor windows using the explicit original model.
    # The updating reference can independently be deployed.

    recent_diag <- recent$periods[[2L]]$diagnostic

    stopifnot(
        identical(
            recent_diag$source_model,
            summary(source)
        ),
        !length(intersect(
            recent_diag$source_ids,
            recent_diag$target_ids
        ))
    )

    changed_y <- y

    future <- meta$response_available >
        schedule$decision[1L]

    changed_y[future] <- 1 - changed_y[future]

    altered <- rs_maintain(
        source_model = source,
        target_x = x,
        target_y = changed_y,
        metadata = meta,
        schedule = schedule,
        source_date = 0,
        lambda = lambda,
        reference = "deployed",
        insufficient = "carry",
        diagnostic = "original"
    )

    stopifnot(identical(
        maintenance$periods[[1L]],
        altered$periods[[1L]]
    ))

    # D4 recent-window diagnostics explicitly use its
    # applicable maintenance reference model.

    gaussian_maintenance <- rs_maintain(
        source_model = external_gaussian,
        target_x = x,
        target_y = gy,
        metadata = meta,
        schedule = schedule,
        source_date = 0,
        lambda = lambda,
        reference = "deployed",
        insufficient = "carry",
        diagnostic = "recent"
    )

    stopifnot(
        inherits(
            gaussian_maintenance,
            "ridge_maintenance"
        ),
        gaussian_maintenance$periods[[2L]]$reference_id ==
            gaussian_maintenance$periods[[1L]]$deployed_model_id,
        gaussian_maintenance$periods[[2L]]$diagnostic$status ==
            "computed",
        gaussian_maintenance$periods[[2L]]$diagnostic$model_id ==
            gaussian_maintenance$periods[[2L]]$reference_id,
        gaussian_maintenance$periods[[2L]]$diagnostic$role ==
            "decision_time_descriptive"
    )

    cat("E1R: chronological and explicit-reference semantics PASS\n")

    # ----------------------------------------------------
    # F. Reporting display and precision
    # ----------------------------------------------------

    profile <- rs_sensitivity(
        source,
        target_x = x,
        target_y = y,
        allocations = c(.5, .75),
        lambda = lambda
    )

    stability <- rs_stability(fit)

    viewer_calls <- 0L

    old <- options(
        viewer = function(path) {
            stopifnot(file.exists(path))
            viewer_calls <<- viewer_calls + 1L
            invisible(NULL)
        }
    )

    on.exit(options(old), add = TRUE)

    binary_cases <- list(
        list(fit = fit),
        list(profile = profile),
        list(fit = d),
        list(fit = maintenance),
        list(stability = stability),
        list(fit = fit, profile = profile, stability = stability)
    )

    saved_devices <- grDevices::dev.list()
    saved_current <- grDevices::dev.cur()

    report_capture <- function(args, digits, display) {

        values <- NULL

        output <- utils::capture.output({

            values <- do.call(
                rs_report,
                c(
                    args,
                    list(
                        digits = digits,
                        display = display,
                        plots = FALSE
                    )
                )
            )
        })

        list(
            output = output,
            result = values
        )
    }

    expected_print <- function(result, digits) {

        previous <- options(
            digits = as.integer(digits)
        )

        on.exit(options(previous), add = TRUE)

        utils::capture.output(
            print(
                result[names(result) != "family"],
                digits = as.integer(digits)
            )
        )
    }

    for (i in seq_along(binary_cases)) {

        args <- binary_cases[[i]]

        before <- unserialize(serialize(args, NULL))

        precision_before <- getOption("digits")

        quiet <- report_capture(args, 5L, FALSE)
        coarse <- report_capture(args, 2L, TRUE)
        fine <- report_capture(args, 10L, TRUE)

        stopifnot(
            length(quiet$output) == 0L,
            length(coarse$output) > 0L,
            length(fine$output) > 0L,
            identical(quiet$result, coarse$result),
            identical(quiet$result, fine$result),
            identical(args, before),
            identical(
                coarse$output,
                expected_print(coarse$result, 2L)
            ),
            identical(
                fine$output,
                expected_print(fine$result, 10L)
            ),
            identical(
                getOption("digits"),
                precision_before
            ),
            quiet$result$family == "binomial",
            viewer_calls == 0L
        )

        if (i == 1L) {

            stopifnot(
                !identical(coarse$output, fine$output),
                identical(
                    fine$result$fit,
                    summary(fit)
                )
            )
        }

        cat("E1R binary report case", i, "PASS\n")
    }

    audit_before <- rs_audit(
        fit = fit,
        profile = profile,
        stability = stability,
        seed = 2001
    )

    invisible(report_capture(
        list(fit = fit, profile = profile,
             stability = stability),
        2L, TRUE
    ))

    audit_after <- rs_audit(
        fit = fit,
        profile = profile,
        stability = stability,
        seed = 2001
    )

    stopifnot(
        identical(audit_before, audit_after),
        identical(audit_after$objects$fit, fit)
    )

    reject(
        rs_report(
            fit, digits = 0,
            display = FALSE, plots = FALSE
        ),
        "digits"
    )

    reject(
        rs_report(
            fit, digits = Inf,
            display = FALSE, plots = FALSE
        ),
        "digits"
    )

    # Legacy Gaussian console/HTML behavior is unchanged.

    gquiet <- report_capture(
        list(fit = gf), 5L, FALSE
    )

    gshown <- report_capture(
        list(fit = gf), 5L, TRUE
    )

    stopifnot(
        length(gquiet$output) > 0L,
        length(gshown$output) > 0L,
        identical(gquiet$result, gshown$result),
        viewer_calls == 1L
    )

    old_gaussian_report <- internal(
        "rs_d5_gaussian_report"
    )

    previous_result <- NULL

    previous_output <- utils::capture.output({

        previous_result <- old_gaussian_report(
            fit = gf,
            digits = 5L,
            display = FALSE,
            plots = FALSE
        )
    })

    stopifnot(
        identical(gquiet$result, previous_result),
        identical(gquiet$output, previous_output)
    )

    # Specialized Gaussian reporting retains its
    # existing suppressed and displayed behavior.

    specialized <- list(
        list(fit = ge),
        list(fit = g1),
        list(fit = gaussian_maintenance)
    )

    for (args in specialized) {

        quiet <- report_capture(args, 5L, FALSE)
        shown <- report_capture(args, 5L, TRUE)

        stopifnot(
            length(quiet$output) == 0L,
            length(shown$output) > 0L,
            identical(quiet$result, shown$result),
            viewer_calls == 1L
        )
    }

    stopifnot(
        identical(grDevices::dev.list(), saved_devices),
        identical(grDevices::dev.cur(), saved_current),
        identical(snapshot, fit)
    )

    cat("E1R: reporting precision, visibility and object invariance PASS\n")

    benchmark_results <- do.call(rbind, results)

    stopifnot(
        nrow(benchmark_results) > 0L,
        all(benchmark_results$status == "PASS"),
        all(
            benchmark_results$maximum_scaled <=
                benchmark_results$tolerance
        )
    )

    destination <- Sys.getenv("RIDGESHIFT_E1R_EVIDENCE")

    if (nzchar(destination)) {

        write.csv(
            benchmark_results,
            file.path(
                destination,
                "independent-reference-verification.csv"
            ),
            row.names = FALSE
        )

        writeLines(
            c(
                paste(
                    "Retained candidate:",
                    d$reference$candidate
                ),
                paste(
                    "Distinct selected candidate:",
                    fit$decisions$F$selected
                ),
                paste(
                    "Maximum retained-selected probability difference:",
                    max(abs(expected_p - selected_p))
                ),
                "Unavailable retention: PASS",
                "Prediction-only restrictions: PASS",
                "Explicit reference preservation: PASS",
                "Gaussian reference behavior: PASS",
                "Chronological information safeguards: PASS",
                "Actual return classes and registered methods: PASS",
                "Deterministic partitioning: PASS",
                "Binary report precision and suppression: PASS",
                "Gaussian legacy report behavior: PASS",
                "Specialized Gaussian report behavior: PASS",
                "Audit and statistical-object invariance: PASS",
                "Graphics devices unchanged: PASS"
            ),
            file.path(
                destination,
                "targeted-verification-summary.txt"
            )
        )
    }

    cat("E1R_TARGETED_TESTS_COMPLETE\n")
})


