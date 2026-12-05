

local({

    library(ridgeShift)

    set.seed(2001)

    ns <- asNamespace("ridgeShift")

    internal <- function(name) {
        get(name, envir = ns, inherits = FALSE)
    }

    maximum_absolute <- 0
    maximum_relative <- 0

    close <- function(a, b, tolerance = 1e-8) {

        stopifnot(
            length(a) == length(b),
            all(is.finite(a)),
            all(is.finite(b))
        )

        difference <- abs(as.numeric(a) - as.numeric(b))

        scaled <- difference /
            pmax(1, abs(as.numeric(a)), abs(as.numeric(b)))

        if (length(difference)) {

            maximum_absolute <<- max(
                maximum_absolute, difference
            )

            maximum_relative <<- max(
                maximum_relative, scaled
            )
        }

        stopifnot(all(scaled <= tolerance))
    }

    rejected <- function(expr, pattern = NULL) {

        e <- tryCatch(
            force(expr),
            error = identity
        )

        stopifnot(inherits(e, "error"))

        if (!is.null(pattern)) {
            stopifnot(grepl(
                pattern,
                conditionMessage(e),
                ignore.case = TRUE
            ))
        }

        invisible(TRUE)
    }

    verify <- function(id, expression) {

        cat("Testing", id, "\n")

        withCallingHandlers(

            force(expression),

            error = function(e) {

                cat(
                    "FAILED GATE:", id, "\n",
                    "Condition:", conditionMessage(e), "\n"
                )

                print(conditionCall(e))
            }
        )

        cat("D4_GATE_PASS ", id, "\n", sep = "")
    }

    k <- seq_len(80L)

    x <- cbind(
        x1 = k / 10,
        x2 = sin(k / 3)
    )

    beta <- c(x1 = 1, x2 = -.3)

    y <- 10 + drop(x %*% beta)

    meta <- data.frame(
        id = paste0("T", k),
        observation = k,
        predictor_available = k,
        response_available = k,
        stringsAsFactors = FALSE
    )

    schedule <- data.frame(
        period = c("P1", "P2", "P3"),
        decision = c(20, 40, 60),
        deployment = c(20, 40, 60),
        assessment_start = c(21, 41, 61),
        assessment_end = c(25, 45, 65),
        assessment_date = c(25, 45, 65),
        allocation = rep(.5, 3),
        window_start = c(1, 21, 41),
        window_end = c(20, 40, 60),
        stringsAsFactors = FALSE
    )

    penalties <- c(.01, .1, 1)

    model <- rs_source_model(
        coefficients = beta,
        intercept = 0
    )

    j <- seq_len(40L)

    sx <- cbind(
        x1 = j / 10,
        x2 = cos(j / 4)
    )

    sy <- drop(sx %*% beta) + .1 * sin(j)

    sm <- data.frame(
        id = paste0("S", j),
        observation = j - 41,
        predictor_available = j - 41,
        response_available = j - 41,
        stringsAsFactors = FALSE
    )

    raw_model <- rs_source_model(
        source_x = sx,
        source_y = sy
    )

    run <- function(...) {

        defaults <- list(
            source_model = model,
            target_x = x,
            target_y = y,
            metadata = meta,
            schedule = schedule,
            source_date = 0,
            lambda = penalties
        )

        args <- list(...)

        defaults[names(args)] <- args

        do.call(rs_maintain, defaults)
    }

    basic <- NULL
    deployed <- NULL
    raw <- NULL
    overlap <- NULL

    # Independent augmented-QR ridge reference.
    # Objective: mean squared error plus lambda times
    # the sum of squared non-intercept coefficients.

    qr_ridge <- function(x, y, lambda) {

        p <- ncol(x)

        a <- rbind(
            cbind(1, x),
            cbind(
                rep(0, p),
                sqrt(nrow(x) * lambda) * diag(p)
            )
        )

        b <- c(y, rep(0, p))

        drop(qr.solve(a, b, tol = 1e-12))
    }

    qr_path <- function(x, y, lambda) {

        vapply(
            lambda,
            function(l) qr_ridge(x, y, l),
            numeric(ncol(x) + 1L)
        )
    }

    independent_cv <- function(x, y, lambda, plan) {

        total <- numeric(length(lambda))
        n <- 0L

        for (split in plan$splits) {

            b <- qr_path(
                x[split$train, , drop = FALSE],
                y[split$train],
                lambda
            )

            pred <- cbind(
                1, x[split$assess, , drop = FALSE]
            ) %*% b

            total <- total + colSums(
                (y[split$assess] - pred)^2
            )

            n <- n + length(split$assess)
        }

        total / n
    }

    verify("D4-02", {

        basic <- run()

        stopifnot(
            inherits(basic, "ridge_maintenance"),
            length(basic$periods) == 3L,
            identical(
                names(basic$periods),
                schedule$period
            ),
            all(basic$schedule_summary$status == "available"),
            all(basic$schedule_summary$selected == "B"),
            identical(basic$original_model_id, "original"),
            !is.null(summary(basic)$cumulative),
            !is.null(basic$models$original)
        )
    })

    verify("D4-03", {

        bad <- meta
        bad$response_available[1] <- NA

        rejected(run(metadata = bad), "missing|invalid")

        bad <- meta
        bad$predictor_available[5] <- 4

        rejected(run(metadata = bad), "ordering")

        bad <- meta
        bad$id[2] <- bad$id[1]

        rejected(run(metadata = bad), "duplicate")

        bad <- meta
        bad <- bad[c(2, 1, 3:nrow(bad)), ]

        rejected(run(metadata = bad), "chronological")

        bad <- schedule
        bad$decision[2] <- bad$decision[1]

        rejected(run(schedule = bad), "chronology")

        bad <- schedule
        bad$period[2] <- bad$period[1]

        rejected(run(schedule = bad), "ambiguous")

        bad <- schedule
        bad$deployment[1] <- 41

        rejected(run(schedule = bad), "chronology|deployment")

        dates <- meta

        for (f in c(
            "observation", "predictor_available",
            "response_available"
        )) {
            dates[[f]] <- as.Date(
                dates[[f]], origin = "2000-01-01"
            )
        }

        ds <- schedule

        for (f in setdiff(
            names(ds), c("period", "allocation")
        )) {
            ds[[f]] <- as.Date(
                ds[[f]], origin = "2000-01-01"
            )
        }

        dated <- run(
            metadata = dates,
            schedule = ds,
            source_date = as.Date("2000-01-01")
        )

        stopifnot(identical(
            dated$schedule_summary$selected,
            basic$schedule_summary$selected
        ))
    })

    verify("D4-04", {

        s <- schedule

        s$window_start[] <- 1
        s$window_end[] <- 20

        z <- run(schedule = s, window = "fixed")

        for (p in z$periods) {
            stopifnot(identical(p$window_ids, meta$id[1:20]))
        }

        stopifnot(all(z$schedule_summary$labeled_n == 20))
    })

    verify("D4-05", {

        z <- run(
            window = "rolling",
            lookback = 20
        )

        for (i in 1:3) {

            expected <- meta$id[
                meta$observation > schedule$decision[i] - 20 &
                meta$observation <= schedule$decision[i]
            ]

            stopifnot(identical(
                z$periods[[i]]$window_ids,
                expected
            ))
        }

        stopifnot(
            all(z$schedule_summary$adaptation_n == 10),
            all(z$schedule_summary$validation_n == 10)
        )
    })

    verify("D4-06", {

        z <- run(
            window = "expanding",
            start = 1
        )

        stopifnot(
            identical(
                as.numeric(z$schedule_summary$labeled_n),
                c(20, 40, 60)
            )
        )

        for (i in 1:3) {

            stopifnot(identical(
                z$periods[[i]]$window_ids,
                meta$id[seq_len(schedule$decision[i])]
            ))
        }
    })

    verify("D4-07", {

        delayed <- meta

        delayed$response_available[19:20] <- 30
        delayed$response_available[18] <- 20
        delayed$predictor_available[17] <- 21

        yy <- y
        yy[19:20] <- NA_real_

        z <- run(
            target_y = yy,
            metadata = delayed,
            schedule = schedule[1, , drop = FALSE]
        )

        p <- z$periods[[1]]

        stopifnot(
            identical(p$pending_response_ids, c("T19", "T20")),
            identical(p$pending_predictor_ids, "T17"),
            "T18" %in% p$labeled_ids,
            !any(c("T17", "T19", "T20") %in% c(
                p$adaptation_ids,
                p$validation_ids
            ))
        )
    })

    verify("D4-08", {

        stopifnot(
            all(
                basic$schedule_summary$reference_id ==
                "original"
            )
        )

        for (p in basic$periods) {

            close(
                p$coefficients[, "A"],
                c(0, beta)
            )
        }

        stopifnot(
            basic$periods[[2]]$previous_deployed_id !=
                basic$periods[[2]]$reference_id
        )
    })

    verify("D4-09", {

        deployed <- run(
            reference = "deployed",
            window = "rolling",
            lookback = 20
        )

        stopifnot(
            deployed$periods[[1]]$selected == "B",
            deployed$periods[[2]]$reference_id ==
                deployed$periods[[1]]$deployed_model_id
        )

        close(
            deployed$periods[[2]]$coefficients[, "A"],
            c(10, beta)
        )

        retained <- run(
            deployment = "retain_previous",
            reference = "deployed"
        )

        stopifnot(
            all(retained$schedule_summary$selected == "B"),
            all(
                retained$schedule_summary$deployed_model_id ==
                "original"
            )
        )
    })

    verify("D4-10", {

        p <- deployed$periods[[1]]

        record <- deployed$models[[p$deployed_model_id]]

        stopifnot(
            record$parent == "original",
            record$candidate == "B",
            all(
                p$adaptation_ids %in%
                record$training_ids
            ),
            all(
                p$validation_ids %in%
                p$deployment_information_used_ids
            ),
            record$representation == "coefficients",
            !isTRUE(
                record$source_information$
                    capabilities[["pooled_cv"]]
            )
        )
    })

    verify("D4-11", {

        stopifnot(
            all(basic$periods[[1]]$candidate$available[
                c(1, 2, 5)
            ]),
            all(!basic$periods[[1]]$candidate$available[
                c(3, 4)
            ]),
            all(is.na(
                basic$periods[[1]]$candidate$validation_mse[
                    c(3, 4)
                ]
            ))
        )

        raw <- run(
            source_model = raw_model,
            source_meta = sm,
            diagnostic = "original"
        )

        stopifnot(all(raw$periods[[1]]$candidate$available))

        z <- run(
            source_model = raw_model,
            source_meta = sm,
            reference = "deployed"
        )

        if (z$periods[[1]]$selected != "A") {

            stopifnot(
                !z$periods[[2]]$candidate$available[3],
                !z$periods[[2]]$candidate$available[4]
            )
        }
    })

    verify("D4-12", {

        p <- raw$periods[[1]]

        ai <- match(p$adaptation_ids, meta$id)
        vi <- match(p$validation_ids, meta$id)

        xa <- x[ai, , drop = FALSE]
        ya <- y[ai]

        source_score <- independent_cv(
            sx, sy, penalties, raw$source_plan
        )

        path <- qr_path(sx, sy, penalties)

        a <- path[, which.min(source_score)]

        b <- a
        b[1] <- mean(ya - drop(xa %*% a[-1]))

        cscore <- colMeans(
            (ya - cbind(1, xa) %*% path)^2
        )

        cfit <- path[, which.min(cscore)]

        px <- rbind(sx, xa)
        py <- c(sy, ya)

        ds <- independent_cv(
            px, py, penalties, p$pooled_plan
        )

        es <- independent_cv(
            xa, ya, penalties, p$target_plan
        )

        d <- qr_ridge(px, py, penalties[which.min(ds)])
        e <- qr_ridge(xa, ya, penalties[which.min(es)])

        expected <- cbind(A = a, B = b, C = cfit, D = d, E = e)

        close(p$coefficients, expected)

        close(
            p$candidate$validation_mse,
            colMeans(
                (y[vi] -
                    cbind(1, x[vi, , drop = FALSE]) %*%
                    expected)^2
            )
        )

        close(raw$source_tuning$mse, source_score)
        close(p$tuning$pooled$mse, ds)
        close(p$tuning$target$mse, es)
    })

    verify("D4-13", {

        for (p in raw$periods) {

            vi <- match(p$validation_ids, meta$id)

            loss <- (
                y[vi] -
                cbind(1, x[vi, , drop = FALSE]) %*%
                p$coefficients
            )^2

            score <- colMeans(loss)

            expected_F <- names(score)[which.min(score)]

            best <- names(score[-1])[which.min(score[-1])]

            improvement <- loss[, "A"] - loss[, best]

            expected_G <- if (
                mean(improvement) >
                stats::sd(improvement) / sqrt(length(vi))
            ) best else "A"

            stopifnot(
                p$selected_F == expected_F,
                p$selected_G == expected_G
            )
        }
    })

    verify("D4-14", {

        for (p in raw$periods) {

            ai <- match(p$adaptation_ids, meta$id)
            vi <- match(p$validation_ids, meta$id)

            stopifnot(
                !length(intersect(ai, vi)),
                max(meta$observation[ai]) <
                    min(meta$observation[vi]),
                all(meta$response_available[ai] <
                    min(meta$observation[vi]))
            )

            for (plan in list(p$target_plan, p$pooled_plan)) {

                for (split in plan$splits) {

                    origin <- min(
                        plan$decision_time[split$assess]
                    )

                    stopifnot(
                        !length(intersect(
                            split$train, split$assess
                        )),
                        all(plan$label_available[split$train] <
                            origin),
                        all(plan$predictor_available[split$train] <=
                            origin)
                    )
                }
            }
        }

        bad <- meta
        bad$response_available[1:10] <- 19

        z <- run(
            metadata = bad,
            schedule = schedule[1, , drop = FALSE]
        )

        stopifnot(
            is.na(z$periods[[1]]$selected),
            z$periods[[1]]$status ==
                "chronological_partition_unavailable"
        )

        reused <- schedule
        reused$window_start[2] <- 1
        reused$window_end[2] <- 20

        z <- run(
            schedule = reused,
            reference = "deployed"
        )

        stopifnot(is.na(z$periods[[2]]$selected))
    })

    verify("D4-15", {

        bad <- schedule
        bad$assessment_start[1] <- 20

        rejected(run(schedule = bad), "chronology")

        for (p in basic$periods) {

            stopifnot(
                !length(intersect(
                    p$assessment_ids,
                    c(p$adaptation_ids, p$validation_ids)
                ))
            )
        }

        future <- meta

        future$response_available[18:20] <- 30
        future$predictor_available[18:20] <- 30

        z1 <- run(metadata = future)

        altered_x <- x
        altered_y <- y

        altered_x[
            future$predictor_available > 20,
            1
        ] <- altered_x[
            future$predictor_available > 20,
            1
        ] + 100

        altered_y[
            future$response_available > 20
        ] <- altered_y[
            future$response_available > 20
        ] - 200

        z2 <- run(
            metadata = future,
            target_x = altered_x,
            target_y = altered_y
        )

        stopifnot(
            identical(z1$periods[[1]], z2$periods[[1]]),
            identical(
                z1$models[
                    names(z1$models) %in% c(
                        "original", "P0001-B", "P0001-E"
                    )
                ],
                z2$models[
                    names(z2$models) %in% c(
                        "original", "P0001-B", "P0001-E"
                    )
                ]
            )
        )

        pending <- meta

        pending$response_available[21:25] <- 30

        z <- run(
            metadata = pending,
            schedule = schedule[1, , drop = FALSE]
        )

        stopifnot(
            z$performance$n[
                z$performance$strategy == "deployed"
            ] == 0,
            is.na(z$performance$MSE[
                z$performance$strategy == "deployed"
            ])
        )
    })

    verify("D4-16", {

        varying <- y + .1 * sin(k)

        s <- schedule
        s$assessment_end <- c(23, 47, 68)
        s$assessment_date <- s$assessment_end

        z <- run(target_y = varying, schedule = s)

        a <- z$assessment[
            z$assessment$strategy == "deployed" &
            z$assessment$status == "available",
        ]

        residual <- a$observed - a$predicted

        close(a$residual, residual)

        close(a$squared_error, residual^2)

        p <- z$performance[
            z$performance$strategy == "deployed",
        ]

        for (i in 1:nrow(p)) {

            r <- residual[a$period == p$period[i]]

            close(p$MAE[i], mean(abs(r)))
            close(p$MSE[i], mean(r^2))
            close(p$RMSE[i], sqrt(mean(r^2)))
        }

        cc <- z$cumulative[
            z$cumulative$strategy == "deployed",
        ]

        close(cc$MSE[1], mean(residual^2))
        close(cc$RMSE[1], sqrt(mean(residual^2)))

        close(cc$MSE[2], mean(p$MSE))
        close(cc$RMSE[2], sqrt(mean(p$MSE)))
    })

    verify("D4-17", {

        s <- schedule

        s$assessment_end[1] <- 45
        s$assessment_date[1] <- 45

        overlap <- run(schedule = s)

        stopifnot(
            all(paste0("T", 41:45) %in%
                names(overlap$repeated_assessment_ids))
        )

        z <- overlap$comparisons$pairs

        for (i in seq_len(nrow(z))) {

            a <- overlap$assessment

            aa <- a[
                a$period == z$period[i] &
                a$id == z$id[i] &
                a$strategy == "deployed",
            ]

            bb <- a[
                a$period == z$period[i] &
                a$id == z$id[i] &
                a$strategy == z$reference[i],
            ]

            stopifnot(nrow(aa) == 1, nrow(bb) == 1)

            close(
                z$difference[i],
                (aa$observed - aa$predicted)^2 -
                    (bb$observed - bb$predicted)^2
            )
        }

        c <- overlap$comparisons$cumulative

        original <- c[c$reference == "original", ]

        stopifnot(
            original$repeated_occurrences == 5
        )
    })

    verify("D4-18", {

        z <- run(uncertainty = list(method = "iid"))

        stopifnot(
            z$uncertainty$status ==
                "unsupported_sequential_dependence",
            all(
                z$comparisons$cumulative$inference ==
                "unsupported_sequential_dependence"
            ),
            !any(c(
                "lower", "upper", "p_value", "standard_error"
            ) %in% names(z$comparisons$cumulative))
        )
    })

    verify("D4-19", {

        s <- schedule[1, , drop = FALSE]

        s$window_end <- 4

        z <- run(schedule = s)

        stopifnot(
            is.na(z$periods[[1]]$selected),
            is.na(z$periods[[1]]$deployed_model_id),
            all(is.na(z$periods[[1]]$candidate$validation_mse))
        )

        carried <- run(
            schedule = s,
            insufficient = "carry"
        )

        stopifnot(
            is.na(carried$periods[[1]]$selected),
            carried$periods[[1]]$deployment_action ==
                "carry_forward",
            carried$periods[[1]]$deployed_model_id ==
                "original"
        )

        yy <- y
        yy[2] <- NA_real_

        rejected(run(target_y = yy), "declared available")

        s$window_end <- 20

        z <- run(schedule = s)

        stopifnot(
            "T20" %in% z$periods[[1]]$labeled_ids
        )
    })

    verify("D4-20", {

        z <- rs_stability(
            basic,
            materiality = 1,
            relative_materiality = .1
        )

        f <- z$frequencies[
            z$frequencies$rule == "F", ]

        stopifnot(
            f$denominator[1] == 3,
            sum(f$count) == 3,
            f$count[f$candidate == "B"] == 3,
            z$transitions$F$counts["B", "B"] == 2
        )

        b <- z$materiality[
            z$materiality$period == "P1" &
            z$materiality$candidate == "B", ]

        close(
            b$absolute_improvement,
            basic$periods[[1]]$candidate$validation_mse[1] -
                basic$periods[[1]]$candidate$validation_mse[2]
        )

        stopifnot(
            b$material_absolute,
            b$material_relative
        )

        rejected(
            rs_stability(
                basic,
                comparisons = data.frame(a = 1)
            ),
            "replication"
        )
    })

    verify("D4-21", {

        # Supported transformed lm.
        ds <- as.data.frame(sx)
        ds$y <- sy

        lm_model <- stats::lm(
            y ~ x1 + I(x2^2),
            data = ds
        )

        lm_source <- rs_source_model(
            model = lm_model,
            verification_data = ds
        )

        lm_result <- run(
            source_model = lm_source,
            target_x = as.data.frame(x)
        )

        native <- stats::predict(
            lm_model,
            newdata = as.data.frame(x[21:25, ])
        )

        a <- lm_result$assessment[
            lm_result$assessment$period == "P1" &
            lm_result$assessment$strategy == "original",
        ]

        close(a$predicted, native)

        # Compatible declared source path.
        path <- qr_path(sx, sy, penalties)

        rownames(path) <- c("(Intercept)", colnames(sx))

        path_model <- rs_source_model(
            coefficients = beta,
            path = path,
            path_lambda = penalties,
            path_objective =
                "ridgeShift_mean_mse_l2_unpenalized_intercept"
        )

        p <- run(source_model = path_model)$periods[[1]]

        stopifnot(
            p$candidate$available[3],
            !p$candidate$available[4]
        )

        # Sufficient-statistics source.
        cx <- sweep(sx, 2, colMeans(sx), "-")
        cy <- sy - mean(sy)

        suff <- list(
            n = nrow(sx),
            x_mean = colMeans(sx),
            y_mean = mean(sy),
            xx = crossprod(cx),
            xy = stats::setNames(
                drop(crossprod(cx, cy)),
                colnames(sx)
            ),
            yy = sum(cy^2)
        )

        suff_model <- rs_source_model(
            coefficients = beta,
            sufficient = suff
        )

        z <- run(source_model = suff_model)

        stopifnot(
            z$periods[[1]]$candidate$available[3],
            !z$periods[[1]]$candidate$available[4]
        )

        # Prediction-only representations must not
        # become arbitrary future prediction functions.

        ids <- meta$id[1:25]

        pred <- stats::setNames(
            drop(x[1:25, , drop = FALSE] %*% beta),
            ids
        )

        pm <- rs_source_model(
            predictions = pred,
            predictors = colnames(x)
        )

        pa <- stats::setNames(
            meta$predictor_available[1:25],
            ids
        )

        z <- run(
            source_model = pm,
            prediction_available = pa,
            reference = "original"
        )

        stopifnot(
            z$periods[[1]]$candidate$available[1],
            z$periods[[1]]$candidate$available[2],
            !z$periods[[1]]$candidate$available[3],
            !z$periods[[1]]$candidate$available[4],
            is.na(z$periods[[2]]$selected),
            z$periods[[2]]$status ==
                "reference_predictions_unavailable"
        )

        pa["T20"] <- 21

        z <- run(
            source_model = pm,
            prediction_available = pa,
            schedule = schedule[1, , drop = FALSE]
        )

        stopifnot(is.na(z$periods[[1]]$selected))

        # Reuse the established Gaussian ridge adapter.
        if (requireNamespace("glmnet", quietly = TRUE)) {

            gm <- glmnet::glmnet(
                sx, sy,
                alpha = 0,
                lambda = c(.2, .05),
                standardize = FALSE
            )

            gs <- rs_source_model(
                model = gm,
                lambda = .2
            )

            z <- run(source_model = gs)

            a <- z$assessment[
                z$assessment$period == "P1" &
                z$assessment$strategy == "original",
            ]

            close(
                a$predicted,
                as.numeric(stats::predict(
                    gm, newx = x[21:25, , drop = FALSE], s = .2
                ))
            )

            cat("Gaussian glmnet sequential adapter: PASS\n")

        } else {

            cat(
                "Gaussian glmnet runtime not available;",
                "existing D2 qualification retained;",
                "D4 dispatch uses the same D2 coefficient representation.\n"
            )
        }
    })

    verify("D4-22", {

        p <- raw$periods[[1]]

        z <- p$diagnostic$summary$predictors

        expected <- (
            colMeans(x[1:20, , drop = FALSE]) -
            colMeans(sx)
        ) / apply(sx, 2, stats::sd)

        close(
            z$standardized_mean_difference,
            expected
        )

        delayed <- meta
        delayed$response_available[19:20] <- 30

        z <- run(
            source_model = raw_model,
            source_meta = sm,
            metadata = delayed,
            diagnostic = "original"
        )

        stopifnot(
            !any(c("T19", "T20") %in%
                z$periods[[1]]$diagnostic$labeled_ids),
            z$periods[[1]]$diagnostic$role ==
                "decision_time_descriptive"
        )

        recent <- run(
            diagnostic = "recent"
        )

        stopifnot(
            recent$periods[[1]]$diagnostic$status ==
                "unavailable",
            recent$periods[[2]]$diagnostic$status ==
                "computed",
            identical(
                recent$periods[[2]]$diagnostic$reference_ids,
                meta$id[1:20]
            )
        )
    })

    verify("D4-23", {

        report <- rs_report(
            basic,
            display = FALSE,
            plots = FALSE
        )

        audit <- rs_audit(basic, seed = 2001)

        stopifnot(
            identical(
                report$maintenance,
                summary(basic)
            ),
            identical(
                audit$decisions,
                basic$periods
            ),
            identical(
                audit$target_metadata,
                basic$metadata
            ),
            identical(
                audit$models,
                basic$models
            ),
            audit$metadata$package_version == as.character(base::getNamespaceVersion("ridgeShift"))
        )
    })

    verify("D4-24", {

        p <- basic$periods[[1]]

        cfg <- rs_validation(
            target = list(plan = p$target_plan),
            target_meta = list(ids = meta$id[1:20]),
            audit = "compact"
        )

        xx <- x[1:20, , drop = FALSE]

        rownames(xx) <- meta$id[1:20]

        fit <- rs_update(
            model,
            target_x = xx,
            target_y = stats::setNames(
                y[1:20], meta$id[1:20]
            ),
            allocation = .5,
            target_order = 1:20,
            lambda = penalties,
            validation = cfg
        )

        available <- fit$d2$eligibility$available

        close(
            p$coefficients[, available],
            fit$coefficients[, available]
        )

        close(
            p$candidate$validation_mse[available],
            fit$decisions$F$validation_mse[available]
        )

        stopifnot(
            identical(p$selected_F, fit$decisions$F$selected),
            identical(p$selected_G, fit$decisions$G$selected),
            identical(
                rs_stability(fit),
                internal("rs_d4_previous_stability")(fit)
            )
        )

        stopifnot(
            identical(
                formals(rs_report),
                formals(internal("rs_d4_previous_report"))
            ),
            identical(
                formals(rs_audit),
                formals(internal("rs_d4_previous_audit"))
            ),
            identical(
                formals(rs_stability),
                formals(internal("rs_d4_previous_stability"))
            )
        )
    })

    verify("D4-25", {

        input <- list(
            model = raw_model,
            x = x, y = y,
            meta = meta, schedule = schedule,
            source_meta = sm
        )

        snapshot <- unserialize(serialize(input, NULL))

        rng <- internal("rs_q7_get_rng")()

        z <- run(
            source_model = input$model,
            target_x = input$x,
            target_y = input$y,
            metadata = input$meta,
            schedule = input$schedule,
            source_meta = input$source_meta
        )

        stopifnot(
            identical(input, snapshot),
            identical(
                rng, internal("rs_q7_get_rng")()
            )
        )

        bad <- input$meta
        bad$id[2] <- bad$id[1]

        rejected(run(metadata = bad))

        stopifnot(identical(
            rng, internal("rs_q7_get_rng")()
        ))

        before <- basic$periods[[1]]$coefficients

        after <- run()$periods[[1]]$coefficients

        stopifnot(identical(before, after))

        # An invalid source availability declaration must
        # be rejected before the raw original fit.

        invalid_sm <- sm
        invalid_sm$response_available[1] <- 100

        rejected(
            run(
                source_model = raw_model,
                source_meta = invalid_sm
            ),
            "future source"
        )
    })

    # ========================================================
    # Graphical requalification on in-memory devices
    # ========================================================

    verify("D4-27", {

        stopifnot(requireNamespace("ragg", quietly = TRUE))

        types <- c(
            "timeline", "selection", "performance",
            "cumulative", "availability",
            "shift", "materiality"
        )

        sizes <- list(
            narrow = c(3.7, 5),
            ordinary = c(6, 4.5),
            wide = c(10, 5.5),
            compact = c(3.2, 3)
        )

        s <- schedule[1, , drop = FALSE]
        s$window_end <- 4

        unavailable <- run(schedule = s)

        render <- function(object, type, dimensions) {

            capture <- ragg::agg_capture(
                width = dimensions[1],
                height = dimensions[2],
                units = "in",
                res = 120,
                background = "white"
            )

            device <- grDevices::dev.cur()

            on.exit({

                devices <- grDevices::dev.list()

                if (device %in% devices) {
                    grDevices::dev.off(device)
                }

            }, add = TRUE)

            graphics::par(
                mar = c(3.1, 3.7, 2.5, 1.1),
                cex = .92,
                mex = .95,
                las = 0
            )

            fields <- c(
                "mar", "mai", "mfrow", "oma",
                "cex", "mex", "las", "ps",
                "cex.axis", "cex.lab", "mgp",
                "tcl", "xpd", "family", "pty"
            )

            before <- graphics::par(fields)

            saved <- unserialize(
                serialize(object, NULL)
            )

            warnings <- character()

            result <- withCallingHandlers(

                graphics::plot(object, type = type),

                warning = function(w) {

                    warnings <<- c(
                        warnings, conditionMessage(w)
                    )

                    invokeRestart("muffleWarning")
                }
            )

            after <- graphics::par(fields)

            if (!isTRUE(all.equal(
                before, after, tolerance = 1e-10
            ))) {

                print(all.equal(
                    before, after, tolerance = 1e-10
                ))

                stop("Graphical state was not restored.")
            }

            stopifnot(
                length(warnings) == 0L,
                identical(object, saved),
                grDevices::dev.cur() == device,
                all(result$geometry$pin > 0),
                all(is.finite(result$geometry$usr))
            )

            for (title in result$geometry$titles) {

                stopifnot(
                    is.finite(title$width),
                    title$width <= title$available + 1e-8
                )
            }

            raster <- capture()

            stopifnot(
                length(raster) > 0,
                length(unique(as.vector(raster))) > 1
            )

            result
        }

        records <- list()

        for (size_name in names(sizes)) {

            for (type in types) {

                result <- render(
                    raw, type, sizes[[size_name]]
                )

                stopifnot(isTRUE(result$available))

                if (type == "performance") {

                    expected <- raw$performance[
                        raw$performance$strategy == "deployed",
                    ]

                    stopifnot(identical(
                        result$data, expected
                    ))
                }

                if (type == "availability") {

                    stopifnot(
                        identical(
                            result$data$candidates,
                            LETTERS[1:5]
                        ),
                        ncol(result$data$matrix) ==
                            nrow(raw$schedule)
                    )
                }

                records[[length(records) + 1L]] <-
                    data.frame(
                        configuration = size_name,
                        type = type,
                        case = "available",
                        status = "PASS"
                    )
            }

            for (type in c(
                "performance", "cumulative",
                "shift", "materiality"
            )) {

                result <- render(
                    unavailable, type, sizes[[size_name]]
                )

                stopifnot(identical(
                    result$available, FALSE
                ))

                records[[length(records) + 1L]] <-
                    data.frame(
                        configuration = size_name,
                        type = type,
                        case = "unavailable",
                        status = "PASS"
                    )
            }
        }

        records <- do.call(rbind, records)

        stopifnot(
            nrow(records) == 44L,
            all(records$status == "PASS")
        )

        destination <- Sys.getenv("RIDGESHIFT_D4_TEST_EVIDENCE")

        if (nzchar(destination)) {

            utils::write.csv(
                records,
                file.path(destination, "graphical-results.csv"),
                row.names = FALSE
            )
        }

        cat("D4_GRAPHICAL_EXECUTIONS:", nrow(records), "\n")
    })

    destination <- Sys.getenv("RIDGESHIFT_D4_TEST_EVIDENCE")

    if (nzchar(destination)) {

        utils::write.csv(
            data.frame(
                measure = c(
                    "Maximum absolute discrepancy",
                    "Maximum scaled relative discrepancy"
                ),
                discrepancy = c(
                    maximum_absolute,
                    maximum_relative
                )
            ),
            file.path(destination, "numerical-verification.csv"),
            row.names = FALSE
        )

        saveRDS(
            raw,
            file.path(destination, "graphical-demonstration.rds")
        )

        saveRDS(
            list(
                schedule = basic$schedule,
                periods = basic$periods,
                overlap = overlap$comparisons,
                source_plan = raw$source_plan
            ),
            file.path(destination, "chronological-verification.rds")
        )
    }

    cat(
        "Maximum absolute discrepancy:",
        maximum_absolute, "\n"
    )

    cat(
        "Maximum scaled relative discrepancy:",
        maximum_relative, "\n"
    )

    cat("D4_INDEPENDENT_TESTS_COMPLETE\n")

})


