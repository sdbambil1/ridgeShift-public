d3_tests <-
function() {
    
    library(ridgeShift)
    
    ns <- asNamespace("ridgeShift")
    
    initial_kind <- RNGkind()
    
    initial_seed <- if (
        exists(".Random.seed", .GlobalEnv, inherits = FALSE)
    ) {
        get(".Random.seed", .GlobalEnv, inherits = FALSE)
    } else NULL
    
    on.exit({
        
        do.call(RNGkind, as.list(initial_kind))
        
        if (is.null(initial_seed)) {
            
            if (exists(
                ".Random.seed", .GlobalEnv, inherits = FALSE
            )) {
                rm(".Random.seed", envir = .GlobalEnv)
            }
            
        } else {
            
            assign(".Random.seed", initial_seed, .GlobalEnv)
        }
        
    }, add = TRUE)
    
    verify <- function(id, expression) {
        
        withCallingHandlers(
            
            force(expression),
            
            error = function(e) {
                
                cat("FAILED GATE: ", id, "\n", sep = "")
                cat(conditionMessage(e), "\n")
                print(conditionCall(e))
                print(sys.calls())
            }
        )
        
        cat("D3_GATE_PASS ", id, "\n", sep = "")
    }
    
    close <- function(actual, expected, tolerance = 1e-8) {
        
        stopifnot(
            length(actual) == length(expected),
            all(is.finite(actual)),
            all(is.finite(expected))
        )
        
        absolute <- max(abs(
            as.numeric(actual) - as.numeric(expected)
        ))
        
        scaled <- max(
            abs(as.numeric(actual) - as.numeric(expected)) /
                pmax(
                    1,
                    abs(as.numeric(actual)),
                    abs(as.numeric(expected))
                )
        )
        
        cat(
            "Maximum absolute discrepancy:",
            format(absolute, scientific = TRUE),
            "\n"
        )
        
        cat(
            "Maximum scaled relative discrepancy:",
            format(scaled, scientific = TRUE),
            "\n"
        )
        
        stopifnot(scaled <= tolerance)
    }
    
    rejects <- function(expr) {
        
        result <- tryCatch(
            force(expr),
            error = identity
        )
        
        stopifnot(inherits(result, "error"))
    }
    
    set.seed(2001)
    
    n <- 40L
    
    s <- cbind(
        x1 = seq_len(n) / 10,
        x2 = sin(seq_len(n) / 3)
    )
    
    t <- s
    
    t[, "x1"] <- t[, "x1"] + .75
    
    sy <- 1 + s[, 1L] - .4 * s[, 2L]
    
    ty <- 1.5 + t[, 1L] - .4 * t[, 2L]
    
    L <- c(.01, .1, 1)
    
    model <- rs_source_model(
        coefficients = c(x1 = 1, x2 = -.4),
        intercept = 1
    )
    
    same <- rs_shift(s, s)
    
    shifted <- rs_shift(s, t)
    
    full <- rs_shift(
        s, t,
        source_y = sy,
        target_y = ty,
        source_model = model,
        source_role = "training",
        target_role = "independent_assessment"
    )
    
    verify("D3-02", {
        
        stopifnot(
            inherits(same, "ridge_shift_diagnostic"),
            identical(same$predictors, colnames(s)),
            identical(as.numeric(same$sample_sizes[1:2]), as.numeric(c(n, n))),
            is.list(summary(same)),
            nrow(same$availability) == 12L
        )
        
        text <- utils::capture.output(print(same))
        
        stopifnot(length(text) > 0L)
    })
    
    verify("D3-03", {
        
        close(
            same$location$mean_difference,
            c(0, 0)
        )
        
        close(
            same$location$standardized_mean_difference,
            c(0, 0)
        )
        
        close(
            shifted$location$source_mean,
            colMeans(s)
        )
        
        close(
            shifted$location$target_mean,
            colMeans(t)
        )
        
        close(
            shifted$location$mean_difference,
            c(.75, 0)
        )
        
        expected <- .75 / stats::sd(s[, 1L])
        
        close(
            shifted$location$standardized_mean_difference[1L],
            expected
        )
    })
    
    verify("D3-04", {
        
        expanded <- s
        expanded[, 2L] <- 3 * expanded[, 2L]
        
        result <- rs_shift(s, expanded)
        
        close(
            result$location$sd_ratio,
            c(1, 3)
        )
        
        close(
            same$location$sd_ratio,
            c(1, 1)
        )
        
        flat <- s
        flat[, 2L] <- 0
        
        result <- rs_shift(s, flat)
        
        stopifnot(
            result$location$sd_ratio[2L] == 0,
            result$location$dispersion_status[2L] ==
                "target_constant"
        )
    })
    
    verify("D3-05", {
        
        q <- c(.05, .25, .5, .75, .95)
        
        expected <- vapply(
            seq_len(ncol(s)),
            function(j) stats::quantile(
                s[, j], q,
                names = FALSE, type = 7
            ),
            numeric(length(q))
        )
        
        close(
            shifted$distribution$source,
            expected
        )
        
        close(
            shifted$distribution$difference[, 1L],
            rep(.75, length(q))
        )
        
        close(
            same$distribution$difference,
            rep(0, length(expected))
        )
    })
    
    verify("D3-06", {
        
        a <- cbind(
            x1 = seq_len(20),
            x2 = seq_len(20)
        )
        
        b <- a
        
        b[, 2L] <- rev(b[, 2L])
        
        result <- rs_shift(a, b)
        
        close(
            result$location$mean_difference,
            c(0, 0)
        )
        
        close(
            result$location$sd_ratio,
            c(1, 1)
        )
        
        close(
            result$distribution$difference,
            rep(0, length(result$distribution$difference))
        )
        
        close(
            result$dependence$source,
            matrix(1, 2, 2)
        )
        
        close(
            result$dependence$target,
            matrix(c(1, -1, -1, 1), 2, 2)
        )
        
        close(
            result$dependence$rms_off_diagonal_difference,
            2
        )
        
        close(
            same$dependence$rms_off_diagonal_difference,
            0
        )
    })
    
    verify("D3-07", {
        
        a <- cbind(
            x1 = c(0, 1, 2, 3),
            x2 = c(0, 1, 0, 1)
        )
        
        b <- rbind(
            c(-1, .5),
            c(4, 2),
            c(1, -1),
            c(2, 1)
        )
        
        colnames(b) <- colnames(a)
        
        result <- rs_shift(
            a, b,
            target_ids = paste0("id", 1:4)
        )
        
        close(
            result$ranges$predictors$below_min_n,
            c(1, 1)
        )
        
        close(
            result$ranges$predictors$above_max_n,
            c(1, 1)
        )
        
        close(result$ranges$outside_fraction, .75)
        
        stopifnot(
            identical(
                result$ranges$outside_ids,
                c("id1", "id2", "id3")
            ),
            identical(
                names(result$ranges$contributors$id2),
                c("x1", "x2")
            ),
            all(result$ranges$contributors$id2 == "above")
        )
    })
    
    verify("D3-08", {
        
        V <- stats::cov(s)
        
        center <- colMeans(s)
        
        z <- sweep(t, 2L, center, "-")
        
        expected <- rowSums(
            (z %*% solve(V)) * z
        )
        
        stopifnot(
            shifted$distance$status == "available"
        )
        
        close(
            shifted$distance$target_squared_distance,
            expected
        )
        
        singular <- cbind(
            a = seq_len(20),
            b = 2 * seq_len(20)
        )
        
        stopifnot(
            rs_shift(singular, singular)$distance$status ==
                "unavailable"
        )
        
        nearly <- singular
        
        nearly[, 2L] <- nearly[, 2L] +
            1e-10 * sin(seq_len(20))
        
        stopifnot(
            rs_shift(nearly, nearly)$distance$status ==
                "unavailable"
        )
        
        high_dim <- matrix(
            sin(seq_len(100)),
            nrow = 5L
        )
        
        colnames(high_dim) <- paste0(
            "p", seq_len(ncol(high_dim))
        )
        
        stopifnot(
            rs_shift(high_dim, high_dim)$distance$status ==
                "unavailable"
        )
    })
    
    verify("D3-09", {
        
        psource <- 1 + s[, 1L] - .4 * s[, 2L]
        ptarget <- 1 + t[, 1L] - .4 * t[, 2L]
        
        close(
            full$predictions$comparison$source_mean,
            mean(psource)
        )
        
        close(
            full$predictions$comparison$target_mean,
            mean(ptarget)
        )
        
        close(
            full$predictions$comparison$mean_difference,
            .75
        )
        
        close(
            full$predictions$comparison$sd_ratio,
            1
        )
        
        close(
            full$predictions$quantiles$difference,
            rep(.75, 5)
        )
        
        close(
            full$predictions$source_range,
            range(psource)
        )
    })
    
    verify("D3-10", {
        
        close(
            full$performance$source$metrics[
                c("mean_residual", "MAE", "MSE", "RMSE")
            ],
            c(0, 0, 0, 0)
        )
        
        close(
            full$performance$target$metrics,
            c(.5, 0, .5, .25, .5)
        )
        
        # Conditional-response discrepancy without
        # any marginal predictor-distribution change.
        
        response_change <- rs_shift(
            s, s,
            source_y = sy,
            target_y = sy + 2,
            source_model = model
        )
        
        close(
            response_change$location$mean_difference,
            c(0, 0)
        )
        
        close(
            response_change$performance$target$metrics["MSE"],
            4
        )
        
        missing <- ty
        missing[c(1L, 3L)] <- NA_real_
        
        result <- rs_shift(
            s, t,
            target_y = missing,
            source_model = model
        )
        
        stopifnot(
            result$performance$target$status == "partial",
            result$performance$target$observed_n == n - 2L,
            identical(
                result$performance$target$missing_outcome_ids,
                c("T1", "T3")
            )
        )
        
        close(
            result$performance$target$metrics["MSE"],
            .25
        )
    })
    
    verify("D3-11", {
        
        sg <- rep("common", n)
        tg <- rep("common", n)
        
        tg[1L] <- "small"
        tg[2L] <- NA_character_
        
        result <- rs_shift(
            s, t,
            source_y = sy,
            target_y = ty,
            source_model = model,
            source_groups = sg,
            target_groups = tg,
            group_levels = c("common", "small", "empty"),
            min_group = 5L
        )
        
        table <- result$subgroups$groups
        
        stopifnot(
            nrow(table) == 3L,
            table$target_n[table$group == "small"] == 1L,
            table$source_n[table$group == "empty"] == 0L,
            table$target_n[table$group == "empty"] == 0L,
            result$subgroups$missing_target_n == 1L,
            result$subgroups$details$small$status ==
                "insufficient_information",
            result$subgroups$details$empty$status ==
                "insufficient_information"
        )
        
        regions <- full$regions$table
        
        stopifnot(
            nrow(regions) == 3L * (ncol(t) + 1L)
        )
        
        for (name in unique(regions$variable)) {
            
            z <- regions[regions$variable == name, ]
            
            stopifnot(sum(z$assessment_n) == n)
        }
        
        finite <- is.finite(regions$mean_residual)
        
        close(
            regions$mean_residual[finite],
            rep(.5, sum(finite))
        )
    })
    
    verify("D3-12", {
        
        separated <- s
        
        separated[, 1L] <- separated[, 1L] + 100
        
        state <- get(".Random.seed", .GlobalEnv)
        
        kind <- RNGkind()
        
        result <- rs_shift(
            s, separated,
            domain = TRUE,
            domain_exchangeable = TRUE
        )
        
        d <- result$domain
        
        stopifnot(
            d$status == "available",
            identical(state, get(".Random.seed", .GlobalEnv)),
            identical(kind, RNGkind()),
            !length(intersect(
                d$training$source,
                d$evaluation$source
            )),
            !length(intersect(
                d$training$target,
                d$evaluation$target
            )),
            length(c(
                d$training$source,
                d$evaluation$source
            )) == n,
            length(c(
                d$training$target,
                d$evaluation$target
            )) == n
        )
        
        si <- match(
            d$training$source,
            paste0("S", seq_len(n))
        )
        
        ti <- match(
            d$training$target,
            paste0("T", seq_len(n))
        )
        
        training <- rbind(
            s[si, , drop = FALSE],
            separated[ti, , drop = FALSE]
        )
        
        close(
            d$preprocessing$center,
            colMeans(training)
        )
        
        close(
            d$preprocessing$scale,
            apply(training, 2, stats::sd)
        )
        
        close(
            d$metrics[c("balanced_accuracy", "AUC")],
            c(1, 1)
        )
        
        repeat_result <- rs_shift(
            s, separated,
            domain = TRUE,
            domain_exchangeable = TRUE
        )
        
        stopifnot(identical(
            d, repeat_result$domain
        ))
        
        stopifnot(
            rs_shift(
                s, separated, domain = TRUE
            )$domain$status == "unavailable"
        )
        
        flat <- cbind(
            x1 = rep(1, 8),
            x2 = rep(2, 8)
        )
        
        ties <- rs_shift(
            flat, flat,
            domain = TRUE,
            domain_exchangeable = TRUE
        )
        
        close(
            ties$domain$metrics[
                c("balanced_accuracy", "AUC")
            ],
            c(.5, .5)
        )
    })
    
    verify("D3-13", {
        
        z <- list(
            n = n,
            mean = colMeans(s),
            sd = apply(s, 2L, stats::sd)
        )
        
        limited <- rs_shift(
            target_x = t,
            source_summary = z,
            source_model = model,
            domain = TRUE,
            domain_exchangeable = TRUE
        )
        
        close(
            limited$location$mean_difference,
            shifted$location$mean_difference
        )
        
        close(
            limited$location$sd_ratio,
            shifted$location$sd_ratio
        )
        
        stopifnot(
            all(is.na(limited$distribution$source)),
            limited$ranges$status == "unavailable",
            limited$distance$status == "unavailable",
            limited$domain$status == "unavailable",
            !limited$information$source_covariance,
            limited$performance$target$status == "unavailable",
            is.na(
                limited$predictions$comparison$source_sd
            )
        )
        
        z$covariance <- stats::cov(s)
        
        rich <- rs_shift(
            target_x = t,
            source_summary = z,
            source_model = model
        )
        
        close(
            rich$predictions$comparison$source_sd,
            full$predictions$comparison$source_sd
        )
        
        close(
            rich$distance$target_squared_distance,
            full$distance$target_squared_distance
        )
        
        stopifnot(
            rich$distance$status == "partial",
            is.null(rich$distance$source_reference_quantiles)
        )
    })
    
    verify("D3-14", {
        
        reordered <- rs_shift(
            s, t[, c("x2", "x1")],
            source_model = model
        )
        
        close(
            reordered$location$mean_difference,
            full$location$mean_difference
        )
        
        close(
            reordered$predictions$comparison$mean_difference,
            full$predictions$comparison$mean_difference
        )
        
        rejects(rs_shift(
            unname(s), t
        ))
        
        duplicate <- t
        colnames(duplicate) <- c("x1", "x1")
        
        rejects(rs_shift(s, duplicate))
        
        rejects(rs_shift(
            s, t[, "x1", drop = FALSE]
        ))
        
        raw <- data.frame(
            y = sy,
            x1 = s[, 1],
            x2 = s[, 2]
        )
        
        lmfit <- stats::lm(
            y ~ I(x1^2) + x2,
            data = raw
        )
        
        canonical <- rs_source_model(
            model = lmfit,
            verification_data = raw
        )
        
        target <- as.data.frame(t)
        
        result <- rs_shift(
            raw, target,
            source_model = canonical
        )
        
        close(
            result$predictions$comparison$target_mean,
            mean(stats::predict(lmfit, target))
        )
        
        stopifnot(
            identical(
                result$predictors,
                canonical$predictors
            )
        )
    })
    
    verify("D3-15", {
        
        set.seed(2001)
        
        f <- rs_update(
            s, sy, t, ty,
            lambda = L,
            target_order = seq_len(n)
        )
        
        before <- serialize(f, NULL)
        
        result <- rs_shift(
            s, t,
            source_y = sy,
            target_y = ty,
            fit = f
        )
        
        stopifnot(
            identical(
                result$partition$target_assessment_ids,
                paste0("T", f$validation)
            ),
            identical(
                result$partition$target_adaptation_ids,
                paste0("T", f$adaptation)
            ),
            result$partition$target_role ==
                "selection_validation",
            identical(before, serialize(f, NULL))
        )
        
        close(
            result$performance$target$metrics["MSE"],
            mean(f$validation_losses[, "A"])
        )
        
        changed <- ty
        
        changed[f$adaptation] <- changed[f$adaptation] + 100
        
        altered <- rs_shift(
            s, t, target_y = changed, fit = f
        )
        
        close(
            altered$performance$target$metrics,
            result$performance$target$metrics
        )
        
        changed[f$validation] <- changed[f$validation] + 100
        
        rejects(rs_shift(
            s, t, target_y = changed, fit = f
        ))
        
        rejects(rs_shift(
            s, t,
            fit = f,
            target_assessment = f$adaptation
        ))
        
        rejects(rs_shift(
            s, t,
            fit = f,
            target_role = "independent_assessment"
        ))
    })
    
    verify("D3-16", {
        
        a <- cbind(
            equal = rep(1, 10),
            different = rep(2, 10),
            variable = seq_len(10)
        )
        
        b <- a
        
        b[, "different"] <- 3
        
        result <- rs_shift(a, b)
        
        stopifnot(
            is.na(result$location$standardized_mean_difference[1L]),
            is.na(result$location$standardized_mean_difference[2L]),
            identical(
                result$location$location_status[1:2],
                c(
                    "identical_constants_undefined_smd",
                    "different_constants_undefined_smd"
                )
            ),
            all(is.na(result$location$sd_ratio[1:2])),
            all(is.na(
                result$dependence$source[1:2, ]
            ))
        )
        
        close(
            result$location$mean_difference,
            c(0, 1, 0)
        )
        
        single <- rs_shift(
            s, t[1L, , drop = FALSE]
        )
        
        stopifnot(
            all(is.na(single$location$target_sd)),
            all(is.na(single$location$sd_ratio))
        )
        
        missing <- t
        missing[1L, 1L] <- NA_real_
        
        rejects(rs_shift(s, missing))
        
        invalid_summary <- list(
            n = n,
            mean = colMeans(s),
            covariance = matrix(
                c(1, 2, 2, 1),
                2L, 2L,
                dimnames = list(
                    colnames(s), colnames(s)
                )
            )
        )
        
        rejects(rs_shift(
            target_x = t,
            source_summary = invalid_summary
        ))
    })
    
    verify("D3-17", {
        
        set.seed(2001)
        
        f <- rs_update(
            s, sy, t, ty,
            lambda = L
        )
        
        before <- serialize(f, NULL)
        
        st <- rs_stability(f)
        
        snapshot <- serialize(st, NULL)
        
        d <- rs_shift(s, t, fit = f)
        
        report <- rs_report(
            fit = d,
            stability = st,
            display = FALSE,
            plots = FALSE
        )
        
        stopifnot(
            identical(before, serialize(f, NULL)),
            identical(snapshot, serialize(st, NULL)),
            identical(st, rs_stability(f)),
            identical(
                report$existing$stability, st
            )
        )
    })
    
    verify("D3-18", {
        
        raw <- rs_source_model(
            source_x = s,
            source_y = sy
        )
        
        raw_diagnostic <- rs_shift(
            raw, t
        )
        
        close(
            raw_diagnostic$location$mean_difference,
            shifted$location$mean_difference
        )
        
        stopifnot(
            !raw_diagnostic$information$target_predictions,
            raw_diagnostic$partition$source_role == "training"
        )
        
        xc <- sweep(
            s, 2L, colMeans(s), "-"
        )
        
        {
noise <- cos(seq_len(n))
noise <- noise - mean(noise)
aggregate_y <- sy + noise
yc <- aggregate_y - mean(aggregate_y)
}
        
        statistics <- list(
            n = n,
            x_mean = colMeans(s),
            y_mean = mean(aggregate_y),
            xx = crossprod(xc),
            xy = stats::setNames(
                drop(crossprod(xc, yc)),
                colnames(s)
            ),
            yy = sum(yc^2)
        )
        
        aggregate_model <- rs_source_model(
            coefficients = c(x1 = 1, x2 = -.4),
            intercept = 1,
            sufficient = statistics
        )
        
        aggregate <- rs_shift(
            aggregate_model, t,
            target_y = ty
        )
        
        close(
            aggregate$location$source_sd,
            full$location$source_sd
        )
        
        close(
            aggregate$predictions$comparison$source_mean,
            full$predictions$comparison$source_mean
        )
        
        # Compare aggregate MSE using nonzero residuals,
        # avoiding exact-fit cancellation at this test boundary.
        
        
{
  stopifnot(
    identical(
      names(aggregate$performance$source$metrics),
      c("mean_residual", "residual_sd", "MAE", "MSE", "RMSE")
    )
  )

  close(
    aggregate$performance$source$metrics["mean_residual"],
    mean(noise)
  )

  close(
    aggregate$performance$source$metrics["residual_sd"],
    stats::sd(noise)
  )

  close(
    aggregate$performance$source$metrics["MSE"],
    mean(noise^2)
  )

  close(
    aggregate$performance$source$metrics["RMSE"],
    sqrt(mean(noise^2))
  )

  alternative <- rs_shift(
    target_x = t,
    source_model = aggregate_model,
    source_summary = list(
      n = n,
      mean = colMeans(s) + 10,
      covariance = stats::cov(s)
    )
  )

  stopifnot(
    alternative$performance$source$status == "unavailable",
    all(is.na(alternative$performance$source$metrics))
  )

  exact_statistics <- list(
    n = 8L,
    x_mean = c(x1 = 0),
    y_mean = 1,
    xx = matrix(
      8, 1L, 1L,
      dimnames = list("x1", "x1")
    ),
    xy = c(x1 = 8),
    yy = 8
  )

  exact_model <- rs_source_model(
    coefficients = c(x1 = 1),
    intercept = 1,
    sufficient = exact_statistics
  )

  exact_result <- rs_shift(
    exact_model,
    cbind(x1 = rep(c(-1, 1), 4))
  )

  close(
    exact_result$performance$source$metrics[
      c("mean_residual", "residual_sd", "MSE", "RMSE")
    ],
    c(0, 0, 0, 0)
  )

  stopifnot(
    is.na(exact_result$performance$source$metrics["MAE"])
  )

  statistics$y_mean <- statistics$y_mean + 0.25
}

        
        aggregate_model <- rs_source_model(
            coefficients = c(x1 = 1, x2 = -.4),
            intercept = 1,
            sufficient = statistics
        )
        
        aggregate <- rs_shift(
            aggregate_model, t
        )
        
        stopifnot(
            is.na(
                aggregate$performance$source$metrics["MAE"]
            )
        )
        
        close(
            aggregate$performance$source$metrics["mean_residual"],
            .25
        )
        
        # Aggregate source-path availability remains unchanged.
        
        stopifnot(
            all(is.finite(
                rs_source_path(aggregate_model, L)
            ))
        )
        
        px <- t
        rownames(px) <- paste0("target-", seq_len(n))
        
        prediction <- stats::setNames(
            1 + t[, 1] - .4 * t[, 2],
            rownames(px)
        )
        
        pm <- rs_source_model(
            predictors = colnames(px),
            predictions = prediction
        )
        
        py <- stats::setNames(
            ty, rownames(px)
        )
        
        result <- rs_shift(
            source_x = s,
            target_x = px,
            target_y = py,
            source_model = pm
        )
        
        stopifnot(
            !result$information$source_predictions,
            result$information$target_predictions,
            result$information$prediction_only
        )
        
        close(
            result$performance$target$metrics["MSE"],
            .25
        )
        
        rejects(rs_shift(
            target_x = px,
            target_y = unname(py),
            source_model = pm
        ))
        
        altered <- px
        rownames(altered)[1L] <- "unknown"
        
        rejects(rs_shift(
            target_x = altered,
            source_model = pm
        ))
    })
    
    verify("D3-19", {
        
        snapshot <- serialize(full, NULL)
        
        report <- rs_report(
            fit = full,
            display = FALSE,
            plots = FALSE
        )
        
        audit <- rs_audit(fit = full, seed = 2001)
        
        stopifnot(
            identical(
                report$shift$availability,
                full$availability
            ),
            identical(
                report$shift$partition,
                full$partition
            ),
            identical(
                report$shift$provenance,
                full$provenance
            ),
            identical(
                audit$shift,
                report$shift
            ),
            !audit$metadata$seed_verified,
            identical(
                snapshot,
                serialize(full, NULL)
            ),
            identical(
                formals(rs_report),
                formals(ns$rs_d3_original_report)
            ),
            identical(
                formals(rs_audit),
                formals(ns$rs_d3_original_audit)
            )
        )
    })
    
    verify("D3-20", {
        
        config <- rs_validation(
            target = list(
                fold_id = rep(1:5, length.out = 20)
            )
        )
        
        parameters <- list(
            intercept = 1.5,
            beta = c(1, -.4),
            covariance = diag(c(1, .5)),
            error_variance = .2,
            mean = c(0, 0)
        )
        
        set.seed(2001)
        
        reference <- ns$rs_d2_original_update(
            s, sy, t, ty,
            target_order = seq_len(n),
            lambda = L,
            target_parameters = parameters,
            validation = config,
            uncertainty = rs_uncertainty(method = "iid")
        )
        
        set.seed(2001)
        
        ordinary <- rs_update(
            s, sy, t, ty,
            target_order = seq_len(n),
            lambda = L,
            target_parameters = parameters,
            validation = config,
            uncertainty = rs_uncertainty(method = "iid")
        )
        
        stopifnot(identical(reference, ordinary))
        
        before <- serialize(ordinary, NULL)
        
        d <- rs_shift(
            s, t,
            source_y = sy,
            target_y = ty,
            fit = ordinary
        )
        
        stopifnot(
            identical(before, serialize(ordinary, NULL)),
            identical(
                rs_target_risk(ordinary, parameters),
                rs_target_risk(reference, parameters)
            )
        )
        
        set.seed(2001)
        
        p <- rs_sensitivity(
            s, sy, t, ty,
            allocations = c(.5, .75),
            lambda = L,
            target_order = seq_len(n)
        )
        
        set.seed(2001)
        
        q <- ns$rs_d2_original_sensitivity(
            s, sy, t, ty,
            allocations = c(.5, .75),
            lambda = L,
            target_order = seq_len(n)
        )
        
        stopifnot(identical(p, q))
        
        actual <- rs_report(
            fit = ordinary,
            display = FALSE,
            plots = FALSE
        )
        
        expected <- ns$rs_d3_original_report(
            fit = ordinary,
            display = FALSE,
            plots = FALSE
        )
        
        stopifnot(identical(actual, expected))
    })
    
    verify("D3-21", {
        
        a <- serialize(s, NULL)
        b <- serialize(t, NULL)
        m <- serialize(model, NULL)
        
        state <- get(".Random.seed", .GlobalEnv)
        
        result <- rs_shift(
            s, t,
            source_model = model,
            domain = TRUE,
            domain_exchangeable = TRUE
        )
        
        stopifnot(
            identical(a, serialize(s, NULL)),
            identical(b, serialize(t, NULL)),
            identical(m, serialize(model, NULL)),
            identical(state, get(".Random.seed", .GlobalEnv))
        )
        
        rm(".Random.seed", envir = .GlobalEnv)
        
        invisible(rs_shift(
            s, t,
            domain = TRUE,
            domain_exchangeable = TRUE
        ))
        
        stopifnot(!exists(
            ".Random.seed", .GlobalEnv,
            inherits = FALSE
        ))
        
        set.seed(2001)
        
        state <- get(".Random.seed", .GlobalEnv)
        
        rejects(rs_shift(
            s, t,
            source_model = model,
            min_group = 1
        ))
        
        stopifnot(identical(
            state, get(".Random.seed", .GlobalEnv)
        ))
    })
    
    verify("D3-23", {
        
        stopifnot(requireNamespace(
            "ragg", quietly = TRUE
        ))
        
        types <- c(
            "location",
            "dispersion",
            "distribution",
            "correlation",
            "extrapolation",
            "predictions",
            "performance"
        )
        
        render <- function(object, type, available = TRUE) {
            
            path <- tempfile(fileext = ".png")
            
            ragg::agg_png(
                path,
                width = 1200,
                height = 850,
                units = "px",
                res = 120
            )
            
            device <- grDevices::dev.cur()
            
            on.exit({
                
                if (device %in% grDevices::dev.list()) {
                    grDevices::dev.off(device)
                }
                
                unlink(path)
                
            }, add = TRUE)
            
            graphics::par(
                mar = c(4, 5, 3, 2),
                las = 0
            )
            
            fields <- c(
                "mar", "mfrow", "las",
                "cex", "cex.axis", "cex.lab"
            )
            
            before <- graphics::par(fields)
            
            output <- graphics::plot(
                object, type = type
            )
            
            after <- graphics::par(fields)
            
            stopifnot(
                identical(before, after),
                identical(output$available, available)
            )
            
            grDevices::dev.off(device)
            
            stopifnot(
                file.exists(path),
                file.info(path)$size > 1000
            )
            
            cat("GRAPHICAL_PASS ", type, "\n", sep = "")
            
            output
        }
        
        for (type in types) {
            
            output <- render(full, type)
            
            if (type == "correlation") {
                
                stopifnot(
                    identical(
                        output$rendered_matrix,
                        t(output$matrix[
                            rev(seq_len(nrow(output$matrix))),
                            ,
                            drop = FALSE
                        ])
                    ),
                    identical(
                        output$y_labels,
                        rev(output$x_labels)
                    )
                )
            }
            
            if (type == "performance") {
                
                close(
                    output$residuals,
                    rep(.5, n)
                )
            }
        }
        
        unavailable <- rs_shift(
            target_x = t,
            source_summary = list(
                n = n,
                mean = colMeans(s)
            )
        )
        
        render(
            unavailable,
            "extrapolation",
            available = FALSE
        )
        
        render(
            unavailable,
            "performance",
            available = FALSE
        )
    })
    
    cat("D3_INDEPENDENT_TESTS_COMPLETE\n")
    
    invisible(TRUE)
}

d3_tests()
