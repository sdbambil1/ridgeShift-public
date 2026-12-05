d2_tests <-
function() {
    
    library(ridgeShift)
    
    ns <- asNamespace("ridgeShift")
    
    initial <- ns$rs_q7_get_rng()
    
    on.exit(
        ns$rs_q7_restore_rng(initial),
        add = TRUE
    )
    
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
        
        cat("D2_GATE_PASS ", id, "\n", sep = "")
    }
    
    close <- function(x, y, tolerance = 1e-8) {
        
        stopifnot(
            length(x) == length(y),
            all(is.finite(x)),
            all(is.finite(y))
        )
        
        absolute <- max(abs(x - y))
        
        relative <- max(
            abs(x - y) / pmax(1, abs(x), abs(y))
        )
        
        cat("Maximum absolute discrepancy:", absolute, "\n")
        cat("Maximum scaled relative discrepancy:", relative, "\n")
        
        stopifnot(relative <= tolerance)
    }
    
    rejects <- function(expression) {
        
        result <- tryCatch(
            force(expression),
            error = identity
        )
        
        stopifnot(inherits(result, "error"))
    }
    
    qr_path <- function(x, y, L) {
        
        p <- ncol(x)
        
        vapply(
            L,
            function(l) {
                
                penalty <- cbind(
                    rep(0, p),
                    sqrt(nrow(x) * l) * diag(p)
                )
                
                drop(qr.solve(
                    rbind(cbind(1, x), penalty),
                    c(y, rep(0, p)),
                    tol = 1e-12
                ))
            },
            numeric(p + 1L)
        )
    }
    
    cv_reference <- function(x, y, L, folds) {
        
        losses <- matrix(
            NA_real_, nrow(x), length(L)
        )
        
        for (fold in sort(unique(folds))) {
            
            test <- folds == fold
            
            b <- qr_path(
                x[!test, , drop = FALSE], y[!test], L
            )
            
            losses[test, ] <- (
                y[test] -
                    cbind(1, x[test, , drop = FALSE]) %*% b
            )^2
        }
        
        colMeans(losses)
    }
    
    set.seed(2001)
    
    n <- 40L
    
    sx <- cbind(
        x1 = seq_len(50L) / 10,
        x2 = cos(seq_len(50L) / 3)
    )
    
    sy <- 1 + sx[, 1L] - 0.4 * sx[, 2L] +
        0.1 * sin(seq_len(50L))
    
    tx <- cbind(
        x1 = seq_len(n) / 8,
        x2 = sin(seq_len(n) / 4)
    )
    
    ty <- 1.6 + tx[, 1L] - 0.4 * tx[, 2L] +
        0.07 * cos(seq_len(n))
    
    L <- c(0.01, 0.1, 1)
    ord <- seq_len(n)
    
    coefficient <- rs_source_model(
        coefficients = c(x1 = 1, x2 = -0.4),
        intercept = 1,
        provenance = "D2 deterministic synthetic source"
    )
    
    before <- serialize(coefficient, NULL)
    
    update <- function(
        source, validation = NULL,
        uncertainty = NULL, target_parameters = NULL
    ) {
        
        set.seed(2001)
        
        rs_update(
            source,
            target_x = tx,
            target_y = ty,
            target_order = ord,
            lambda = L,
            validation = validation,
            uncertainty = uncertainty,
            target_parameters = target_parameters
        )
    }
    
    verify("D2-02", {
        
        stopifnot(
            inherits(coefficient, "ridge_source_model"),
            coefficient$family == "gaussian",
            coefficient$capabilities[["retain"]],
            !coefficient$capabilities[["pooled_cv"]]
        )
        
        raw <- rs_source_model(
            source_x = sx, source_y = sy
        )
        
        stopifnot(
            raw$capabilities[["pooled_cv"]],
            summary(raw)$source_n == nrow(sx)
        )
        
        close(
            rs_source_path(raw, L),
            qr_path(sx, sy, L)
        )
    })
    
    verify("D2-03", {
        
        expected <- 1 + tx[, 1L] - 0.4 * tx[, 2L]
        
        close(predict(coefficient, tx), expected)
        
        reordered <- rs_source_model(
            coefficients = c(x2 = -0.4, x1 = 1),
            predictors = c("x1", "x2"),
            intercept = 1
        )
        
        close(predict(reordered, tx), expected)
        
        rejects(rs_source_model(
            coefficients = c(x1 = Inf, x2 = 1)
        ))
        
        rejects(rs_source_model(
            coefficients = c(x1 = 1, x1 = 2)
        ))
    })
    
    verify("D2-04", {
        
        d <- data.frame(
            y = sy,
            x1 = sx[, 1L],
            x2 = sx[, 2L],
            f = factor(rep(c("a", "b"), 25L))
        )
        
        models <- list(
            stats::lm(y ~ x1 + x2, data = d),
            stats::lm(y ~ I(x1^2) + x2 + f, data = d),
            stats::lm(y ~ poly(x1, 2) + x2, data = d),
            stats::lm(y ~ x1 + x2 - 1, data = d)
        )
        
        for (model in models) {
            
            canonical <- rs_source_model(
                model = model,
                verification_data = d
            )
            
            close(
                predict(canonical, d),
                predict(model, d)
            )
        }
        
        rejects(rs_source_model(
            model = stats::lm(
                y ~ x1 + I(2 * x1), data = d
            )
        ))
        
        rejects(rs_source_model(
            model = stats::lm(
                y ~ x1, data = d,
                weights = rep(1, nrow(d))
            )
        ))
        
        rejects(rs_source_model(
            model = stats::lm(
                y ~ x1 + offset(x2), data = d
            )
        ))
        
        transformed <- rs_source_model(
            model = models[[2L]],
            verification_data = d
        )
        
        unseen <- d
        unseen$f <- factor(rep("unseen", nrow(d)))
        
        rejects(predict(transformed, unseen))
    })
    
    if (requireNamespace("glmnet", quietly = TRUE)) {
        
        verify("D2-05", {
            
            models <- list(
                glmnet::glmnet(
                    sx, sy, alpha = 0,
                    lambda = L, standardize = TRUE
                ),
                glmnet::glmnet(
                    sx, sy, alpha = 0,
                    lambda = L, standardize = FALSE
                )
            )
            
            for (g in models) {
                
                selected <- g$lambda[2L]
                
                canonical <- rs_source_model(
                    model = g, lambda = selected,
                    verification_data = tx
                )
                
                close(
                    predict(canonical, tx),
                    as.numeric(predict(
                        g, newx = tx, s = selected
                    ))
                )
                
                stopifnot(
                    canonical$fitting$prediction_verified,
                    !canonical$fitting$ridge_objective_equivalence,
                    !canonical$capabilities[["retune"]]
                )
                
                fit <- update(canonical)
                
                stopifnot(
                    !fit$d2$eligibility$available[3L],
                    !fit$d2$eligibility$available[4L]
                )
            }
            
            g <- glmnet::glmnet(
                sx, sy, alpha = 0.5, lambda = L
            )
            
            rejects(rs_source_model(
                model = g, lambda = g$lambda[1L]
            ))
        })
        
    } else {
        
        cat("D2_GATE_REVIEW D2-05\n")
    }
    
    verify("D2-06", {
        
        px <- tx
        rownames(px) <- paste0("T", seq_len(n))
        
        py <- stats::setNames(ty, rownames(px))
        
        pr <- stats::setNames(
            predict(coefficient, px), rownames(px)
        )
        
        object <- rs_source_model(
            predictors = colnames(px),
            predictions = rev(pr)
        )
        
        set.seed(2001)
        
        fit <- rs_update(
            object,
            target_x = px,
            target_y = py,
            target_order = ord,
            lambda = L
        )
        
        ai <- fit$adaptation
        vi <- fit$validation
        
        delta <- mean(py[ai] - pr[ai])
        
        close(fit$validation_predictions[, "A"], pr[vi])
        close(fit$validation_predictions[, "B"], pr[vi] + delta)
        
        stopifnot(
            all(is.na(fit$coefficients[, c("A", "B")])),
            identical(
                fit$d2$eligibility$available,
                c(TRUE, TRUE, FALSE, FALSE, TRUE)
            )
        )
        
        rejects(predict(object, newdata = px))
        rejects(predict(object, ids = "unknown"))
        
        rejects(rs_update(
            object,
            target_x = px,
            target_y = unname(py),
            target_order = ord,
            lambda = L
        ))
        
        retained <- fit
        retained$decisions$F$selected <- "A"
        
        close(predict(retained, px), pr)
        
        changed <- px
        changed[1L, 1L] <- changed[1L, 1L] + 1
        
        rejects(predict(retained, changed))
        rejects(rs_target_risk(fit, list()))
    })
    
    verify("D2-07", {
        
        close(
            predict(coefficient, tx[, c("x2", "x1")]),
            predict(coefficient, tx)
        )
        
        rejects(predict(
            coefficient, tx[, "x1", drop = FALSE]
        ))
        
        duplicate <- tx
        colnames(duplicate) <- c("x1", "x1")
        rejects(predict(coefficient, duplicate))
        
        incompatible <- tx
        colnames(incompatible) <- c("x1", "z")
        rejects(predict(coefficient, incompatible))
        
        center <- c(x1 = 2, x2 = -1)
        scale <- c(x1 = 3, x2 = 2)
        b <- c(x1 = 0.7, x2 = -0.2)
        
        transformed <- rs_source_model(
            coefficients = b,
            intercept = 1.5,
            center = center,
            scale = scale
        )
        
        z <- sweep(
            sweep(tx, 2L, center, "-"),
            2L, scale, "/"
        )
        
        close(
            predict(transformed, tx),
            drop(1.5 + z %*% b)
        )
    })
    
    fit <- update(coefficient)
    
    verify("D2-08", {
        
        close(fit$coefficients[, "A"], c(1, 1, -0.4))
        
        expected <- 1 + tx[, 1L] - 0.4 * tx[, 2L]
        
        close(
            fit$validation_predictions[, "A"],
            expected[fit$validation]
        )
    })
    
    verify("D2-09", {
        
        ai <- fit$adaptation
        
        expected <- mean(
            ty[ai] - tx[ai, 1L] + 0.4 * tx[ai, 2L]
        )
        
        close(
            fit$coefficients[, "B"],
            c(expected, 1, -0.4)
        )
        
        changed <- ty
        changed[fit$validation] <-
            changed[fit$validation] + 100
        
        set.seed(2001)
        
        altered <- rs_update(
            coefficient,
            target_x = tx,
            target_y = changed,
            target_order = ord,
            lambda = L
        )
        
        close(
            altered$coefficients[, "B"],
            fit$coefficients[, "B"]
        )
    })
    
    path <- qr_path(sx, sy, L)
    
    rownames(path) <- c("(Intercept)", colnames(sx))
    
    path_source <- rs_source_model(
        coefficients = c(x1 = 1, x2 = -0.4),
        intercept = 1,
        path = path,
        path_lambda = L,
        path_objective =
            "ridgeShift_mean_mse_l2_unpenalized_intercept"
    )
    
    verify("D2-10", {
        
        pfit <- update(path_source)
        
        ai <- pfit$adaptation
        
        expected <- colMeans(
            (ty[ai] - cbind(1, tx[ai, ]) %*% path)^2
        )
        
        close(pfit$tuning$retuning_mse, expected)
        
        close(
            pfit$coefficients[, "C"],
            path[, which.min(expected)]
        )
        
        stopifnot(
            pfit$d2$eligibility$available[3L],
            !fit$d2$eligibility$available[3L]
        )
        
        rejects(rs_source_model(
            coefficients = c(x1 = 1, x2 = -0.4),
            path = path,
            path_lambda = L,
            path_objective = "unknown"
        ))
        
        short <- rs_source_model(
            coefficients = c(x1 = 1, x2 = -0.4),
            path = path[, 1:2, drop = FALSE],
            path_lambda = L[1:2],
            path_objective =
                "ridgeShift_mean_mse_l2_unpenalized_intercept"
        )
        
        stopifnot(!update(short)$d2$eligibility$available[3L])
    })
    
    full_source <- rs_source_model(
        coefficients = c(x1 = 1, x2 = -0.4),
        intercept = 1,
        source_x = sx,
        source_y = sy
    )
    
    full_fit <- update(full_source)
    
    verify("D2-11", {
        
        ai <- full_fit$adaptation
        
        px <- rbind(sx, tx[ai, , drop = FALSE])
        py <- c(sy, ty[ai])
        
        cv <- full_fit$tuning$pooled
        
        expected <- cv_reference(px, py, L, cv$fold_id)
        
        close(cv$mse, expected)
        
        close(
            full_fit$coefficients[, "D"],
            qr_path(px, py, L[which.min(expected)])[, 1L]
        )
        
        xm <- colMeans(sx)
        ym <- mean(sy)
        xc <- sweep(sx, 2L, xm, "-")
        yc <- sy - ym
        
        statistics <- list(
            n = nrow(sx),
            x_mean = xm,
            y_mean = ym,
            xx = crossprod(xc),
            xy = stats::setNames(
                drop(crossprod(xc, yc)), colnames(sx)
            ),
            yy = sum(yc^2)
        )
        
        aggregate <- rs_source_model(
            coefficients = c(x1 = 1, x2 = -0.4),
            intercept = 1,
            sufficient = statistics
        )
        
        close(rs_source_path(aggregate, L), path)
        
        close(
            rs_source_path(
                aggregate, L,
                adaptation_x = tx[ai, , drop = FALSE],
                adaptation_y = ty[ai]
            ),
            qr_path(px, py, L)
        )
        
        afit <- update(aggregate)
        
        stopifnot(
            afit$d2$eligibility$available[3L],
            !afit$d2$eligibility$available[4L],
            all(is.na(afit$validation_losses[, "D"]))
        )
    })
    
    verify("D2-12", {
        
        ai <- fit$adaptation
        
        xa <- tx[ai, , drop = FALSE]
        ya <- ty[ai]
        
        expected <- cv_reference(
            xa, ya, L, fit$tuning$target$fold_id
        )
        
        close(fit$tuning$target$mse, expected)
        
        close(
            fit$coefficients[, "E"],
            qr_path(
                xa, ya, L[which.min(expected)]
            )[, 1L]
        )
        
        unrelated <- rs_source_model(
            coefficients = c(x1 = -5, x2 = 4),
            intercept = 20
        )
        
        close(
            update(unrelated)$coefficients[, "E"],
            fit$coefficients[, "E"]
        )
        
        cfg <- rs_validation(
            target = list(
                fold_id = rep(1:5, length.out = 20L)
            )
        )
        
        close(
            update(coefficient, validation = cfg)$coefficients[, "E"],
            update(full_source, validation = cfg)$coefficients[, "E"]
        )
    })
    
    verify("D2-13", {
        
        eligible <- LETTERS[1:5][
            fit$d2$eligibility$available
        ]
        
        losses <- fit$validation_losses
        mse <- colMeans(losses[, eligible, drop = FALSE])
        
        updates <- setdiff(eligible, "A")
        
        best <- updates[which.min(mse[updates])]
        
        d <- losses[, "A"] - losses[, best]
        
        expected_G <- if (
            mean(d) > stats::sd(d) / sqrt(length(d))
        ) best else "A"
        
        stopifnot(
            fit$decisions$F$selected ==
                eligible[which.min(mse[eligible])],
            fit$decisions$G$selected == expected_G
        )
        
        tied <- matrix(
            NA_real_, 5L, 5L,
            dimnames = list(NULL, LETTERS[1:5])
        )
        
        tied[, c("A", "B", "E")] <- 1
        
        flags <- stats::setNames(
            c(TRUE, TRUE, FALSE, FALSE, TRUE),
            LETTERS[1:5]
        )
        
        choices <- ns$rs_d2_select(tied, flags)
        
        stopifnot(
            choices$F$selected == "A",
            choices$G$selected == "A",
            choices$G$best_update == "B"
        )
        
        all_available <- stats::setNames(
            rep(TRUE, 5L), LETTERS[1:5]
        )
        
        stopifnot(identical(
            ns$rs_d2_select(
                full_fit$validation_losses, all_available
            )$G,
            ns$rs_select_candidate(
                full_fit$validation_losses, "conservative"
            )
        ))
    })
    
    verify("D2-14", {
        
        stopifnot(
            identical(fit$adaptation, 1:20),
            identical(fit$validation, 21:40)
        )
        
        folds <- rep(1:5, length.out = 20L)
        
        cfg <- rs_validation(
            target = list(fold_id = folds)
        )
        
        explicit <- update(coefficient, validation = cfg)
        
        close(
            explicit$tuning$target$mse,
            cv_reference(
                tx[1:20, , drop = FALSE],
                ty[1:20], L, folds
            )
        )
        
        registry <- rs_allocation_registry(
            c(0.5, 0.75), seed = 2001
        )
        
        cfg <- rs_validation(
            randomization = "registry",
            registry = registry
        )
        
        set.seed(2001)
        
        state <- ns$rs_q7_get_rng()
        
        p <- rs_sensitivity(
            coefficient,
            target_x = tx,
            target_y = ty,
            allocations = c(0.5, 0.75),
            lambda = L,
            validation = cfg
        )
        
        stopifnot(identical(state, ns$rs_q7_get_rng()))
        
        q <- rs_sensitivity(
            coefficient,
            target_x = tx,
            target_y = ty,
            allocations = c(0.75, 0.5),
            lambda = L,
            validation = cfg
        )
        
        close(
            p$fits[[1L]]$coefficients[, c("A", "B", "E")],
            q$fits[[2L]]$coefficients[, c("A", "B", "E")]
        )
        
        stopifnot(
            length(p$fits[[2L]]$adaptation) == 30L,
            !length(intersect(
                p$fits[[1L]]$adaptation,
                p$fits[[1L]]$validation
            ))
        )
    })
    
    verify("D2-15", {
        
        parameters <- list(
            intercept = 1.6,
            beta = c(1, -0.4),
            covariance = diag(c(2, 0.5)),
            error_variance = 0.2,
            mean = c(1, -0.5)
        )
        
        result <- rs_target_risk(fit, parameters)
        
        for (candidate in result$oracle_scope) {
            
            b <- fit$coefficients[, candidate]
            
            e <- parameters$beta - b[-1L]
            
            expected <- parameters$error_variance +
                (
                    parameters$intercept - b[1L] +
                        sum(parameters$mean * e)
                )^2 +
                drop(crossprod(
                    e, parameters$covariance %*% e
                ))
            
            close(
                result$candidate_risk[candidate],
                expected
            )
        }
        
        stopifnot(
            identical(
                result$oracle_scope, c("A", "B", "E")
            ),
            all(result$selection_regret >= 0)
        )
        
        ufit <- update(
            coefficient,
            uncertainty = rs_uncertainty(method = "iid")
        )
        
        d <- sweep(
            -ufit$validation_losses[, c("B", "E")],
            1L,
            ufit$validation_losses[, "A"],
            "+"
        )
        
        close(
            ufit$d2$uncertainty$covariance,
            stats::cov(d) / nrow(d)
        )
        
        hfit <- update(
            coefficient,
            uncertainty = rs_uncertainty(
                method = "hac",
                lag = 0,
                time = seq_len(n)
            )
        )
        
        close(
            hfit$d2$uncertainty$covariance,
            stats::cov(d) / nrow(d)
        )
        
        rejects(rs_compare_risk(
            data.frame(
                oracle_scope = c("A,B,E", "A,B,C,D,E")
            )
        ))
    })
    
    verify("D2-16", {
        
        stability <- rs_stability(
            fit,
            near_tie = 0.01,
            materiality = 0.01
        )
        
        stopifnot(
            inherits(stability, "ridge_stability"),
            identical(
                stability$candidates$available,
                c(TRUE, TRUE, FALSE, FALSE, TRUE)
            ),
            all(is.na(
                stability$candidates$validation_mse[c(3L, 4L)]
            ))
        )
        
        set.seed(2001)
        
        profile <- rs_sensitivity(
            coefficient,
            target_x = tx,
            target_y = ty,
            allocations = c(0.5, 0.75),
            target_order = ord,
            lambda = L
        )
        
        diagnostic <- rs_stability(profile)
        
        stopifnot(
            nrow(diagnostic$candidates) == 10L,
            sum(diagnostic$candidates$available) == 6L
        )
    })
    
    verify("D2-17", {
        
        stability <- rs_stability(fit)
        
        report <- rs_report(
            fit = fit,
            stability = stability,
            display = FALSE,
            plots = FALSE
        )
        
        audit <- rs_audit(
            fit = fit,
            stability = stability,
            seed = 2001
        )
        
        stopifnot(
            identical(
                report$source_model$fit$candidates,
                audit$source_model$fit$candidates
            ),
            identical(
                audit$source_model$fit$source$provenance,
                coefficient$provenance
            ),
            identical(report$stability, stability),
            !audit$metadata$seed_verified
        )
    })
    
    verify("D2-18", {
        
        raw <- rs_source_model(
            source_x = sx, source_y = sy
        )
        
        configs <- list(
            NULL,
            rs_validation(
                randomization = "registry",
                registry = rs_allocation_registry(
                    c(0.5, 0.75), seed = 2001
                )
            )
        )
        
        for (cfg in configs) {
            
            set.seed(2001)
            
            original <- ns$rs_d2_original_update(
                sx, sy, tx, ty,
                target_order = ord,
                lambda = L,
                validation = cfg
            )
            
            original_rng <- ns$rs_q7_get_rng()
            
            set.seed(2001)
            
            ordinary <- rs_update(
                sx, sy, tx, ty,
                target_order = ord,
                lambda = L,
                validation = cfg
            )
            
            stopifnot(
                identical(original, ordinary),
                identical(original_rng, ns$rs_q7_get_rng())
            )
            
            set.seed(2001)
            
            canonical <- rs_update(
                raw,
                target_x = tx,
                target_y = ty,
                target_order = ord,
                lambda = L,
                validation = cfg
            )
            
            stopifnot(identical(
                original_rng, ns$rs_q7_get_rng()
            ))
            
            attr(canonical, "ridgeShift_source_model") <- NULL
            
            stopifnot(identical(original, canonical))
            
            set.seed(2001)
            
            p <- ns$rs_d2_original_sensitivity(
                sx, sy, tx, ty,
                allocations = c(0.5, 0.75),
                target_order = ord,
                lambda = L,
                validation = cfg
            )
            
            set.seed(2001)
            
            q <- rs_sensitivity(
                raw,
                target_x = tx,
                target_y = ty,
                allocations = c(0.5, 0.75),
                target_order = ord,
                lambda = L,
                validation = cfg
            )
            
            attr(q, "ridgeShift_source_model") <- NULL
            
            q$fits <- lapply(q$fits, function(z) {
                attr(z, "ridgeShift_source_model") <- NULL
                z
            })
            
            stopifnot(identical(p, q))
        }
    })
    
    verify("D2-19", {
        
        stopifnot(identical(
            before, serialize(coefficient, NULL)
        ))
        
        set.seed(2001)
        
        state <- ns$rs_q7_get_rng()
        
        rejects(rs_update(
            coefficient,
            target_x = tx[1:5, , drop = FALSE],
            target_y = ty[1:5],
            lambda = L
        ))
        
        stopifnot(identical(
            state, ns$rs_q7_get_rng()
        ))
        
        rejects(rs_update(
            coefficient,
            target_x = tx,
            target_y = ty,
            allocation = 0,
            lambda = L
        ))
        
        rejects(rs_update(
            coefficient,
            target_x = tx,
            target_y = ty,
            target_order = rep(1L, n),
            lambda = L
        ))
        
        rejects(rs_update(
            coefficient,
            target_x = tx,
            target_y = ty,
            lambda = c(0.1, 0.1)
        ))
        
        stopifnot(
            all(is.na(
                fit$validation_losses[, c("C", "D")]
            )),
            all(
                fit$d2$eligibility$status[c(3L, 4L)] ==
                    "structurally_unavailable"
            )
        )
        
        zero <- rs_source_model(
            coefficients = c(x1 = 0, x2 = 0)
        )
        
        close(predict(zero, tx), rep(0, n))
        
        stopifnot(identical(
            before, serialize(coefficient, NULL)
        ))
    })
    
    cat("D2_INDEPENDENT_TESTS_COMPLETE\n")
    
    invisible(TRUE)
}

d2_tests()
