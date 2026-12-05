

# D5-15 native formula resolution regression.
# A test-local helper must not mask stats::offset().

local({

    library(ridgeShift)

    ns <- asNamespace("ridgeShift")

    fit_offset <- get(
        "rs_d5_offset",
        envir = ns,
        inherits = FALSE
    )

    k <- seq_len(80L)

    d <- data.frame(
        x1 = sin(k * .43),
        x2 = cos(k * .31),
        y = rep(c(0, 1, 1, 0), length.out = length(k))
    )

    # Negative control: reproduce the exact original
    # lexical name-resolution defect.

    original_error <- local({

        offset <- fit_offset

        tryCatch(
            stats::glm(
                y ~ x1 + x2 + offset(x1),
                data = d,
                family = stats::binomial()
            ),
            error = identity
        )
    })

    stopifnot(
        inherits(original_error, "error"),
        grepl(
            "invalid type (list)",
            conditionMessage(original_error),
            fixed = TRUE
        )
    )

    cat("D5_OFFSET_COLLISION_REPRODUCED\n")

    # Positive control: the unchanged formula now uses
    # the genuine native offset function.

    g <- stats::glm(
        y ~ x1 + x2 + offset(x1),
        data = d,
        family = stats::binomial()
    )

    stopifnot(
        inherits(g, "glm"),
        isTRUE(g$converged),
        identical(
            as.numeric(stats::model.offset(
                stats::model.frame(g)
            )),
            as.numeric(d$x1)
        )
    )

    # The model is successfully constructed.
    # The rejection must now originate from ridgeShift.

    e <- tryCatch(
        rs_source_model(model = g),
        error = identity
    )

    stopifnot(
        inherits(e, "error"),
        grepl(
            "Unsupported binomial glm configuration",
            conditionMessage(e),
            fixed = TRUE
        )
    )

    # Also verify the separate call-argument offset form.

    g2 <- stats::glm(
        y ~ x1 + x2,
        data = d,
        offset = x1,
        family = stats::binomial()
    )

    stopifnot(
        inherits(g2, "glm"),
        identical(
            as.numeric(g2$offset),
            as.numeric(d$x1)
        )
    )

    e2 <- tryCatch(
        rs_source_model(model = g2),
        error = identity
    )

    stopifnot(
        inherits(e2, "error"),
        grepl(
            "Unsupported binomial glm configuration",
            conditionMessage(e2),
            fixed = TRUE
        )
    )

    # Ensure an otherwise compatible model is accepted.
    # This prevents an indiscriminate rejection from
    # satisfying the negative controls.

    g3 <- stats::glm(
        y ~ x1 + x2,
        data = d,
        family = stats::binomial()
    )

    imported <- rs_source_model(model = g3)

    expected <- as.numeric(stats::predict(
        g3, newdata = d, type = "response"
    ))

    observed <- as.numeric(stats::predict(
        imported, newdata = d, type = "response"
    ))

    stopifnot(
        inherits(imported, "ridge_logistic_source"),
        isTRUE(all.equal(
            observed, expected,
            tolerance = 1e-10
        ))
    )

    cat("D5_OFFSET_FIXTURE_CONTRACT_COMPLETE\n")
})




# D5 validation-plan adapter regression.
#
# The authenticated Q7 builder returns a wrapper.
# The binary tuning engine requires its inner plan.
# The underlying Q7 validator must remain strict.

local({

    library(ridgeShift)

    ns <- asNamespace("ridgeShift")

    q7 <- get("rs_q7_q4", ns, inherits = FALSE)

    build <- get("rs_q7_plan", ns, inherits = FALSE)

    adapter <- get("rs_d5_plan", ns, inherits = FALSE)

    tune <- get("rs_d5_tune", ns, inherits = FALSE)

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

    k <- seq_len(20L)

    ids <- paste0("Contract-", k)

    meta <- list(ids = ids)

    spec <- list(
        method = "ordinary",
        k = 5L
    )

    # Reproduce the original error independently.

    wrapper <- build(
        spec,
        meta,
        "contract",
        draw = function(n) seq_len(n)
    )

    stopifnot(
        is.list(wrapper$plan),
        is.null(wrapper$n),
        wrapper$plan$n == length(k),
        identical(wrapper$plan$ids, ids)
    )

    rejected(
        q7$validate_plan(wrapper),
        "Invalid observation count"
    )

    cat("D5 adapter negative control: original defect reproduced\n")

    # Positive control: extraction of the genuine plan.

    corrected <- adapter(
        spec, meta, "contract"
    )

    stopifnot(
        identical(corrected, wrapper$plan),
        identical(corrected$ids, ids),
        corrected$n == length(k)
    )

    validation <- q7$validate_plan(corrected)

    stopifnot(
        validation$assessed_occurrences == length(k),
        all(validation$coverage == 1L)
    )

    # Default ordinary folds use the same validated shape.

    default_plan <- adapter(
        NULL, meta, "default"
    )

    stopifnot(
        default_plan$n == length(k),
        length(default_plan$splits) == 5L
    )

    # Caller-supplied plans are preserved exactly.

    explicit <- adapter(
        list(plan = corrected),
        meta,
        "explicit"
    )

    stopifnot(identical(explicit, corrected))

    # Grouped validation still enforces group separation.

    grouped_meta <- list(
        ids = ids,
        groups = rep(
            paste0("Group-", seq_len(10L)),
            each = 2L
        )
    )

    grouped_spec <- list(
        method = "grouped",
        k = 5L
    )

    grouped <- adapter(
        grouped_spec,
        grouped_meta,
        "grouped",
        restriction = "grouped"
    )

    stopifnot(
        grouped$method == "grouped",
        grouped$n == length(k)
    )

    invisible(q7$validate_plan(grouped))

    for (split in grouped$splits) {

        stopifnot(
            !length(intersect(
                grouped_meta$groups[split$train],
                grouped_meta$groups[split$assess]
            ))
        )
    }

    # Chronological validation still enforces information
    # availability and strict temporal ordering.

    temporal_meta <- list(
        ids = ids,
        time = k,
        label_available = k,
        predictor_available = k
    )

    temporal <- adapter(
        list(
            method = "chronological",
            initial = 6L,
            horizon = 2L
        ),
        temporal_meta,
        "chronological",
        restriction = "chronological"
    )

    invisible(q7$validate_plan(temporal))

    stopifnot(
        temporal$method == "expanding",
        temporal$n == length(k)
    )

    for (split in temporal$splits) {

        origin <- min(
            temporal$decision_time[split$assess]
        )

        stopifnot(
            max(temporal$time[split$train]) <
                min(temporal$time[split$assess]),
            all(
                temporal$label_available[split$train] <
                    origin
            ),
            all(
                temporal$predictor_available[split$train] <=
                    origin
            )
        )
    }

    # Disabled tuning remains explicitly unavailable.

    stopifnot(is.null(
        adapter(
            list(disabled = TRUE),
            meta,
            "disabled"
        )
    ))

    # Invalid observation counts must still fail.

    malformed <- corrected
    malformed$n <- NULL

    rejected(
        adapter(
            list(plan = malformed),
            meta,
            "invalid-count"
        ),
        "Invalid observation count"
    )

    # Invalid observation identities must still fail.

    malformed <- corrected
    malformed$ids[1L] <- "Wrong-ID"

    rejected(
        adapter(
            list(plan = malformed),
            meta,
            "invalid-identities"
        ),
        "identities"
    )

    # Training-assessment overlap must still fail.

    malformed <- corrected

    malformed$splits[[1L]]$train <- c(
        malformed$splits[[1L]]$train,
        malformed$splits[[1L]]$assess[1L]
    )

    rejected(
        adapter(
            list(plan = malformed),
            meta,
            "overlap"
        ),
        "overlap"
    )

    # Delayed labels must still invalidate an explicit
    # historical plan when used before their availability.

    delayed <- temporal_meta

    delayed$label_available[1L] <- 100

    rejected(
        adapter(
            list(plan = temporal),
            delayed,
            "future-label",
            restriction = "chronological"
        ),
        "unavailable training labels"
    )

    # Substantive numerical test:
    # the actual corrected plan reaches logistic tuning.

    x <- cbind(
        x1 = sin(k / 3),
        x2 = cos(k / 4)
    )

    y <- rep(c(0, 1, 1, 0), length.out = length(k))

    lambda <- c(.03, .1, .3)

    result <- tune(
        x, y, lambda,
        corrected,
        "log_loss"
    )

    stopifnot(
        result$status == "available",
        !is.na(result$index),
        all(is.finite(result$scores)),
        result$assessment_occurrences == length(k),
        identical(result$plan, corrected),
        result$index == which.min(result$scores)
    )

    # Reconstruct occurrence-weighted loss directly
    # from the individual held-out observations.

    numerator <- numeric(length(lambda))
    denominator <- 0L

    for (record in result$records) {

        numerator <- numerator +
            colSums(record$losses)

        denominator <- denominator +
            nrow(record$losses)
    }

    stopifnot(
        denominator == length(k),
        isTRUE(all.equal(
            result$scores,
            numerator / denominator,
            tolerance = 1e-12
        ))
    )

    # Do not permit an unextracted wrapper to reach
    # the logistic engine successfully.

    rejected(
        tune(
            x, y, lambda,
            wrapper,
            "log_loss"
        ),
        "Invalid observation count"
    )

    # End-to-end public interface: the operation that
    # originally failed at D5-02.

    source_model <- rs_source_model(
        coefficients = c(x1 = .7, x2 = -.4),
        intercept = -.6,
        family = "binomial"
    )

    xx <- rbind(x, x)

    yy <- rep(y, 2L)

    fit <- rs_update(
        source_model,
        target_x = xx,
        target_y = yy,
        allocation = .5,
        target_order = seq_len(nrow(xx)),
        lambda = lambda
    )

    stopifnot(
        inherits(fit, "ridge_logistic_fit"),
        fit$eligibility$available[
            fit$eligibility$candidate == "E"
        ],
        fit$tuning$target$plan$n == nrow(x),
        length(fit$tuning$target$records) == 5L,
        all(is.finite(fit$tuning$target$scores))
    )

    cat("D5_PLAN_ADAPTER_CONTRACT_COMPLETE\n")
})




local({

    library(ridgeShift)

    set.seed(2001)

    ns <- asNamespace("ridgeShift")

    internal <- function(name) {
        get(name, envir = ns, inherits = FALSE)
    }

    fit_logistic <- internal("rs_d5_fit")
    evaluate <- internal("rs_d5_eval")
    losses <- internal("rs_d5_losses")
    assess <- internal("rs_d5_assess")
    fit_offset <- internal("rs_d5_offset")

    benchmarks <- list()

    near <- function(a, b, tolerance = 1e-8) {

        stopifnot(
            length(a) == length(b),
            all(is.finite(a)),
            all(is.finite(b)),
            all(
                abs(as.numeric(a) - as.numeric(b)) <=
                    tolerance * pmax(
                        1, abs(as.numeric(a)), abs(as.numeric(b))
                    )
            )
        )

        invisible(TRUE)
    }

    rejected <- function(expr, pattern = NULL) {

        e <- tryCatch(force(expr), error = identity)

        stopifnot(inherits(e, "error"))

        if (!is.null(pattern)) {
            stopifnot(grepl(
                pattern, conditionMessage(e),
                ignore.case = TRUE
            ))
        }

        invisible(TRUE)
    }

    gate <- function(id, expression) {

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

        cat("D5_GATE_PASS ", id, "\n", sep = "")
    }

    record <- function(name, actual, expected, tolerance) {

        near(actual, expected, tolerance)

        discrepancy <- abs(
            as.numeric(actual) - as.numeric(expected)
        )

        benchmarks[[length(benchmarks) + 1L]] <<- data.frame(
            comparison = name,
            maximum_absolute = max(discrepancy),
            maximum_scaled = max(
                discrepancy / pmax(
                    1, abs(as.numeric(actual)),
                    abs(as.numeric(expected))
                )
            ),
            tolerance = tolerance,
            status = "PASS"
        )
    }

    # Independent reference: moderate-eta Bernoulli
    # likelihood, direct score and BFGS optimizer.
    # No reuse of D5's optimizer or Hessian.

    reference_fit <- function(x, y, lambda) {

        X <- cbind(1, x)

        objective <- function(b) {

            z <- drop(X %*% b)

            # Equivalent stable likelihood using the
            # log of logistic tail probabilities.
            nll <- -mean(ifelse(
                y == 1,
                stats::plogis(z, log.p = TRUE),
                stats::plogis(
                    z, lower.tail = FALSE, log.p = TRUE
                )
            ))

            nll + lambda * sum(b[-1L]^2) / 2
        }

        gradient <- function(b) {

            drop(crossprod(
                X, stats::plogis(drop(X %*% b)) - y
            )) / nrow(X) + c(0, lambda * b[-1L])
        }

        a <- stats::optim(
            c(stats::qlogis(mean(y)), rep(0, ncol(x))),
            objective, gradient,
            method = "BFGS",
            control = list(
                reltol = 1e-14,
                maxit = 2000L
            )
        )

        stopifnot(
            a$convergence == 0L,
            max(abs(gradient(a$par))) < 1e-5
        )

        list(
            beta = a$par,
            objective = objective(a$par),
            gradient = gradient(a$par)
        )
    }

    reference_loss <- function(y, eta, loss) {

        if (loss == "brier") {
            return((y - stats::plogis(eta))^2)
        }

        -ifelse(
            y == 1,
            stats::plogis(eta, log.p = TRUE),
            stats::plogis(
                eta, lower.tail = FALSE, log.p = TRUE
            )
        )
    }

    k <- seq_len(80L)

    sx <- cbind(
        x1 = sin(k * .43),
        x2 = cos(k * .31)
    )

    sy <- rep(
        c(0, 1, 1, 0, 1, 0, 0, 1),
        length.out = length(k)
    )

    tx <- cbind(
        x1 = sin(k * .37) + .4,
        x2 = cos(k * .21) - .2
    )

    ty <- rep(
        c(0, 1, 0, 1, 1, 0),
        length.out = length(k)
    )

    penalties <- c(.03, .1, .3)

    beta <- c(x1 = .7, x2 = -.4)

    source <- rs_source_model(
        coefficients = beta,
        intercept = -.6,
        family = "binomial"
    )

    raw_source <- rs_source_model(
        source_x = sx,
        source_y = sy,
        family = "binomial"
    )

    run <- function(...) {

        a <- list(
            source_x = source,
            target_x = tx,
            target_y = ty,
            allocation = .5,
            target_order = seq_along(ty),
            lambda = penalties
        )

        b <- list(...)

        a[names(b)] <- b

        do.call(rs_update, a)
    }

    basic <- raw <- brier <- diagnostic <- maintenance <- NULL

    gate("D5-02", {

        basic <- run()

        stopifnot(
            inherits(source, "ridge_logistic_source"),
            inherits(basic, "ridge_logistic_fit"),
            identical(basic$family, "binomial"),
            identical(basic$event, 1),
            identical(basic$link, "logit"),
            identical(basic$loss, "log_loss"),
            summary(source)$family == "binomial"
        )

        gaussian <- rs_source_model(
            coefficients = beta, intercept = -.6
        )

        stopifnot(gaussian$family == "gaussian")

        rejected(
            run(family = "gaussian"),
            "Binary source"
        )

        rejected(
            run(source_x = gaussian, family = "binomial"),
            "family"
        )
    })

    gate("D5-03", {

        bad <- ty

        bad[1] <- 2

        rejected(run(target_y = bad), "numeric 0/1")

        bad[1] <- NA_real_

        rejected(run(target_y = bad), "numeric 0/1")

        bad[1] <- Inf

        rejected(run(target_y = bad), "numeric 0/1")

        bad[1] <- NaN

        rejected(run(target_y = bad), "numeric 0/1")

        rejected(run(target_y = factor(ty)), "numeric 0/1")

        rejected(run(target_y = matrix(ty)), "numeric 0/1")

        stopifnot(
            basic$adaptation_counts["events"] == sum(ty[1:40]),
            basic$validation_counts["events"] == sum(ty[41:80]),
            basic$adaptation_counts["n"] == 40
        )

        xx <- tx
        rownames(xx) <- paste0("T", k)

        yy <- stats::setNames(ty, rev(rownames(xx)))

        rejected(
            run(target_x = xx, target_y = yy),
            "identities"
        )

        colnames(xx) <- c("x1", "x1")

        rejected(run(target_x = xx), "duplicate")
    })

    gate("D5-04", {

        eta <- c(-1000, -100, 0, 100, 1000)

        y0 <- rep(0, length(eta))
        y1 <- rep(1, length(eta))

        z0 <- losses(y0, eta, "log_loss")
        z1 <- losses(y1, eta, "log_loss")

        stopifnot(
            all(is.finite(z0)),
            all(is.finite(z1)),
            z0[5] == 1000,
            z1[1] == 1000,
            z0[1] == 0,
            z1[5] == 0
        )

        near(z0[3], log(2))
        near(z1[3], log(2))

        stopifnot(
            losses(1, Inf) == 0,
            losses(0, -Inf) == 0,
            is.infinite(losses(0, Inf)),
            is.infinite(losses(1, -Inf))
        )

        p <- stats::predict(
            source,
            newdata = cbind(
                x1 = c(-1e4, 1e4), x2 = 0
            )
        )

        stopifnot(identical(p, c(0, 1)))
    })

    gate("D5-05", {

        X <- cbind(1, sx)

        b <- c(-.2, .6, -.3)
        lambda <- .17

        e <- evaluate(b, X, sy, lambda)

        eta <- drop(X %*% b)

        direct <- -mean(
            sy * log(stats::plogis(eta)) +
                (1 - sy) * log1p(-stats::plogis(eta))
        ) + lambda * sum(b[-1]^2) / 2

        record("Direct objective", e$value, direct, 1e-12)

        g <- drop(crossprod(
            X, stats::plogis(eta) - sy
        )) / length(sy) + c(0, lambda * b[-1])

        record("Direct gradient", e$gradient, g, 1e-12)

        W <- diag(
            stats::plogis(eta) *
                (1 - stats::plogis(eta))
        )

        H <- crossprod(X, W %*% X) / nrow(X) +
            diag(c(0, lambda, lambda))

        record("Direct curvature", e$hessian, H, 1e-12)

        h <- 1e-5

        numerical_gradient <- vapply(seq_along(b), function(i) {

            a <- b
            c <- b

            a[i] <- a[i] + h
            c[i] <- c[i] - h

            (
                evaluate(a, X, sy, lambda)$value -
                evaluate(c, X, sy, lambda)$value
            ) / (2 * h)

        }, numeric(1L))

        record(
            "Finite-difference gradient",
            e$gradient, numerical_gradient, 1e-8
        )

        numerical_hessian <- vapply(seq_along(b), function(i) {

            a <- b
            c <- b

            a[i] <- a[i] + h
            c[i] <- c[i] - h

            (
                evaluate(a, X, sy, lambda)$gradient -
                evaluate(c, X, sy, lambda)$gradient
            ) / (2 * h)

        }, numeric(length(b)))

        record(
            "Finite-difference curvature",
            e$hessian, numerical_hessian, 1e-7
        )
    })

    gate("D5-06", {

        for (lambda in c(.0001, .1, 100)) {

            a <- fit_logistic(sx, sy, lambda)

            b <- reference_fit(sx, sy, lambda)

            stopifnot(
                a$converged,
                a$scaled_gradient_max <= a$tolerance,
                all(diff(a$trace) <= 1e-12)
            )

            record(
                paste("BFGS objective", lambda),
                a$objective, b$objective, 1e-9
            )

            record(
                paste("BFGS coefficients", lambda),
                a$beta, b$beta, 2e-5
            )

            record(
                paste("BFGS probabilities", lambda),
                stats::plogis(drop(cbind(1, sx) %*% a$beta)),
                stats::plogis(drop(cbind(1, sx) %*% b$beta)),
                1e-5
            )

            record(
                paste("Score residual", lambda),
                a$scaled_gradient_max, 0, 1e-9
            )
        }

        a <- fit_logistic(
            sx, sy, .1, maxit = 0L,
            initial = c(1, 1, 1)
        )

        stopifnot(
            !a$converged,
            a$status == "nonconvergence"
        )

        collinear <- cbind(
            x1 = sx[, 1],
            x2 = sx[, 1] + 1e-12 * sx[, 2],
            constant = 2
        )

        a <- fit_logistic(collinear, sy, .1)
        b <- reference_fit(collinear, sy, .1)

        stopifnot(a$converged)

        record(
            "Collinear objective",
            a$objective, b$objective, 1e-9
        )

        near(a$beta["constant"], 0, 1e-7)

        extreme <- cbind(
            x1 = seq(-1000, 1000, length.out = 80),
            x2 = sx[, 2]
        )

        a <- fit_logistic(extreme, sy, .1)

        stopifnot(
            a$converged,
            all(is.finite(a$beta)),
            a$scaled_gradient_max <= a$tolerance
        )
    })

    gate("D5-07", {

        x <- cbind(x1 = seq(-2, 2, length.out = 80))

        separated <- as.numeric(x[, 1] > 0)

        a <- fit_logistic(x, separated, .02)

        stopifnot(a$converged, all(is.finite(a$beta)))

        quasi_x <- rbind(x, c(x1 = 0), c(x1 = 0))

        quasi_y <- c(separated, 0, 1)

        q <- fit_logistic(quasi_x, quasi_y, .02)

        stopifnot(q$converged)

        rare <- rep(0, nrow(x))
        rare[40] <- 1

        a <- fit_logistic(x, rare, .1)

        stopifnot(
            a$converged,
            a$event_counts["events"] == 1
        )

        for (value in c(0, 1)) {

            a <- fit_logistic(
                x, rep(value, nrow(x)), .1
            )

            stopifnot(
                a$status == "single_class",
                !a$converged
            )

            b <- fit_offset(
                rep(value, nrow(x)),
                rep(0, nrow(x))
            )

            stopifnot(
                b$status == "single_class",
                is.na(b$delta)
            )
        }
    })

    gate("D5-08", {

        raw <- run(source_x = raw_source)

        t <- raw$tuning$source$tuning

        stopifnot(
            t$status == "available",
            length(t$records) >= 2,
            identical(t$penalty_grid, penalties)
        )

        expected <- numeric(length(penalties))
        denominator <- 0L

        for (split in t$plan$splits) {

            for (j in seq_along(penalties)) {

                a <- reference_fit(
                    sx[split$train, , drop = FALSE],
                    sy[split$train],
                    penalties[j]
                )

                eta <- drop(cbind(
                    1, sx[split$assess, , drop = FALSE]
                ) %*% a$beta)

                expected[j] <- expected[j] + sum(
                    reference_loss(
                        sy[split$assess], eta, "log_loss"
                    )
                )
            }

            denominator <- denominator + length(split$assess)
        }

        expected <- expected / denominator

        record(
            "Observation-weighted logistic CV",
            t$scores, expected, 1e-6
        )

        stopifnot(t$index == which.min(expected))

        bad_plan <- internal("rs_q7_q4")$fold_plan(
            paste0("R", 1:10),
            c(rep(1, 5), rep(2, 5))
        )

        bad <- internal("rs_d5_tune")(
            sx[1:10, , drop = FALSE],
            c(rep(0, 5), rep(1, 5)),
            penalties, bad_plan, "log_loss"
        )

        stopifnot(
            is.na(bad$index),
            all(is.na(bad$scores)),
            bad$status == "tuning_failed"
        )

        rejected(
            run(lambda = c(.1, .1)),
            "penalty"
        )
    })

    gate("D5-09", {

        expected <- -.6 + drop(
            tx[41:80, , drop = FALSE] %*% beta
        )

        record(
            "Retention linear predictor",
            basic$validation_link[, "A"],
            expected, 1e-12
        )

        record(
            "Retention probability",
            predict(basic, tx, candidate = "A"),
            stats::plogis(-.6 + drop(tx %*% beta)),
            1e-12
        )
    })

    gate("D5-10", {

        eta <- -.6 + drop(tx[1:40, , drop = FALSE] %*% beta)

        native <- stats::glm.fit(
            x = matrix(1, 40, 1),
            y = ty[1:40],
            offset = eta,
            family = stats::binomial(),
            control = stats::glm.control(
                epsilon = 1e-12, maxit = 100L
            )
        )

        record(
            "Independent offset intercept",
            basic$offset_recalibration$delta,
            native$coefficients[1],
            1e-7
        )

        near(
            basic$coefficients[-1, "B"], beta, 1e-12
        )

        near(
            mean(stats::plogis(
                eta + basic$offset_recalibration$delta
            )),
            mean(ty[1:40]),
            1e-8
        )

        alternative <- ty
        alternative[41:80] <- 1 - alternative[41:80]

        z <- run(target_y = alternative)

        stopifnot(identical(
            z$coefficients[, "B"],
            basic$coefficients[, "B"]
        ))
    })

    gate("D5-11", {

        path <- vapply(penalties, function(l) {

            reference_fit(sx, sy, l)$beta

        }, numeric(3L))

        scores <- vapply(seq_along(penalties), function(j) {

            z <- drop(cbind(
                1, tx[1:40, , drop = FALSE]
            ) %*% path[, j])

            mean(reference_loss(
                ty[1:40], z, "log_loss"
            ))

        }, numeric(1L))

        j <- which.min(scores)

        stopifnot(
            raw$eligibility$available[3],
            !basic$eligibility$available[3],
            raw$selected_penalties["C"] == penalties[j]
        )

        record(
            "Source-path retuning",
            raw$coefficients[, "C"],
            path[, j], 2e-5
        )
    })

    gate("D5-12", {

        stopifnot(
            raw$eligibility$available[4],
            !basic$eligibility$available[4]
        )

        b <- reference_fit(
            rbind(sx, tx[1:40, , drop = FALSE]),
            c(sy, ty[1:40]),
            raw$selected_penalties["D"]
        )

        record(
            "Independent pooled ridge",
            raw$coefficients[, "D"],
            b$beta, 2e-5
        )
    })

    gate("D5-13", {

        stopifnot(basic$eligibility$available[5])

        b <- reference_fit(
            tx[1:40, , drop = FALSE],
            ty[1:40],
            basic$selected_penalties["E"]
        )

        record(
            "Independent target-only ridge",
            basic$coefficients[, "E"],
            b$beta, 2e-5
        )
    })

    gate("D5-14", {

        p <- predict(source, tx)

        near(
            p, stats::plogis(-.6 + drop(tx %*% beta)),
            1e-12
        )

        stopifnot(identical(
            predict(source, tx[, c("x2", "x1")]),
            p
        ))

        mu <- c(x1 = .3, x2 = -.2)
        sc <- c(x1 = 2, x2 = .5)

        scaled <- rs_source_model(
            coefficients = beta, intercept = -.6,
            center = mu, scale = sc,
            family = "binomial"
        )

        standardized <- sweep(
            sweep(tx, 2, mu, "-"), 2, sc, "/"
        )

        near(
            predict(scaled, tx, type = "link"),
            -.6 + drop(standardized %*% beta),
            1e-12
        )

        rejected(predict(source, tx[, 1, drop = FALSE]))
    })

    gate("D5-15", {

        d <- data.frame(sx, y = sy)

        g <- stats::glm(
            y ~ x1 + x2,
            data = d,
            family = stats::binomial(),
            control = stats::glm.control(
                epsilon = 1e-12
            )
        )

        imported <- rs_source_model(model = g)

        expected <- stats::predict(
            g, newdata = as.data.frame(tx),
            type = "response"
        )

        record(
            "Native binomial glm probabilities",
            predict(imported, as.data.frame(tx)),
            expected, 1e-10
        )

        a <- run(source_x = imported)

        near(
            a$validation_probability[, "A"],
            expected[41:80]
        )

        d$group <- factor(rep(
            c("left", "right", "middle"),
            length.out = nrow(d)
        ))

        g2 <- stats::glm(
            y ~ x1 * group + x2,
            data = d,
            family = stats::binomial(),
            contrasts = list(group = "contr.sum")
        )

        imported2 <- rs_source_model(model = g2)

        near(
            predict(imported2, d),
            stats::predict(g2, d, type = "response"),
            1e-9
        )

        g3 <- stats::glm(
            y ~ x1 + x2, data = d,
            family = stats::binomial(link = "probit")
        )

        rejected(
            rs_source_model(model = g3),
            "Unsupported"
        )

        g4 <- stats::glm(
            y ~ x1 + I(x2^2), data = d,
            family = stats::binomial()
        )

        rejected(
            rs_source_model(model = g4),
            "transformed terms"
        )

        g5 <- stats::glm(
            y ~ x1 + x2, data = d,
            weights = rep(1, nrow(d)),
            family = stats::binomial()
        )

        rejected(
            rs_source_model(model = g5),
            "Unsupported"
        )

        g6 <- stats::glm(
            y ~ x1 + x2 + offset(x1),
            data = d, family = stats::binomial()
        )

        stopifnot(
            inherits(g6, "glm"),
            is.numeric(stats::model.offset(
                stats::model.frame(g6)
            )),
            isTRUE(all.equal(
                as.numeric(stats::model.offset(
                    stats::model.frame(g6)
                )),
                as.numeric(d$x1),
                tolerance = 1e-12
            ))
        )

        rejected(
            rs_source_model(model = g6),
            "Unsupported"
        )
    })

    gate("D5-16", {

        stopifnot(requireNamespace("glmnet", quietly = TRUE))

        g <- (if (utils::packageVersion("glmnet") >= "5.2" && "control" %in% names(formals(glmnet::glmnet))) {
    glmnet::glmnet(sx, sy, family = "binomial", alpha = 0, lambda = c(0.3, 0.1, 0.03), standardize = FALSE, intercept = TRUE, control = list(thresh = 1e-13, maxit = 100000L))
} else {
    glmnet::glmnet(sx, sy, family = "binomial", alpha = 0, lambda = c(0.3, 0.1, 0.03), standardize = FALSE, intercept = TRUE, thresh = 1e-13, maxit = 100000L)
})

        imported <- rs_source_model(
            model = g, lambda = .1,
            verification_data = sx
        )

        record(
            "Native binomial glmnet link",
            predict(imported, tx, type = "link"),
            as.numeric(stats::predict(
                g, newx = tx, s = .1, type = "link"
            )),
            1e-10
        )

        native <- as.numeric(stats::coef(g, s = .1))

        ours <- fit_logistic(sx, sy, .1)

        stopifnot(ours$converged)

        # Same unweighted mean Bernoulli loss,
        # lambda/2 slope penalty, no standardization,
        # unpenalized intercept.
        record(
            "Compatible glmnet objective",
            ours$objective,
            evaluate(
                native, cbind(1, sx), sy, .1
            )$value,
            1e-8
        )

        record(
            "Compatible glmnet coefficients",
            ours$beta, native, 1e-4
        )

        record(
            "Compatible glmnet probabilities",
            stats::plogis(drop(cbind(1, tx) %*% ours$beta)),
            as.numeric(stats::predict(
                g, newx = tx, s = .1, type = "response"
            )),
            1e-4
        )

        stopifnot(
            !imported$fitting$objective_equivalence,
            run(source_x = imported)$eligibility$available[1]
        )

        lasso <- glmnet::glmnet(
            sx, sy, family = "binomial",
            alpha = 1, lambda = c(.1, .03)
        )

        rejected(
            rs_source_model(
                model = lasso, lambda = .1,
                verification_data = sx
            ),
            "ridge"
        )
    })

    gate("D5-17", {

        path <- rs_source_path(raw_source, penalties)

        declared <- rs_source_model(
            coefficients = beta,
            path = path,
            path_lambda = penalties,
            path_objective = internal("rs_d5_objective_name")(),
            family = "binomial"
        )

        near(rs_source_path(declared, penalties), path)

        z <- run(source_x = declared)

        stopifnot(
            z$eligibility$available[3],
            !z$eligibility$available[4]
        )

        rejected(
            rs_source_path(declared, .8),
            "unavailable|supplied"
        )

        rejected(
            rs_source_model(
                coefficients = beta, path = path,
                path_lambda = penalties,
                path_objective = "Gaussian",
                family = "binomial"
            ),
            "objective"
        )

        xx <- tx
        rownames(xx) <- paste0("I", k)

        eta <- stats::setNames(
            -.6 + drop(xx %*% beta), rownames(xx)
        )

        pm <- rs_source_model(
            predictions = eta,
            predictors = colnames(xx),
            family = "binomial",
            prediction_type = "link"
        )

        p <- predict(pm, ids = names(eta))

        near(p, stats::plogis(eta))

        z <- run(
            source_x = pm, target_x = xx,
            target_y = stats::setNames(ty, rownames(xx))
        )

        stopifnot(
            z$eligibility$available[1],
            z$eligibility$available[2],
            !z$eligibility$available[3],
            !z$eligibility$available[4]
        )

        rejected(predict(pm, newdata = xx), "arbitrary")
        rejected(predict(pm, ids = "unknown"), "Unknown")

        probability <- stats::setNames(
            rep(.4, length(k)), rownames(xx)
        )

        # An exact matching boundary may retain A.
        probability[1] <- ty[1]

        boundary <- rs_source_model(
            predictions = probability,
            predictors = colnames(xx),
            family = "binomial",
            prediction_type = "response"
        )

        z <- run(
            source_x = boundary, target_x = xx,
            target_y = stats::setNames(ty, rownames(xx))
        )

        stopifnot(
            z$eligibility$available[1],
            !z$eligibility$available[2],
            predict(boundary, ids = rownames(xx)[1]) == ty[1]
        )
    })

    gate("D5-18", {

        yy <- ty
        yy[1:40] <- 0

        z <- run(target_y = yy)

        stopifnot(
            z$eligibility$available[1],
            z$eligibility$status[2] == "single_class",
            z$eligibility$status[5] == "single_class",
            is.na(z$eligibility$validation_loss[2]),
            is.na(z$eligibility$validation_loss[5])
        )

        xx <- tx
        rownames(xx) <- paste0("B", k)

        pm <- rs_source_model(
            predictions = stats::setNames(
                rep(0, length(k)), rownames(xx)
            ),
            predictors = colnames(xx),
            family = "binomial",
            prediction_type = "response"
        )

        z <- run(
            source_x = pm,
            target_x = xx,
            target_y = stats::setNames(ty, rownames(xx))
        )

        stopifnot(
            !z$eligibility$available[1],
            z$eligibility$status[1] == "nonfinite_validation_loss",
            !z$eligibility$available[2],
            z$eligibility$available[5],
            z$decisions$F$selected == "E",
            is.na(z$decisions$G$selected)
        )

        rejected(
            predict(z, candidate = "G", newdata = tx),
            "unavailable"
        )
    })

    gate("D5-19", {

        brier <- run(loss = "brier")

        for (f in list(basic, brier)) {

            for (candidate in f$eligibility$candidate[
                f$eligibility$available
            ]) {

                expected <- reference_loss(
                    f$validation_outcomes,
                    f$validation_link[, candidate],
                    f$loss
                )

                record(
                    paste(f$loss, candidate),
                    f$validation_losses[, candidate],
                    expected, 1e-12
                )

                near(
                    f$decisions$F$validation_loss[candidate],
                    mean(expected)
                )
            }
        }

        near(
            losses(c(0, 1), c(0, 0), "brier"),
            c(.25, .25)
        )
    })

    gate("D5-20", {

        for (f in list(raw, basic, brier)) {

            available <- f$eligibility$available

            z <- f$validation_losses[
                , available, drop = FALSE
            ]

            score <- colMeans(z)

            F <- names(score)[which.min(score)]

            updates <- setdiff(colnames(z), "A")

            best <- updates[which.min(score[updates])]

            d <- z[, "A"] - z[, best]

            G <- if (mean(d) > stats::sd(d) / sqrt(length(d))) {
                best
            } else "A"

            stopifnot(
                f$decisions$F$selected == F,
                f$decisions$G$selected == G
            )
        }

        z <- matrix(
            1, 10, 5,
            dimnames = list(NULL, LETTERS[1:5])
        )

        a <- internal("rs_d5_choose")(z)

        stopifnot(
            a$F$selected == "A",
            a$G$selected == "A"
        )
    })

    gate("D5-21", {

        stopifnot(
            identical(basic$adaptation, 1:40),
            identical(basic$validation, 41:80),
            !length(intersect(
                basic$adaptation_ids, basic$validation_ids
            ))
        )

        id <- paste0("T", k)

        groups <- rep(
            paste0("G", seq_len(40)), each = 2
        )

        group_cfg <- rs_validation(
            target = list(method = "grouped", k = 4),
            target_meta = list(ids = id, groups = groups),
            partition_mode = "grouped"
        )

        z <- run(validation = group_cfg)

        stopifnot(z$eligibility$available[5])

        for (split in z$tuning$target$plan$splits) {

            stopifnot(!length(intersect(
                groups[z$adaptation][split$train],
                groups[z$adaptation][split$assess]
            )))
        }

        chrono <- rs_validation(
            target = list(
                method = "chronological",
                initial = 8L, horizon = 4L
            ),
            target_meta = list(
                ids = id, time = k,
                label_available = k,
                predictor_available = k
            ),
            partition_mode = "chronological"
        )

        z <- run(validation = chrono)

        stopifnot(z$eligibility$available[5])

        plan <- z$tuning$target$plan

        for (split in plan$splits) {

            stopifnot(
                max(plan$label_available[split$train]) <
                    min(plan$decision_time[split$assess])
            )
        }

        bad <- chrono

        bad$target_meta$label_available[1] <- 70

        rejected(run(validation = bad), "future|available")

        rejected(
            run(target_order = rep(1L, length(k))),
            "ordering"
        )
    })

    gate("D5-22", {

        y <- c(0, 1, 0, 1)
        eta <- stats::qlogis(c(.1, .8, .6, .9))

        a <- assess(y, eta, paste0("A", 1:4))

        near(a$ROC$auc, 1)

        near(a$prevalence, mean(y))

        near(a$mean_probability, mean(stats::plogis(eta)))

        near(
            a$calibration_in_large_difference,
            mean(y) - mean(stats::plogis(eta))
        )

        stopifnot(
            sum(a$reliability$n) == 4,
            is.na(a$calibration$slope)
        )

        b <- assess(
            y, rep(0, 4), paste0("A", 1:4)
        )

        near(b$ROC$auc, .5)

        stopifnot(is.na(b$calibration$slope))

        c <- assess(
            rep(0, 4), rep(0, 4), paste0("A", 1:4)
        )

        stopifnot(
            !c$ROC$available,
            is.na(c$ROC$auc),
            is.na(c$calibration$intercept),
            is.finite(c$log_loss)
        )

        d <- assess(
            c(0, 1, 1, 0),
            c(-1, -.5, .5, 1),
            paste0("C", 1:4)
        )

        stopifnot(d$calibration$status == "available")

        native <- stats::glm(
            c(0, 1, 1, 0) ~ c(-1, -.5, .5, 1),
            family = stats::binomial()
        )

        near(
            d$calibration$slope,
            stats::coef(native)[2],
            1e-7
        )
    })

    gate("D5-23", {

        diagnostic <- rs_shift(
            source_x = sx,
            target_x = tx,
            target_y = ty,
            fit = basic,
            source_ids = paste0("S-assess-", k),
            target_ids = paste0("Holdout-", k),
            target_role = "independent_assessment"
        )

        a <- diagnostic$target_assessment

        stopifnot(
            a$counts["n"] == length(k),
            a$counts["events"] == sum(ty),
            !is.null(diagnostic$candidate_assessment)
        )

        # E1R: reference diagnostics use unchanged A,
        # not the candidate selected on target validation.
        stopifnot(
            identical(diagnostic$reference$candidate, "A"),
            identical(diagnostic$reference$status, "available")
        )

        eta <- predict(
            basic, tx, candidate = "A",
            type = "link"
        )

        near(
            a$log_loss,
            mean(reference_loss(ty, eta, "log_loss"))
        )

        near(
            a$brier,
            mean(reference_loss(ty, eta, "brier"))
        )

        q <- diagnostic$candidate_assessment$comparisons

        for (i in seq_len(nrow(q))) {

            model <- q$candidate[i]

            a <- predict(basic, tx, candidate = model, type = "link")
            b <- predict(basic, tx, candidate = "A", type = "link")

            near(
                q$mean_difference[i],
                mean(
                    reference_loss(ty, a, q$loss[i]) -
                    reference_loss(ty, b, q$loss[i])
                )
            )
        }

        rejected(
            rs_shift(
                target_x = tx, target_y = ty,
                fit = basic,
                target_ids = basic$target_ids,
                target_role = "independent_assessment"
            ),
            "overlaps"
        )

        rejected(
            rs_shift(
                target_x = tx, target_y = ty,
                fit = basic,
                target_role = "independent_assessment"
            ),
            "explicit new target IDs"
        )

        alternative <- ty

        alternative[basic$validation] <-
            1 - alternative[basic$validation]

        z <- run(target_y = alternative)

        stopifnot(identical(
            basic$coefficients,
            z$coefficients
        ))
    })

    gate("D5-24", {

        a <- rs_target_risk(
            basic, target_parameters = list()
        )

        b <- rs_compare_risk(basic)

        stopifnot(
            a$status == "unsupported",
            b$status == "unsupported",
            basic$uncertainty$status == "unsupported"
        )

        rejected(run(target_parameters = list()), "Gaussian")
    })

    gate("D5-25", {

        z <- rs_stability(
            basic, near_tie = .001, materiality = .01
        )

        stopifnot(
            z$family == "binomial",
            z$loss == "log_loss",
            "validation_loss" %in% names(z$materiality),
            !"validation_mse" %in% names(z$materiality),
            all(z$frequencies$denominator == 1)
        )

        m <- z$materiality

        a <- basic$decisions$F$validation_loss

        keep <- m$available

        near(
            m$absolute_improvement[keep],
            unname(a["A"] - a[m$candidate[keep]])
        )

        profile <- rs_sensitivity(
            source,
            target_x = tx, target_y = ty,
            allocations = c(.4, .6),
            target_order = seq_along(ty),
            lambda = penalties
        )

        z <- rs_stability(profile)

        stopifnot(
            length(z$selected$F) == 2,
            sum(z$transitions$F$counts) == 1
        )

        rejected(
            rs_report(
                basic,
                profile = rs_sensitivity(
                    source,
                    target_x = tx, target_y = ty,
                    allocations = c(.4, .6),
                    lambda = penalties,
                    loss = "brier"
                ),
                display = FALSE, plots = FALSE
            ),
            "common binary loss"
        )
    })

    gate("D5-26", {

        stopifnot(
            all(raw$eligibility$available),
            all(basic$eligibility$available[c(1, 2, 5)]),
            all(!basic$eligibility$available[c(3, 4)])
        )

        rejected(
            rs_source_model(
                coefficients = beta,
                sufficient = list(n = 80),
                family = "binomial"
            ),
            "sufficient"
        )

        derived <- basic$candidate_models[["B"]]

        stopifnot(
            is.null(derived$data),
            is.null(derived$path),
            !derived$capabilities["pooled_cv"]
        )

        imported_gaussian <- rs_source_model(
            coefficients = beta
        )

        stopifnot(
            imported_gaussian$family == "gaussian"
        )
    })

    gate("D5-27", {

        z <- rs_shift(
            source_model = raw$source_model,
            target_x = tx,
            target_y = ty,
            source_ids = paste0("S", k),
            target_ids = paste0("T", k)
        )

        expected <- (
            colMeans(tx) - colMeans(sx)
        ) / apply(sx, 2, stats::sd)

        predictor_summary <- summary(z$predictors)

        near(
            predictor_summary$predictors$
                standardized_mean_difference,
            expected
        )

        stopifnot(
            z$target_counts["events"] == sum(ty),
            is.null(z$target_assessment),
            z$source_role == "training"
        )

        reference <- raw$source_model$beta

        near(
            z$source_link,
            drop(cbind(1, sx) %*% reference)
        )

        near(
            z$target_probability,
            stats::plogis(drop(cbind(1, tx) %*% reference))
        )
    })

    gate("D5-28", {

        meta <- data.frame(
            id = paste0("T", k),
            observation = k,
            predictor_available = k,
            response_available = k
        )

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

        sm <- data.frame(
            id = paste0("S", k),
            observation = k - 81,
            predictor_available = k - 81,
            response_available = k - 81
        )

        args <- list(
            source_model = source,
            target_x = tx,
            target_y = ty,
            metadata = meta,
            schedule = schedule,
            source_date = 0,
            lambda = penalties,
            insufficient = "carry"
        )

        seq_run <- function(...) {

            a <- args
            b <- list(...)
            a[names(b)] <- b

            do.call(rs_maintain, a)
        }

        maintenance <- seq_run()

        stopifnot(
            inherits(maintenance, "ridge_logistic_maintenance"),
            nrow(maintenance$schedule_summary) == 3L,
            all(maintenance$schedule_summary$labeled_n == 20),
            all(maintenance$performance$n[
                maintenance$performance$strategy == "deployed"
            ] == 5)
        )

        rolling <- seq_run(
            window = "rolling",
            lookback = 20
        )

        expanding <- seq_run(
            window = "expanding",
            start = 1
        )

        stopifnot(
            identical(
                rolling$schedule_summary$labeled_n,
                maintenance$schedule_summary$labeled_n
            ),
            identical(
                as.numeric(expanding$schedule_summary$labeled_n),
                c(20, 40, 60)
            )
        )

        deployed <- seq_run(
            reference = "deployed",
            window = "rolling",
            lookback = 20
        )

        stopifnot(
            deployed$periods[[2]]$reference_id ==
                deployed$periods[[1]]$deployed_model_id
        )

        a <- seq_run(
            source_model = raw_source,
            source_meta = sm
        )

        stopifnot(
            !is.null(a$source_plan),
            !is.null(a$source_tuning),
            all(a$periods[[1]]$fit$eligibility$available)
        )

        delayed <- meta

        delayed$response_available[19:20] <- 30

        delayed$response_available[21:25] <- 35

        delayed$predictor_available[18] <- 30

        z1 <- seq_run(metadata = delayed)

        stopifnot(
            all(c("T19", "T20") %in%
                z1$periods[[1]]$pending_response_ids),
            !"T18" %in% z1$periods[[1]]$available_predictor_ids,
            !any(c("T18", "T19", "T20") %in%
                c(
                    z1$periods[[1]]$adaptation_ids,
                    z1$periods[[1]]$validation_ids
                ))
        )

        p <- z1$performance

        stopifnot(
            p$n[p$period == "P1" &
                p$strategy == "deployed"] == 0,
            p$pending_n[p$period == "P1" &
                        p$strategy == "deployed"] == 5
        )

        altered <- ty

        altered[delayed$response_available > 20] <-
            1 - altered[delayed$response_available > 20]

        xx <- tx

        xx[delayed$predictor_available > 20, 1] <-
            xx[delayed$predictor_available > 20, 1] + 3

        z2 <- seq_run(
            metadata = delayed,
            target_x = xx, target_y = altered
        )

        stopifnot(
            identical(z1$periods[[1]], z2$periods[[1]])
        )

        # The same observation-level loss is used in
        # retrospective sequential aggregation.

        q <- maintenance$assessment

        q <- q[q$strategy == "deployed", , drop = FALSE]

        cc <- maintenance$cumulative

        cc <- cc[
            cc$strategy == "deployed" &
            cc$aggregation == "observation_occurrence_weighted",
            , drop = FALSE
        ]

        near(cc$log_loss, mean(q$log_loss))
        near(cc$brier, mean(q$brier))

        for (i in seq_len(nrow(q))) {

            near(
                q$log_loss[i],
                reference_loss(q$outcome[i], q$link[i], "log_loss")
            )
        }

        pairs <- maintenance$comparisons$pairs

        near(
            pairs$difference,
            pairs$deployed_loss - pairs$reference_loss
        )

        stopifnot(
            all(
                maintenance$comparisons$cumulative$inference ==
                    "unsupported_sequential_dependence"
            )
        )

        overlap <- schedule
        overlap$assessment_end[1] <- 45
        overlap$assessment_date[1] <- 45

        z <- seq_run(schedule = overlap)

        stopifnot(
            all(paste0("T", 41:45) %in%
                names(z$repeated_assessment_ids))
        )

        seq_stability <- rs_stability(maintenance)

        stopifnot(
            seq_stability$loss == "log_loss",
            length(seq_stability$selected$F) == 3
        )
    })

    gate("D5-29", {

        snapshot <- unserialize(serialize(basic, NULL))

        report <- rs_report(
            basic, display = FALSE, plots = FALSE
        )

        audit <- rs_audit(basic, seed = 2001L)

        stopifnot(
            report$family == "binomial",
            identical(report$fit, summary(basic)),
            audit$metadata$family == "binomial",
            identical(audit$objects$fit, basic),
            identical(snapshot, basic)
        )

        m <- rs_audit(maintenance, seed = 2001L)

        stopifnot(identical(
            m$objects$fit$periods, maintenance$periods
        ))

        z <- rs_report(
            diagnostic, display = FALSE, plots = FALSE
        )

        stopifnot(z$family == "binomial")
    })

    gate("D5-30", {

        sy_gaussian <- 1 + drop(sx %*% beta) + sin(k) / 8

        ty_gaussian <- 2 + drop(tx %*% beta) + cos(k) / 8

        set.seed(2001)

        previous <- internal("rs_d5_gaussian_update")(
            sx, sy_gaussian,
            tx, ty_gaussian,
            .5, seq_along(k), penalties
        )

        set.seed(2001)

        current <- rs_update(
            sx, sy_gaussian,
            tx, ty_gaussian,
            .5, seq_along(k), penalties
        )

        stopifnot(identical(current, previous))

        stopifnot(identical(
            rs_stability(current),
            internal("rs_d5_gaussian_stability")(previous)
        ))

        stopifnot(identical(
            rs_report(
                current, display = FALSE, plots = FALSE
            ),
            internal("rs_d5_gaussian_report")(
                previous, display = FALSE, plots = FALSE
            )
        ))

        for (name in c("report", "audit", "stability")) {

            stopifnot(identical(
                formals(get(paste0("rs_", name), ns)),
                formals(internal(
                    paste0("rs_d5_gaussian_", name)
                ))
            ))
        }
    })

    gate("D5-31", {

        set.seed(2001)

        state <- internal("rs_q7_get_rng")()

        input <- list(
            source = raw_source,
            x = tx, y = ty
        )

        copy <- unserialize(serialize(input, NULL))

        z <- run(
            source_x = input$source,
            target_x = input$x,
            target_y = input$y
        )

        stopifnot(
            identical(input, copy),
            identical(state, internal("rs_q7_get_rng")())
        )

        rejected(run(target_y = rep(2, length(k))))

        stopifnot(
            identical(state, internal("rs_q7_get_rng")())
        )

        z2 <- run(source_x = raw_source)

        stopifnot(
            identical(z$coefficients, z2$coefficients),
            identical(z$decisions, z2$decisions)
        )

        # Small-penalty logistic fit approaches a finite
        # native unpenalized GLM on a nonseparated design.

        g <- stats::glm.fit(
            x = cbind(1, sx),
            y = sy,
            family = stats::binomial(),
            control = stats::glm.control(
                epsilon = 1e-12
            )
        )

        a <- fit_logistic(sx, sy, 1e-8)

        stopifnot(a$converged, g$converged)

        record(
            "Small-penalty finite GLM comparison",
            a$beta, g$coefficients, 1e-6
        )

        stopifnot(length(benchmarks) > 0)
    })

    # ======================================================
    # Responsive in-memory graphical verification.
    # ======================================================

    gate("D5-33", {

        stopifnot(requireNamespace("ragg", quietly = TRUE))

        sizes <- list(
            narrow = c(3.7, 5),
            ordinary = c(6, 4.5),
            wide = c(10, 5.5),
            compact = c(3.2, 3)
        )

        single <- diagnostic

        single$target_assessment <- assess(
            rep(0, 8),
            rep(-.3, 8),
            paste0("single", 1:8)
        )

        no_source <- diagnostic
        no_source$source_probability <- numeric()

        no_labels <- diagnostic
        no_labels$target_assessment <- NULL

        cases <- list(
            validation = list(
                object = basic, type = "validation",
                expected = TRUE
            ),
            materiality = list(
                object = basic, type = "materiality",
                expected = TRUE
            ),
            observed_predicted = list(
                object = diagnostic,
                type = "observed_predicted",
                expected = TRUE
            ),
            calibration = list(
                object = diagnostic, type = "calibration",
                expected = TRUE
            ),
            ROC = list(
                object = diagnostic, type = "ROC",
                expected = TRUE
            ),
            probabilities = list(
                object = diagnostic, type = "probabilities",
                expected = TRUE
            ),
            sequential_performance = list(
                object = maintenance, type = "performance",
                expected = TRUE
            ),
            sequential_calibration = list(
                object = maintenance, type = "calibration",
                expected = TRUE
            ),
            sequential_selection = list(
                object = maintenance, type = "selection",
                expected = TRUE
            ),
            single_class_ROC = list(
                object = single, type = "ROC",
                expected = FALSE
            ),
            missing_source = list(
                object = no_source, type = "probabilities",
                expected = FALSE
            ),
            missing_labels = list(
                object = no_labels, type = "calibration",
                expected = FALSE
            )
        )

        render <- function(case, dimensions) {

            capture <- ragg::agg_capture(
                width = dimensions[1L],
                height = dimensions[2L],
                units = "in", res = 120,
                background = "white"
            )

            device <- grDevices::dev.cur()

            on.exit({

                if (device %in% grDevices::dev.list()) {
                    grDevices::dev.off(device)
                }

            }, add = TRUE)

            graphics::par(
                mar = c(3.1, 3.7, 2.5, 1.1),
                cex = .92, mex = .95, las = 0
            )

            fields <- c(
                "mar", "mai", "mfrow", "oma",
                "cex", "mex", "las", "ps",
                "cex.axis", "cex.lab", "mgp",
                "tcl", "xpd", "family", "pty"
            )

            before <- graphics::par(fields)

            saved <- unserialize(
                serialize(case$object, NULL)
            )

            warnings <- character()

            z <- withCallingHandlers(
                graphics::plot(
                    case$object, type = case$type
                ),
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

                stop("Binary graphical state restoration failed.")
            }

            stopifnot(
                !length(warnings),
                identical(case$object, saved),
                identical(z$available, case$expected),
                grDevices::dev.cur() == device,
                all(z$geometry$pin > 0),
                all(is.finite(z$geometry$usr))
            )

            for (title in z$geometry$titles) {

                stopifnot(
                    title["width"] <= title["available"] + 1e-8
                )
            }

            raster <- capture()

            stopifnot(
                length(unique(as.vector(raster))) > 1L
            )

            if (case$expected && case$type == "validation") {

                stopifnot(identical(
                    z$data,
                    case$object$decisions$F$validation_loss
                ))
            }

            if (case$expected &&
                case$type == "ROC") {

                stopifnot(
                    identical(
                        z$data, case$object$target_assessment$ROC$curve
                    ),
                    all(z$geometry$usr[1:2] >= -.05),
                    z$geometry$usr[2] >= 1
                )
            }

            z
        }

        results <- list()

        for (device in names(sizes)) {

            for (case in names(cases)) {

                render(cases[[case]], sizes[[device]])

                results[[length(results) + 1L]] <-
                    data.frame(
                        device = device,
                        case = case,
                        expected_available = cases[[case]]$expected,
                        status = "PASS"
                    )

                cat("D5_GRAPHICS_PASS", device, case, "\n")
            }
        }

        results <- do.call(rbind, results)

        stopifnot(
            nrow(results) == length(sizes) * length(cases),
            all(results$status == "PASS")
        )

        destination <- Sys.getenv("RIDGESHIFT_D5_EVIDENCE")

        if (nzchar(destination)) {

            write.csv(
                results,
                file.path(destination, "graphical-results.csv"),
                row.names = FALSE
            )

            saveRDS(
                cases[vapply(
                    cases, function(z) z$expected,
                    logical(1L)
                )],
                file.path(destination, "graphical-demonstrations.rds")
            )
        }

        cat("D5_GRAPHICAL_EXECUTIONS:", nrow(results), "\n")
    })

    destination <- Sys.getenv("RIDGESHIFT_D5_EVIDENCE")

    if (nzchar(destination)) {

        results <- do.call(rbind, benchmarks)

        write.csv(
            results,
            file.path(destination, "numerical-benchmarks.csv"),
            row.names = FALSE
        )

        saveRDS(
            list(
                raw = raw,
                basic = basic,
                brier = brier,
                diagnostic = diagnostic,
                maintenance = maintenance
            ),
            file.path(destination, "verified-binary-fixtures.rds")
        )

        saveRDS(
            list(
                rare = fit_logistic(
                    cbind(x = seq(-2, 2, length.out = 80)),
                    replace(rep(0, 80), 40, 1), .1
                ),
                separation = fit_logistic(
                    cbind(x = seq(-2, 2, length.out = 80)),
                    c(rep(0, 40), rep(1, 40)), .01
                ),
                single_class = fit_logistic(
                    sx, rep(0, nrow(sx)), .1
                ),
                nonconvergence = fit_logistic(
                    sx, sy, .1, maxit = 0L,
                    initial = c(1, 1, 1)
                )
            ),
            file.path(destination, "convergence-boundary-evidence.rds")
        )
    }

    cat("D5_INDEPENDENT_TESTS_COMPLETE\n")

})


