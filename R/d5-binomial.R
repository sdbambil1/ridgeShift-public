

# D5: binary-outcome probability-model updating.
#
# Objective:
# mean Bernoulli negative log likelihood +
# lambda / 2 * sum(slope^2).
#
# Intercept unpenalized; no class reweighting.
# Existing Gaussian interfaces are delegated unchanged.

rs_d5_gaussian_source <- rs_source_model
rs_d5_gaussian_path <- rs_source_path
rs_d5_gaussian_update <- rs_update
rs_d5_gaussian_sensitivity <- rs_sensitivity
rs_d5_gaussian_shift <- rs_shift
rs_d5_gaussian_maintain <- rs_maintain
rs_d5_gaussian_stability <- rs_stability
rs_d5_gaussian_report <- rs_report
rs_d5_gaussian_audit <- rs_audit
rs_d5_gaussian_risk <- rs_target_risk
rs_d5_gaussian_compare <- rs_compare_risk

rs_d5_objective_name <- function() {
    "ridgeShift_mean_bernoulli_nll_half_l2_unpenalized_intercept"
}

rs_d5_require <- function(ok, message) {
    if (!isTRUE(ok)) stop(message, call. = FALSE)
    invisible(TRUE)
}

rs_d5_binary <- function(y, n, pending = FALSE) {
    rs_d5_require(
        is.numeric(y) && is.null(dim(y)) &&
        length(y) == n &&
        !any(is.nan(y)) &&
        all(is.na(y) | y %in% c(0, 1)) &&
        (pending || !anyNA(y)),
        "Responses must be numeric 0/1; event = 1. Missing outcomes are permitted only in explicitly pending or descriptive data."
    )
    as.numeric(y)
}

rs_d5_counts <- function(y) {
    c(
        n = sum(!is.na(y)),
        events = sum(y == 1, na.rm = TRUE),
        nonevents = sum(y == 0, na.rm = TRUE),
        pending = sum(is.na(y))
    )
}

rs_d5_both <- function(y) {
    any(y == 0) && any(y == 1)
}

rs_d5_matrix <- function(x, predictors = NULL) {
    x <- rs_d2_matrix(x, predictors)

    rs_d2_ids(
        colnames(x), ncol(x),
        "binary model predictor names"
    )

    rs_d5_require(
        nrow(x) > 0L,
        "At least one predictor observation is required."
    )

    x
}

rs_d5_ids <- function(x, supplied = NULL, prefix = "T") {
    id <- if (!is.null(supplied)) {
        as.character(supplied)
    } else if (!is.null(rownames(x)) &&
               !identical(rownames(x),
                          as.character(seq_len(nrow(x))))) {
        rownames(x)
    } else {
        paste0(prefix, seq_len(nrow(x)))
    }

    rs_d2_ids(id, nrow(x), "binary observation IDs")

    rn <- rownames(x)

    if (!is.null(supplied) && !is.null(rn) &&
        !identical(rn, as.character(seq_len(nrow(x))))) {
        rs_d5_require(
            identical(rn, id),
            "Predictor row identities disagree with metadata."
        )
    }

    id
}

rs_d5_family <- function(family) {
    match.arg(family, c("gaussian", "binomial"))
}

rs_d5_is_binary <- function(x) {
    inherits(x, c(
        "ridge_logistic_source",
        "ridge_logistic_fit",
        "ridge_logistic_profile",
        "ridge_logistic_shift",
        "ridge_logistic_maintenance",
        "ridge_logistic_stability"
    ))
}

rs_d5_loss_name <- function(loss) {
    match.arg(loss, c("log_loss", "brier"))
}

# Stable softplus; valid for finite and infinite arguments.

rs_d5_softplus <- function(z) {
    pmax(z, 0) + log1p(exp(-abs(z)))
}

rs_d5_losses <- function(y, eta, loss = "log_loss") {
    loss <- rs_d5_loss_name(loss)

    rs_d5_require(
        length(y) == length(eta) && !anyNA(eta),
        "Incompatible outcome and linear predictor vectors."
    )

    if (loss == "brier") {
        return((y - stats::plogis(eta))^2)
    }

    # Avoid 0 * Inf and cancellation of softplus(eta)-eta.
    out <- numeric(length(y))

    event <- y == 1

    out[event] <- rs_d5_softplus(-eta[event])
    out[!event] <- rs_d5_softplus(eta[!event])

    out
}

rs_d5_eval <- function(beta, design, y, lambda,
                       curvature = TRUE) {

    eta <- drop(design %*% beta)

    penalty <- c(0, rep(lambda, length(beta) - 1L))

    if (any(!is.finite(eta))) {
        return(list(value = Inf, gradient = rep(NA_real_, length(beta))))
    }

    value <- mean(rs_d5_losses(y, eta)) +
        sum(penalty * beta^2) / 2

    # Stable Bernoulli score even when plogis(eta) rounds to 1.
    residual <- ifelse(
        y == 1,
        -stats::plogis(-eta),
        stats::plogis(eta)
    )

    gradient <- drop(crossprod(design, residual)) /
        nrow(design) + penalty * beta

    out <- list(
        value = value,
        gradient = gradient,
        eta = eta
    )

    if (curvature) {
        w <- stats::plogis(eta) * stats::plogis(-eta)

        H <- crossprod(design, design * w) / nrow(design)

        diag(H) <- diag(H) + penalty

        out$hessian <- H
    }

    out
}

# Damped Newton optimization.
#
# Rescaling is purely numerical: the original-coordinate
# penalty is preserved exactly through the parameter map.
#
# A fit is not accepted solely on a small change in objective.
# A finite objective and scaled score tolerance are required.

rs_d5_fit <- function(x, y, lambda,
                      tolerance = 1e-9, maxit = 150L,
                      initial = NULL) {

    rs_d5_require(
        length(lambda) == 1L && is.finite(lambda) &&
            lambda > 0,
        "A positive finite logistic ridge penalty is required."
    )

    p <- ncol(x)

    unavailable <- function(status, reason, iterations = 0L) {
        list(
            status = status,
            reason = reason,
            converged = FALSE,
            beta = rep(NA_real_, p + 1L),
            objective = NA_real_,
            gradient_max = NA_real_,
            scaled_gradient_max = NA_real_,
            iterations = iterations,
            trace = numeric()
        )
    }

    if (!rs_d5_both(y)) {
        return(unavailable(
            "single_class",
            "No finite unpenalized intercept for a single-class training sample."
        ))
    }

    design <- cbind(1, x)

    # Maximum-column scaling avoids overflow in squared norms.
    scales <- pmax(1, apply(abs(design), 2L, max))

    z <- sweep(design, 2L, scales, "/")

    penalty <- c(0, lambda / scales[-1L]^2)

    objective <- function(theta, curvature = TRUE) {

        eta <- drop(z %*% theta)

        if (any(!is.finite(eta))) {
            return(list(value = Inf))
        }

        v <- mean(rs_d5_losses(y, eta)) +
            sum(penalty * theta^2) / 2

        r <- ifelse(
            y == 1,
            -stats::plogis(-eta),
            stats::plogis(eta)
        )

        g <- drop(crossprod(z, r)) / nrow(z) +
            penalty * theta

        out <- list(value = v, gradient = g)

        if (curvature) {
            w <- stats::plogis(eta) * stats::plogis(-eta)

            H <- crossprod(z, z * w) / nrow(z)

            diag(H) <- diag(H) + penalty

            out$hessian <- H
        }

        out
    }

    theta <- if (is.null(initial)) {
        c(stats::qlogis(mean(y)), rep(0, p))
    } else {
        as.numeric(initial) * scales
    }

    if (any(!is.finite(theta))) {
        return(unavailable("numerical_failure", "Invalid starting point."))
    }

    trace <- numeric()
    current <- objective(theta)

    if (!is.finite(current$value)) {
        return(unavailable("numerical_failure", "Nonfinite initial objective."))
    }

    trace <- c(trace, current$value)

    for (iteration in seq.int(0L, maxit)) {

        g <- current$gradient

        if (all(is.finite(g)) && max(abs(g)) <= tolerance) {

            beta <- theta / scales

            final <- rs_d5_eval(
                beta, design, y, lambda, FALSE
            )

            if (!is.finite(final$value) ||
                any(!is.finite(final$gradient))) {
                break
            }

            return(list(
                status = "converged",
                reason = "",
                converged = TRUE,
                beta = stats::setNames(
                    beta, c("(Intercept)", colnames(x))
                ),
                objective = final$value,
                gradient_max = max(abs(final$gradient)),
                scaled_gradient_max = max(abs(g)),
                iterations = iteration,
                trace = trace,
                scale = scales,
                tolerance = tolerance,
                event_counts = rs_d5_counts(y)
            ))
        }

        if (iteration == maxit) {
            ans <- unavailable(
                "nonconvergence",
                "Maximum iteration limit reached before score convergence.",
                iteration
            )
            ans$trace <- trace
            return(ans)
        }

        H <- current$hessian

        if (any(!is.finite(H)) || any(!is.finite(g))) {
            break
        }

        # Curvature regularization applies only to the
        # numerical step; it is not an objective penalty.
        step <- NULL

        for (damping in c(0, 1e-12, 1e-10, 1e-8, 1e-6)) {
            R <- tryCatch(
                chol(H + diag(damping, nrow(H))),
                error = function(e) NULL
            )

            if (!is.null(R)) {
                proposal <- backsolve(
                    R, forwardsolve(t(R), g)
                )

                if (all(is.finite(proposal)) &&
                    sum(g * proposal) > 0) {
                    step <- proposal
                    break
                }
            }
        }

        if (is.null(step)) step <- g

        directional <- sum(g * step)

        if (!is.finite(directional) || directional <= 0) {
            break
        }

        accepted <- FALSE
        alpha <- 1

        for (backtrack in 0:50) {

            next_theta <- theta - alpha * step
            next_value <- objective(next_theta)

            if (is.finite(next_value$value) &&
                all(is.finite(next_value$gradient))) {

                descent <- next_value$value <=
                    current$value - 1e-4 * alpha * directional

                rounding <- next_value$value <=
                    current$value +
                    4 * .Machine$double.eps *
                    max(1, abs(current$value)) &&
                    max(abs(next_value$gradient)) <
                    max(abs(g)) / 2

                if (descent || rounding) {
                    accepted <- TRUE
                    break
                }
            }

            alpha <- alpha / 2
        }

        if (!accepted) {
            ans <- unavailable(
                "nonconvergence",
                "No acceptable finite descent step.",
                iteration
            )
            ans$trace <- trace
            return(ans)
        }

        theta <- next_theta
        current <- next_value
        trace <- c(trace, current$value)
    }

    ans <- unavailable(
        "numerical_failure",
        "Nonfinite objective, score or curvature."
    )

    ans$trace <- trace
    ans
}

rs_d5_offset <- function(y, eta) {

    if (!rs_d5_both(y)) {
        return(list(
            status = "single_class",
            delta = NA_real_,
            reason = "Finite unpenalized offset recalibration does not exist."
        ))
    }

    if (any(!is.finite(eta))) {
        return(list(
            status = "structurally_unavailable",
            delta = NA_real_,
            reason = "A finite source linear predictor is required for B."
        ))
    }

    score <- function(delta) {
        mean(ifelse(
            y == 1,
            -stats::plogis(-eta - delta),
            stats::plogis(eta + delta)
        ))
    }

    lo <- -max(eta) - 40
    hi <- -min(eta) + 40

    root <- tryCatch(
        stats::uniroot(
            score, c(lo, hi),
            tol = 1e-12, maxiter = 1000L
        ),
        error = function(e) NULL
    )

    if (is.null(root) ||
        !is.finite(root$root) ||
        abs(score(root$root)) > 1e-8) {

        return(list(
            status = "nonconvergence",
            delta = NA_real_,
            reason = "Offset score root not numerically verified."
        ))
    }

    list(
        status = "converged",
        delta = root$root,
        score = score(root$root),
        reason = ""
    )
}

# ============================================================
# Source-model representations
# ============================================================

rs_d5_source <- function(
    model, coefficients, intercept, predictors,
    center, scale, source_x, source_y,
    predictions, path, path_lambda, path_objective,
    sufficient, lambda, verification_data,
    provenance, prediction_type
) {

    rs_d5_require(
        is.null(sufficient),
        "Gaussian cross-product sufficient statistics do not identify a logistic likelihood."
    )

    rs_d5_require(
        sum(c(!is.null(model), !is.null(coefficients),
              !is.null(predictions))) <= 1L,
        "Ambiguous binary source representation."
    )

    rs_d5_require(
        !xor(is.null(source_x), is.null(source_y)),
        "Source predictors and outcomes must be supplied together."
    )

    rs_d5_require(
        is.character(provenance) &&
            length(provenance) == 1L &&
            !is.na(provenance) && nzchar(provenance),
        "Source provenance is required."
    )

    schema <- NULL
    representation <- "coefficients"
    verification <- "caller_declared"
    fitting <- list(
        objective_equivalence = FALSE,
        objective = "external_or_unspecified",
        family = "binomial",
        link = "logit"
    )

    beta <- NULL
    prediction_eta <- NULL
    prediction_type <- match.arg(
        prediction_type, c("link", "response")
    )

    if (!is.null(model)) {

        rs_d5_require(
            is.null(center) && is.null(scale) &&
                is.null(coefficients) && is.null(predictions),
            "External models already determine their transformations."
        )

        if (inherits(model, "glm")) {

            rs_d5_require(
                identical(model$family$family, "binomial") &&
                    identical(model$family$link, "logit") &&
                    isTRUE(model$converged) &&
                    !isTRUE(model$boundary) &&
                    is.null(model$offset) &&
                    !length(attr(model$terms, "offset")) &&
                    is.null(model$na.action) &&
                    is.null(model$call$weights) &&
                    all(model$prior.weights == 1) &&
                    is.null(lambda),
                paste0(
                    "Unsupported binomial glm configuration: ",
                    paste(c(
                        if (!identical(model$family$family, "binomial"))
                            "response family must be binomial",
                        if (!identical(model$family$link, "logit"))
                            "link must be logit",
                        if (!isTRUE(model$converged))
                            "model did not converge",
                        if (isTRUE(model$boundary))
                            "boundary fit is unsupported",
                        if (!is.null(model$offset) ||
                            length(attr(model$terms, "offset")))
                            "offsets are unsupported",
                        if (!is.null(model$na.action))
                            "omitted observations are unsupported",
                        if (!is.null(model$call$weights) ||
                            !isTRUE(all(model$prior.weights == 1)))
                            "observation weights are unsupported",
                        if (!is.null(lambda))
                            "native glm does not establish a ridge penalty"
                    ), collapse = "; "),
                    "."
                )
            )

            mf <- stats::model.frame(model)
            original_y <- stats::model.response(mf)

            rs_d5_binary(original_y, nrow(mf))

            rs_d5_require(
                rs_d5_both(original_y),
                "Single-class external glm is unsupported."
            )

            b <- stats::coef(model)

            rs_d5_require(
                is.numeric(b) && is.null(dim(b)) &&
                    all(is.finite(b)) &&
                    model$rank == length(b) &&
                    "(Intercept)" %in% names(b),
                "Aliased, rank-deficient or intercept-free glm is unsupported."
            )

            terms <- stats::delete.response(model$terms)

            # Deliberately restricted to recoverable bare
            # predictor variables, including ordinary factors.
            # No arbitrary formula functions are evaluated.
            variables <- as.list(attr(terms, "variables"))[-1L]

            rs_d5_require(
                all(vapply(variables, is.symbol, logical(1L))),
                "This binary glm adapter supports bare predictor variables and their formula interactions, not transformed terms."
            )

            contrasts <- model$contrasts

            for (nm in names(contrasts)) {
                lev <- model$xlevels[[nm]]
                value <- contrasts[[nm]]

                rs_d5_require(
                    !is.null(lev),
                    "Unrecoverable factor levels."
                )

                if (is.character(value)) {
                    rs_d5_require(
                        length(value) == 1L &&
                            value %in% c(
                                "contr.treatment", "contr.sum",
                                "contr.helmert", "contr.SAS"
                            ),
                        "Unsupported named factor contrast."
                    )

                    value <- getExportedValue(
                        "stats", value
                    )(lev)
                }

                rs_d5_require(
                    is.matrix(value) && is.numeric(value) &&
                        nrow(value) == length(lev) &&
                        all(is.finite(value)),
                    "Invalid external contrast matrix."
                )

                if (is.null(rownames(value))) {
                    rownames(value) <- lev
                }

                rs_d5_require(
                    identical(rownames(value), lev),
                    "Ambiguous contrast identities."
                )

                contrasts[[nm]] <- value
            }

            environment(terms) <- asNamespace("stats")

            schema <- list(
                terms = terms,
                required_variables = all.vars(
                    attr(terms, "variables")
                ),
                xlevels = model$xlevels,
                contrasts = contrasts,
                intercept = TRUE
            )

            coefficients <- b[names(b) != "(Intercept)"]
            intercept <- unname(b["(Intercept)"])

            representation <- "binomial_glm"

            if (is.null(verification_data)) {
                verification_data <- mf
            }

            fitting$objective <- "unweighted_binomial_logit"

        } else if (inherits(model, "glmnet") &&
                   inherits(model, "lognet")) {

            rs_d5_require(
                requireNamespace("glmnet", quietly = TRUE),
                "glmnet is required for this source adapter."
            )

            rs_d5_require(
                is.numeric(model$call$alpha) &&
                    length(model$call$alpha) == 1L &&
                    model$call$alpha == 0 &&
                    !is.null(lambda) &&
                    length(lambda) == 1L &&
                    is.finite(lambda) &&
                    lambda %in% model$lambda &&
                    is.null(model$call$weights) &&
                    is.null(model$call$offset) &&
                    !isTRUE(model$offset) &&
                    is.null(model$call$penalty.factor) &&
                    (is.null(model$call$intercept) ||
                     identical(model$call$intercept, TRUE)),
                "Only explicitly fitted, unweighted binomial ridge glmnet models at an existing penalty are supported."
            )

            rs_d5_require(
                identical(as.character(model$classnames), c("0", "1")),
                "glmnet event coding must be demonstrably 0 then 1."
            )

            rs_d5_require(
                !is.null(verification_data),
                "Supply predictor verification_data for binomial glmnet."
            )

            b <- as.matrix(stats::coef(model, s = lambda))[, 1L]

            coefficients <- b[names(b) != "(Intercept)"]
            intercept <- unname(b["(Intercept)"])

            representation <- "binomial_glmnet_ridge"

            fitting$objective <- "external_glmnet_binomial_ridge"
            fitting$selected_lambda <- lambda
            fitting$standardize <- if (
                is.null(model$call$standardize)
            ) TRUE else model$call$standardize

            # Prediction equivalence is not a declaration
            # that external penalties identify our source path.
            fitting$objective_equivalence <- FALSE

        } else {

            stop(
                "Unsupported external binary model. Use a restricted binomial logit glm or ridge glmnet.",
                call. = FALSE
            )
        }

    } else if (is.null(coefficients) && is.null(predictions)) {

        rs_d5_require(
            !is.null(source_x) &&
                is.null(path) &&
                is.null(center) && is.null(scale) &&
                is.null(lambda),
            "Raw binary source observations are required."
        )

        representation <- "raw_data"

    } else if (!is.null(predictions)) {

        rs_d5_require(
            is.numeric(predictions) &&
                is.null(dim(predictions)) &&
                length(predictions) > 0L &&
                !anyNA(predictions) &&
                is.null(source_x) && is.null(path) &&
                is.null(center) && is.null(scale),
            "Invalid prediction-only source representation."
        )

        rs_d2_ids(
            names(predictions), length(predictions),
            "stored prediction IDs"
        )

        if (prediction_type == "response") {
            rs_d5_require(
                all(is.finite(predictions)) &&
                    all(predictions >= 0 & predictions <= 1),
                "Stored probabilities must be within [0,1]."
            )

            prediction_eta <- stats::qlogis(predictions)
        } else {
            rs_d5_require(
                all(is.finite(predictions)),
                "Externally supplied link predictions must be finite."
            )

            prediction_eta <- predictions
        }

        names(prediction_eta) <- names(predictions)

        rs_d2_ids(
            predictors, length(predictors),
            "prediction-only predictor names"
        )

        rs_d5_require(
            length(predictors) > 0L,
            "Supply predictor identities for target-only fitting."
        )

        representation <- "predictions"
    }

    if (!is.null(coefficients)) {

        rs_d5_require(
            is.numeric(coefficients) &&
                is.null(dim(coefficients)) &&
                length(coefficients) > 0L &&
                all(is.finite(coefficients)) &&
                is.numeric(intercept) &&
                length(intercept) == 1L &&
                is.finite(intercept),
            "Invalid finite logistic coefficients."
        )

        rs_d2_ids(
            names(coefficients), length(coefficients),
            "coefficient predictor identities"
        )

        if (!is.null(predictors)) {
            rs_d5_require(
                setequal(predictors, names(coefficients)),
                "Incompatible coefficient predictor identities."
            )
            coefficients <- coefficients[predictors]
        } else {
            predictors <- names(coefficients)
        }

        if (!is.null(center) || !is.null(scale)) {

            rs_d5_require(
                is.numeric(center) && is.numeric(scale) &&
                    identical(names(center), predictors) &&
                    identical(names(scale), predictors) &&
                    all(is.finite(center)) &&
                    all(is.finite(scale) & scale > 0),
                "Center and scale must explicitly align with the coefficient coordinates."
            )

            coefficients <- coefficients / scale

            intercept <- intercept -
                sum(center * coefficients)
        }

        beta <- c(
            "(Intercept)" = as.numeric(intercept),
            coefficients
        )

        rs_d5_require(
            all(is.finite(beta)),
            "Coefficient coordinate conversion overflowed."
        )
    }

    object <- structure(
        list(
            family = "binomial",
            link = "logit",
            event = 1,
            representation = representation,
            predictors = predictors,
            beta = beta,
            schema = schema,
            data = NULL,
            path = NULL,
            path_lambda = NULL,
            path_objective = NULL,
            predictions = prediction_eta,
            prediction_type = prediction_type,
            provenance = provenance,
            verification = verification,
            fitting = fitting
        ),
        class = c(
            "ridge_logistic_source",
            "ridge_source_model"
        )
    )

    if (!is.null(source_x)) {

        x <- if (representation == "raw_data") {
            rs_d5_matrix(source_x)
        } else {
            rs_d2_design(object, source_x)
        }

        y <- rs_d5_binary(source_y, nrow(x))

        if (is.null(object$predictors)) {
            object$predictors <- colnames(x)
        }

        ids <- rs_d5_ids(x, prefix = "S")

        if (!is.null(names(source_y))) {
            rs_d5_require(
                identical(names(source_y), ids),
                "Source outcome identities do not align."
            )
        }

        object$data <- list(x = x, y = y, ids = ids)
    }

    if (!is.null(path)) {

        rs_d2_lambda(path_lambda)

        rs_d5_require(
            !is.null(beta) &&
                is.null(center) && is.null(scale) &&
                identical(path_objective, rs_d5_objective_name()) &&
                is.matrix(path) && is.numeric(path) &&
                nrow(path) == length(beta) &&
                ncol(path) == length(path_lambda) &&
                identical(rownames(path), names(beta)) &&
                all(is.finite(path)),
            "Logistic path requires the exact declared objective, penalty grid and raw design coordinates."
        )

        object$path <- path
        object$path_lambda <- path_lambda
        object$path_objective <- path_objective

    } else {

        rs_d5_require(
            is.null(path_lambda) && is.null(path_objective),
            "Path declarations require an actual coefficient path."
        )
    }

    if (!is.null(model)) {

        if (representation == "binomial_glm") {

            expected <- as.numeric(stats::predict(
                model, newdata = verification_data,
                type = "link"
            ))

            actual <- rs_d2_linear(
                rs_d2_design(object, verification_data),
                beta
            )

            # Reject evidently separated or unstable
            # unpenalized external fits.
            eta_training <- as.numeric(model$linear.predictors)

            separation <- all(
                eta_training[original_y == 1] >
                    min(eta_training[original_y == 0])
            ) && (
                min(eta_training[original_y == 1]) >=
                max(eta_training[original_y == 0])
            )

            rs_d5_require(
                !separation &&
                    !any(model$fitted.values <= 0 |
                         model$fitted.values >= 1),
                "Separated or numerically degenerate glm is unsupported."
            )

        } else {

            vx <- rs_d5_matrix(
                verification_data, object$predictors
            )

            expected <- as.numeric(stats::predict(
                model, newx = vx, s = lambda,
                type = "link"
            ))

            actual <- rs_d2_linear(vx, beta)
        }

        rs_d5_require(
            length(actual) == length(expected) &&
                all(is.finite(expected)) &&
                all(abs(actual - expected) <=
                    1e-8 * pmax(1, abs(expected))),
            "External logistic prediction equivalence failed."
        )

        object$verification <- "verified_link_predictions"
    }

    object$capabilities <- c(
        retain = !is.null(beta) ||
            !is.null(prediction_eta) ||
            !is.null(object$data),
        recalibrate = !is.null(beta) ||
            (!is.null(prediction_eta) &&
             all(is.finite(prediction_eta))),
        retune = !is.null(object$data) || !is.null(path),
        pooled_cv = !is.null(object$data),
        target_only = TRUE,
        fixed_penalty_pool = !is.null(object$data)
    )

    object
}

rs_source_model <- function(
    model = NULL, coefficients = NULL, intercept = 0,
    predictors = NULL, center = NULL, scale = NULL,
    source_x = NULL, source_y = NULL, predictions = NULL,
    path = NULL, path_lambda = NULL, path_objective = NULL,
    sufficient = NULL, lambda = NULL,
    verification_data = NULL,
    provenance = "User-supplied source model",
    family = c("gaussian", "binomial"),
    prediction_type = c("link", "response")
) {

    if (missing(family)) {
        family <- if (
            inherits(model, "glm") ||
            inherits(model, "lognet")
        ) "binomial" else "gaussian"
    }

    family <- rs_d5_family(family)

    if (family == "gaussian") {
        rs_d5_require(
            !inherits(model, "glm") &&
                !inherits(model, "lognet"),
            "Binary model cannot enter a Gaussian workflow."
        )

        return(rs_d5_gaussian_source(
            model, coefficients, intercept, predictors,
            center, scale, source_x, source_y, predictions,
            path, path_lambda, path_objective, sufficient,
            lambda, verification_data, provenance
        ))
    }

    rs_d5_source(
        model, coefficients, intercept, predictors,
        center, scale, source_x, source_y, predictions,
        path, path_lambda, path_objective, sufficient,
        lambda, verification_data, provenance,
        match.arg(prediction_type)
    )
}

rs_d5_link <- function(object, x = NULL, ids = NULL) {

    if (object$representation == "predictions") {

        rs_d5_require(
            !is.null(ids),
            "Prediction-only sources require aligned observation IDs."
        )

        return(unname(object$predictions[ids]))
    }

    rs_d5_require(
        !is.null(object$beta),
        "Raw binary source data require an authorized source fit."
    )

    rs_d2_linear(rs_d2_design(object, x), object$beta)
}

predict.ridge_logistic_source <- function(
    object, newdata = NULL, ids = NULL,
    type = c("response", "link"), ...
) {

    type <- match.arg(type)

    if (object$representation == "predictions") {

        rs_d5_require(
            is.null(newdata) && !is.null(ids),
            "Prediction-only sources cannot predict arbitrary new data."
        )

        rs_d2_ids(ids, length(ids), "prediction IDs")

        rs_d5_require(
            all(ids %in% names(object$predictions)),
            "Unknown stored prediction ID."
        )

    } else {

        rs_d5_require(
            is.null(ids),
            "Coefficient prediction uses newdata rather than stored IDs."
        )
    }

    eta <- rs_d5_link(object, newdata, ids)

    if (type == "link") eta else stats::plogis(eta)
}

summary.ridge_logistic_source <- function(object, ...) {
    list(
        family = object$family,
        link = object$link,
        event = object$event,
        representation = object$representation,
        predictors = object$predictors,
        coefficients = object$beta,
        source_counts = if (!is.null(object$data)) {
            rs_d5_counts(object$data$y)
        } else NULL,
        capabilities = object$capabilities,
        provenance = object$provenance,
        verification = object$verification,
        fitting = object$fitting,
        path_objective = object$path_objective,
        path_lambda = object$path_lambda,
        stored_prediction_n = length(object$predictions)
    )
}

print.ridge_logistic_source <- function(x, ...) {
    print(summary(x))
    invisible(x)
}

rs_d5_path_fit <- function(x, y, lambda, alpha = 0) {
    if (alpha > 0) return(rs_en_path(x, y, lambda, alpha, "binomial"))

    out <- vector("list", length(lambda))

    # Warm starts are used only after verified convergence.
    # Original penalty-grid order determines exact-tie handling.
    initial <- NULL

    for (i in order(lambda, decreasing = TRUE)) {

        out[[i]] <- rs_d5_fit(
            x, y, lambda[i], initial = initial
        )

        if (isTRUE(out[[i]]$converged)) {
            initial <- out[[i]]$beta
        }
    }

    beta <- vapply(
        out, function(z) z$beta,
        numeric(ncol(x) + 1L)
    )

    rownames(beta) <- c("(Intercept)", colnames(x))

    list(
        coefficients = beta,
        fits = out,
        valid = vapply(
            out, function(z) isTRUE(z$converged),
            logical(1L)
        )
    )
}

rs_source_path <- function(
    object, lambda,
    adaptation_x = NULL, adaptation_y = NULL
) {

    if (!rs_d5_is_binary(object)) {
        return(rs_d5_gaussian_path(
            object, lambda, adaptation_x, adaptation_y
        ))
    }

    rs_d2_lambda(lambda)

    rs_d5_require(
        !xor(is.null(adaptation_x), is.null(adaptation_y)),
        "Adaptation predictors and outcomes must be paired."
    )

    pooling <- !is.null(adaptation_x)

    if (!is.null(object$data)) {

        x <- object$data$x
        y <- object$data$y

        if (pooling) {

            a <- rs_d2_design(object, adaptation_x)
            b <- rs_d5_binary(adaptation_y, nrow(a))

            x <- rbind(x, a)
            y <- c(y, b)
        }

        result <- rs_d5_path_fit(x, y, lambda)

        rs_d5_require(
            all(result$valid),
            "At least one requested logistic source-path fit is unavailable or nonconvergent."
        )

        return(result$coefficients)
    }

    if (!pooling && !is.null(object$path)) {

        i <- match(lambda, object$path_lambda)

        rs_d5_require(
            !anyNA(i),
            "Requested logistic source penalties were not supplied."
        )

        return(object$path[, i, drop = FALSE])
    }

    stop(
        "Insufficient information for the requested logistic path.",
        call. = FALSE
    )
}

# ============================================================
# Family-appropriate cross-validation
# ============================================================

rs_d5_subset_meta <- function(meta, i) {
    lapply(meta, function(z) z[i])
}

rs_d5_plan <- function(spec, meta, role,
                       restriction = "ordinary") {

    if (!is.null(spec) && isTRUE(spec$disabled)) return(NULL)

    if (is.null(spec)) {

        rs_d5_require(
            restriction == "ordinary",
            paste(role, "requires an explicit non-ordinary validation specification.")
        )

        spec <- list(
            method = "ordinary",
            k = min(5L, length(meta$ids))
        )
    }

    if (restriction != "ordinary") {
        spec$restriction <- restriction
    }

    # Existing Q7 validator checks the actual membership,
    # observation IDs, groups and temporal restrictions.
    result <- rs_q7_plan(
        spec, meta, role,
        draw = function(n) seq_len(n)
    )

    # Q7 returns a validated wrapper.
    # Binary tuning consumes its actual inner plan.
    result$plan
}

rs_d5_tune <- function(x, y, lambda, plan, loss, alpha = 0) {

    if (is.null(plan)) {
        return(list(
            status = "structurally_unavailable",
            index = NA_integer_,
            scores = rep(NA_real_, length(lambda)),
            reason = "No authorized valid tuning plan."
        ))
    }

    contract <- rs_q7_q4$validate_plan(plan)

    rs_d5_require(
        nrow(x) == plan$n && length(y) == plan$n,
        "Tuning plan does not match its fitting observations."
    )

    total <- numeric(length(lambda))
    valid <- rep(TRUE, length(lambda))
    records <- vector("list", length(plan$splits))
    denominator <- 0L

    for (i in seq_along(plan$splits)) {

        split <- plan$splits[[i]]

        fitted <- rs_d5_path_fit(
            x[split$train, , drop = FALSE],
            y[split$train], lambda, alpha
        )

        fold_losses <- matrix(
            NA_real_,
            length(split$assess), length(lambda)
        )

        for (j in which(fitted$valid)) {

            eta <- rs_d2_linear(
                x[split$assess, , drop = FALSE],
                fitted$coefficients[, j]
            )

            fold_losses[, j] <- rs_d5_losses(
                y[split$assess], eta, loss
            )
        }

        good <- fitted$valid &
            apply(fold_losses, 2L, function(z) all(is.finite(z)))

        valid <- valid & good

        total[good] <- total[good] +
            colSums(fold_losses[, good, drop = FALSE])

        denominator <- denominator + length(split$assess)

        records[[i]] <- list(
            train_ids = plan$ids[split$train],
            assessment_ids = plan$ids[split$assess],
            train_counts = rs_d5_counts(y[split$train]),
            assessment_counts = rs_d5_counts(y[split$assess]),
            fits = fitted$fits,
            valid_penalties = good,
            losses = fold_losses
        )
    }

    stopifnot(denominator == contract$assessed_occurrences)

    scores <- rep(NA_real_, length(lambda))

    scores[valid] <- total[valid] / denominator

    index <- if (any(valid)) {
        which(valid)[which.min(scores[valid])]
    } else NA_integer_

    list(
        status = if (any(valid)) "available" else "tuning_failed",
        reason = if (any(valid)) "" else
            "Every penalty has at least one invalid training or assessment fold.",
        index = index,
        scores = scores,
        loss = loss,
        valid_penalties = valid,
        penalty_grid = lambda,
        boundary_selected = if (is.na(index)) NA else
            lambda[index] %in% range(lambda),
        aggregation = "assessment-occurrence weighted proper loss",
        assessment_occurrences = denominator,
        plan = plan,
        records = records
    )
}

rs_d5_merge_meta <- function(a, b) {

    common <- intersect(names(a), names(b))

    stats::setNames(
        lapply(common, function(nm) c(a[[nm]], b[[nm]])),
        common
    )
}

rs_d5_choose <- function(losses) {

    available <- apply(
        losses, 2L,
        function(z) all(is.finite(z) & z >= 0)
    )

    losses[, !available] <- NA_real_

    scores <- stats::setNames(rep(NA_real_, 5L), LETTERS[1:5])

    scores[available] <- colMeans(
        losses[, available, drop = FALSE]
    )

    if (isTRUE(available["A"])) {

        result <- rs_d2_select(losses, available)

        # The old helper's mathematical operation is
        # family-independent. Its MSE field name is not.
        for (rule in c("F", "G")) {
            result[[rule]]$validation_loss <-
                result[[rule]]$validation_mse

            result[[rule]]$validation_mse <- NULL

            result[[rule]]$rule <- if (rule == "F") {
                "minimum_proper_loss"
            } else {
                "paired_one_standard_error"
            }
        }

        return(result)
    }

    list(
        F = list(
            selected = if (any(available)) {
                names(scores)[which.min(scores)]
            } else NA_character_,
            validation_loss = scores,
            rule = "minimum_proper_loss"
        ),
        G = list(
            selected = NA_character_,
            validation_loss = scores,
            rule = "paired_one_standard_error",
            reason = "Valid retention is required for G."
        )
    )
}

rs_d5_raw_fit <- function(object, lambda, plan, loss, alpha = 0) {

    tuning <- rs_d5_tune(
        object$data$x, object$data$y,
        lambda, plan, loss, alpha
    )

    if (is.na(tuning$index)) {
        return(list(
            model = object,
            tuning = tuning,
            fit = NULL
        ))
    }

    full <- NULL
    if (alpha > 0) {
        full <- rs_en_path(object$data$x, object$data$y, lambda, alpha, "binomial")
        fitted <- full$fits[[tuning$index]]
        if (!fitted$converged) fitted <- rs_en_binary_fit(object$data$x, object$data$y, lambda[tuning$index], alpha)
    } else {
        fitted <- rs_en_binary_fit(object$data$x, object$data$y, lambda[tuning$index], alpha)
    }

    if (fitted$converged) {

        object$beta <- fitted$beta

        object$representation <- "fitted_source_data"

        # Finite fitted source coefficients support offset
        # recalibration. This does not guarantee estimation
        # success in a particular adaptation sample.
        object$capabilities["recalibrate"] <- TRUE

        object$fitting <- list(
            family = "binomial",
            objective = rs_en_objective("binomial", alpha),
            objective_equivalence = TRUE,
            selected_lambda = lambda[tuning$index]
        )

        if (alpha > 0) object$fitting$regularization <- object$regularization
        object$verification <- "verified_internal_logistic_fit"
    }

    result <- list(model = object, tuning = tuning, fit = fitted)
    if (alpha > 0) result$path <- full
    result
}

rs_d5_update <- function(
    source, target_x, target_y, allocation,
    target_order, lambda, validation, loss, uncertainty, alpha = 0, source_cache = NULL
) {

    rs_d2_lambda(lambda)

    rs_d5_require(
        length(lambda) >= 2L,
        "At least two distinct positive penalties are required."
    )

    x <- rs_d2_design(source, target_x)
    n <- nrow(x)
    y <- rs_d5_binary(target_y, n)

    rs_d5_require(
        length(allocation) == 1L,
        "One allocation is required for a binary update."
    )

    na <- rs_allocation_size(n, allocation)

    rs_d5_require(
        na >= 5L && n - na >= 2L,
        "Need at least five adaptation and two validation observations."
    )

    cfg <- if (is.null(validation)) rs_validation() else validation

    rs_d5_require(
        inherits(cfg, "ridgeShift_validation") &&
            is.null(cfg$registry) &&
            cfg$randomization == "sequential",
        "Binary updating supports explicit plans or deterministic ordinary folds, not allocation RNG registries."
    )

    mode <- cfg$partition_mode

    ids <- rs_d5_ids(x, cfg$target_meta$ids)

    if (!is.null(names(target_y))) {
        rs_d5_require(
            identical(names(target_y), ids),
            "Target outcome identities do not align."
        )
    }

    tm <- cfg$target_meta
    tm$ids <- ids
    tm <- rs_q7_metadata(tm, n, "T")

    sm <- NULL

    if (!is.null(source$data)) {

        sm <- cfg$source_meta

        if (is.null(sm$ids)) sm$ids <- source$data$ids

        sm <- rs_q7_metadata(
            sm, nrow(source$data$x), "S"
        )

        # Explicit metadata is authoritative when original
        # source rows had no informative row names.
        rn <- rownames(source$data$x)

        if (!is.null(rn) &&
            !identical(rn, as.character(seq_len(nrow(source$data$x))))) {
            rs_d5_require(
                identical(rn, sm$ids),
                "Source metadata do not align with stored rows."
            )
        }

        rs_d5_require(
            !length(intersect(sm$ids, tm$ids)),
            "Source and target observation identities overlap."
        )

    } else {

        rs_d5_require(
            !length(cfg$source_meta) &&
                is.null(cfg$source) &&
                (is.null(cfg$pooled) || isTRUE(cfg$pooled$disabled)),
            "Source-dependent tuning requires individual source observations."
        )
    }

    if (alpha > 0 && !is.null(cfg$partitions) && !is.null(target_order)) {
        part <- rs_q7_record(cfg$partitions, allocation)
        stopifnot(identical(as.integer(target_order), as.integer(c(part$adaptation, part$validation))))
    }

    if (is.null(target_order)) {

        target_order <- if (mode == "chronological") {
            order(tm$time)
        } else seq_len(n)
    }

    rs_d5_require(
        is.numeric(target_order) &&
            length(target_order) == n &&
            !anyNA(target_order) &&
            setequal(target_order, seq_len(n)),
        "Invalid target observation ordering."
    )

    if (!is.null(cfg$partitions)) {

        part <- rs_q7_record(
            cfg$partitions, allocation
        )

        ai <- part$adaptation
        vi <- part$validation

        rs_d5_require(
            length(ai) == na && length(vi) == n - na,
            "Explicit partition does not match the allocation."
        )

    } else {

        ai <- head(target_order, na)
        vi <- tail(target_order, n - na)
    }

    if (mode == "chronological") {
        rs_q7_temporal(tm)
        if (!is.null(sm)) rs_q7_temporal(sm)
    }

    outer <- rs_q7_q4$outer_partition(
        source_ids = if (is.null(sm)) character() else sm$ids,
        target_ids = tm$ids,
        adaptation = ai,
        validation = vi,
        mode = mode,
        source_groups = if (is.null(sm)) character() else sm$groups,
        target_groups = tm$groups,
        source_time = if (is.null(sm)) numeric() else sm$time,
        target_time = tm$time,
        source_label_available = if (is.null(sm)) {
            numeric()
        } else sm$label_available,
        target_label_available = tm$label_available,
        target_decision_time = tm$time
    )

    ai <- outer$adaptation
    vi <- outer$validation

    xa <- x[ai, , drop = FALSE]
    ya <- y[ai]

    xv <- x[vi, , drop = FALSE]
    yv <- y[vi]

    am <- rs_d5_subset_meta(tm, ai)

    raw <- NULL

    if (source$representation == "raw_data") {

        plan <- rs_d5_plan(
            cfg$source, sm, "source", mode
        )

        raw <- if (is.null(source_cache)) rs_d5_raw_fit(source, lambda, plan, loss, alpha) else source_cache(source, lambda, plan, loss, alpha)

        source <- raw$model

    } else {

        rs_d5_require(
            is.null(cfg$source),
            "External retention does not use source CV."
        )
    }

    candidates <- LETTERS[1:5]

    coefficients <- matrix(
        NA_real_, ncol(x) + 1L, 5L,
        dimnames = list(c("(Intercept)", colnames(x)),
                        candidates)
    )

    eta <- matrix(
        NA_real_, length(vi), 5L,
        dimnames = list(ids[vi], candidates)
    )

    status <- stats::setNames(
        rep("structurally_unavailable", 5L),
        candidates
    )

    reasons <- stats::setNames(
        rep("Required source information is absent.", 5L),
        candidates
    )

    penalties <- stats::setNames(rep(NA_real_, 5L), candidates)

    # Record the source slope penalty when its provenance
    # is established. Intercept-only recalibration does
    # not estimate or select a new ridge penalty.
    inherited_penalty <- source$fitting$inherited_slope_penalty

    if (is.null(inherited_penalty)) {
        known_lambda <- source$fitting$selected_lambda

        if (is.numeric(known_lambda) &&
            length(known_lambda) == 1L &&
            is.finite(known_lambda) &&
            known_lambda > 0) {

            inherited_penalty <- list(
                value = known_lambda,
                objective = source$fitting$objective,
                objective_equivalence =
                    identical(source$fitting$objective,
                              rs_en_objective("binomial", alpha)) ||
                    isTRUE(source$fitting$objective_equivalence)
            )
        }
    }

    source_penalty <- if (is.null(inherited_penalty)) {
        NA_real_
    } else inherited_penalty$value

    inherited_origin <- if (is.null(inherited_penalty)) {
        "unknown_source_penalty"
    } else if (identical(
        inherited_penalty$objective,
        "external_glmnet_binomial_ridge"
    )) {
        "inherited_external_glmnet"
    } else "inherited_source"

    penalty_origin <- stats::setNames(
        rep("not_applicable_unavailable", 5L),
        candidates
    )

    fitted_models <- stats::setNames(vector("list", 5L), candidates)

    tuning <- list(source = raw, target = NULL,
                   pooled = NULL, retuning = NULL)

    offset <- NULL

    store <- function(candidate, model, values, penalty = NA_real_) {

        if (length(values) != length(vi) || anyNA(values)) {
            status[candidate] <<- "missing_prediction_information"
            reasons[candidate] <<- "Validation predictions are not fully aligned."
            return(invisible(FALSE))
        }

        losses <- rs_d5_losses(yv, values, loss)

        if (!all(is.finite(losses))) {
            status[candidate] <<- "nonfinite_validation_loss"
            reasons[candidate] <<- "The exact proper loss is infinite or invalid."
            return(invisible(FALSE))
        }

        eta[, candidate] <<- values

        fitted_models[candidate] <<- list(model)

        if (!is.null(model$beta)) {
            coefficients[, candidate] <<- model$beta
        }

        penalties[candidate] <<- penalty
        penalty_origin[candidate] <<- if (
            candidate %in% c("A", "B")
        ) {
            inherited_origin
        } else "newly_selected"
        status[candidate] <<- "available"
        reasons[candidate] <<- ""

        invisible(TRUE)
    }

    derived <- function(b, candidate, penalty = NA_real_) {

        z <- source

        z$representation <- "derived_coefficients"
        z$beta <- stats::setNames(
            as.numeric(b), rownames(coefficients)
        )

        z$data <- NULL
        z$path <- NULL
        z$path_lambda <- NULL
        z$path_objective <- NULL
        z$predictions <- NULL

        z$capabilities <- c(
            retain = TRUE, recalibrate = TRUE,
            retune = FALSE, pooled_cv = FALSE,
            target_only = TRUE, fixed_penalty_pool = FALSE
        )

        z$verification <- "verified_internal_update"

        z$fitting <- list(
            candidate = candidate,
            family = "binomial",
            selected_lambda = penalty,
            objective = if (candidate == "B") {
                "target_offset_intercept_score"
            } else rs_en_objective("binomial", alpha)
        )

        z
    }

    reference_eta <- if (source$representation == "predictions") {

        unname(source$predictions[ids])

    } else if (!is.null(source$beta)) {

        rs_d2_linear(x, source$beta)

    } else rep(NA_real_, n)

    # A: retention. Boundary probabilities remain exact.
    if (!anyNA(reference_eta[vi])) {

        store("A", source, reference_eta[vi], source_penalty)

    } else {

        status["A"] <- if (is.null(source$beta) &&
                           source$representation != "predictions") {
            "source_fit_unavailable"
        } else "missing_prediction_information"

        reasons["A"] <- "Retention predictions cannot be fully established."
    }

    # B: offset intercept recalibration.
    if (all(is.finite(reference_eta[ai])) &&
        all(is.finite(reference_eta[vi]))) {

        offset <- rs_d5_offset(
            ya, reference_eta[ai]
        )

        if (offset$status == "converged") {

            if (source$representation == "predictions") {

                b <- source

                b$predictions <- b$predictions + offset$delta

                b$verification <- "aligned_offset_recalibration"

            } else {

                b <- source$beta
                b[1L] <- b[1L] + offset$delta
                b <- derived(b, "B")
                b$fitting$inherited_slope_penalty <-
                    inherited_penalty
            }

            store("B", b, reference_eta[vi] + offset$delta,
                  source_penalty)

        } else {

            status["B"] <- offset$status
            reasons["B"] <- offset$reason
        }

    } else {

        reasons["B"] <- "Finite source link predictions are required throughout adaptation and validation."
    }

    # C: choose a source ridge path using adaptation loss.
    cp <- NULL

    if (!is.null(source$data)) {

        cp <- if (alpha > 0 && !is.null(raw$path)) raw$path else rs_d5_path_fit(
            source$data$x, source$data$y, lambda, alpha
        )

    } else if (!is.null(source$path)) {

        ix <- match(lambda, source$path_lambda)

        if (!anyNA(ix)) {

            cp <- list(
                coefficients = source$path[, ix, drop = FALSE],
                valid = rep(TRUE, length(lambda)),
                fits = NULL
            )
        }
    }

    if (!is.null(cp)) {

        scores <- rep(NA_real_, length(lambda))

        for (j in which(cp$valid)) {

            z <- rs_d5_losses(
                ya, rs_d2_linear(xa, cp$coefficients[, j]),
                loss
            )

            if (all(is.finite(z))) scores[j] <- mean(z)
        }

        tuning$retuning <- list(
            scores = scores,
            penalty_grid = lambda,
            path_fits = cp$fits
        )

        if (any(is.finite(scores))) {

            j <- which.min(scores)

            b <- derived(cp$coefficients[, j], "C", lambda[j])

            store(
                "C", b, rs_d2_linear(xv, b$beta), lambda[j]
            )

        } else {

            status["C"] <- "path_fitting_failure"
            reasons["C"] <- "No source-path candidate has a finite adaptation loss."
        }
    }

    # D: pooled source and authorized target adaptation rows.
    # E: authorized target adaptation rows only.

    fit_tuned <- function(candidate, xx, yy, meta, spec) {

        plan <- rs_d5_plan(spec, meta, candidate, mode)

        tuned <- rs_d5_tune(
            xx, yy, lambda, plan, loss, alpha
        )

        if (is.na(tuned$index)) {

            status[candidate] <<- tuned$status
            reasons[candidate] <<- tuned$reason

            return(tuned)
        }

        final <- rs_en_binary_fit(
            xx, yy, lambda[tuned$index], alpha
        )

        tuned$final_fit <- final

        if (final$converged) {

            b <- derived(
                final$beta, candidate,
                lambda[tuned$index]
            )

            store(
                candidate, b, rs_d2_linear(xv, b$beta),
                lambda[tuned$index]
            )

        } else {

            status[candidate] <<- final$status
            reasons[candidate] <<- final$reason
        }

        tuned
    }

    if (!is.null(source$data)) {

        tuning$pooled <- fit_tuned(
            "D",
            rbind(source$data$x, xa),
            c(source$data$y, ya),
            rs_d5_merge_meta(sm, am),
            rs_q7_specification(cfg$pooled, allocation)
        )
    }

    if (rs_d5_both(ya)) {

        tuning$target <- fit_tuned(
            "E", xa, ya, am,
            rs_q7_specification(cfg$target, allocation)
        )

    } else {

        status["E"] <- "single_class"

        reasons["E"] <- "No finite unpenalized target intercept."
    }

    losses <- matrix(
        NA_real_, nrow(eta), ncol(eta),
        dimnames = dimnames(eta)
    )

    for (candidate in candidates[status == "available"]) {

        losses[, candidate] <- rs_d5_losses(
            yv, eta[, candidate], loss
        )
    }

    decisions <- rs_d5_choose(losses)

    eligibility <- data.frame(
        candidate = candidates,
        available = unname(status == "available"),
        status = unname(status),
        reason = unname(reasons),
        validation_loss = unname(
            decisions$F$validation_loss
        ),
        penalty = unname(penalties),
        penalty_origin = unname(penalty_origin),
        stringsAsFactors = FALSE
    )

    structure(
        list(
            family = "binomial",
            event = 1,
            link = "logit",
            loss = loss,
            objective = rs_en_objective("binomial", alpha),
            source = summary(source),
            source_model = source,
            source_ids = if (is.null(sm)) character() else sm$ids,
            target_ids = ids,
            allocation = allocation,
            adaptation = ai,
            validation = vi,
            adaptation_ids = ids[ai],
            validation_ids = ids[vi],
            adaptation_counts = rs_d5_counts(ya),
            validation_counts = rs_d5_counts(yv),
            coefficients = coefficients,
            candidate_models = fitted_models,
            eligibility = eligibility,
            selected_penalties = penalties,
            offset_recalibration = offset,
            validation_link = eta,
            validation_probability = stats::plogis(eta),
            validation_outcomes = yv,
            validation_losses = losses,
            decisions = decisions,
            tuning = tuning,
            configuration = cfg,
            uncertainty = list(
                status = "unsupported",
                request = uncertainty,
                reason = "Policy G is a predictive heuristic; no automatic logistic inferential interval is constructed."
            ),
            limitations = c(
                "Event is numeric 1; non-event is numeric 0.",
                "Rare events can imply weak calibration despite numerical convergence.",
                "Validation losses are not independent assessment losses.",
                "New coefficient deployments do not inherit training observations or source paths.",
                "Failed tuning folds invalidate their penalty, rather than being discarded.",
                "No automatic threshold selection or class rebalancing."
            )
        ),
        class = "ridge_logistic_fit"
    )
}

rs_update <- function(
    source_x, source_y = NULL, target_x, target_y,
    allocation = 0.5, target_order = NULL,
    lambda = 10^seq(-4, 2, length.out = 25L),
    target_parameters = NULL,
    validation = NULL, uncertainty = NULL,
    family = c("gaussian", "binomial"),
    loss = c("log_loss", "brier")
) {

    if (missing(family)) {
        family <- if (rs_d5_is_binary(source_x)) {
            "binomial"
        } else "gaussian"
    }

    family <- rs_d5_family(family)

    if (family == "gaussian") {

        rs_d5_require(
            !rs_d5_is_binary(source_x),
            "Binary source model cannot enter Gaussian updating."
        )

        return(rs_d5_gaussian_update(
            source_x, source_y, target_x, target_y,
            allocation, target_order, lambda,
            target_parameters, validation, uncertainty
        ))
    }

    rs_d5_require(
        is.null(target_parameters),
        "Gaussian population-risk parameters are not valid for logistic prediction."
    )

    source <- if (inherits(source_x, "ridge_source_model")) {

        rs_d5_require(
            inherits(source_x, "ridge_logistic_source") &&
                is.null(source_y),
            "Incompatible source family or duplicated source outcomes."
        )

        source_x

    } else {

        rs_source_model(
            source_x = source_x, source_y = source_y,
            family = "binomial"
        )
    }

    rs_d5_update(
        source, target_x, target_y, allocation,
        target_order, lambda, validation,
        match.arg(loss), uncertainty
    )
}

rs_sensitivity <- function(
    source_x, source_y = NULL, target_x, target_y,
    allocations = c(0.5, 0.8),
    target_order = NULL,
    lambda = 10^seq(-4, 2, length.out = 25L),
    target_parameters = NULL,
    validation = NULL, uncertainty = NULL,
    family = c("gaussian", "binomial"),
    loss = c("log_loss", "brier")
) {

    if (missing(family)) {
        family <- if (rs_d5_is_binary(source_x)) {
            "binomial"
        } else "gaussian"
    }

    family <- rs_d5_family(family)

    if (family == "gaussian") {

        rs_d5_require(
            !rs_d5_is_binary(source_x),
            "Incompatible source family."
        )

        return(rs_d5_gaussian_sensitivity(
            source_x, source_y, target_x, target_y,
            allocations, target_order, lambda,
            target_parameters, validation, uncertainty
        ))
    }

    rs_d5_require(
        is.numeric(allocations) &&
            length(allocations) > 0L &&
            !anyDuplicated(allocations),
        "Distinct allocation fractions are required."
    )

    loss <- match.arg(loss)

    fits <- lapply(allocations, function(a) {

        rs_update(
            source_x, source_y, target_x, target_y,
            a, target_order, lambda, target_parameters,
            validation, uncertainty, "binomial", loss
        )
    })

    structure(
        list(
            family = "binomial",
            loss = loss,
            allocations = allocations,
            fits = fits,
            decisions = data.frame(
                allocation = allocations,
                F = vapply(fits, function(z) {
                    z$decisions$F$selected
                }, character(1L)),
                G = vapply(fits, function(z) {
                    z$decisions$G$selected
                }, character(1L))
            )
        ),
        class = "ridge_logistic_profile"
    )
}

rs_d5_get_model <- function(object, candidate) {

    if (candidate %in% c("F", "G")) {
        candidate <- object$decisions[[candidate]]$selected
    }

    if (length(candidate) != 1L || is.na(candidate)) return(NULL)

    object$candidate_models[[candidate]]
}

predict.ridge_logistic_fit <- function(
    object, newdata = NULL, rule = c("F", "G"),
    type = c("response", "link"),
    candidate = NULL, ids = NULL, ...
) {

    if (is.null(candidate)) candidate <- match.arg(rule)

    candidate <- match.arg(
        candidate, c(LETTERS[1:5], "F", "G")
    )

    source <- rs_d5_get_model(object, candidate)

    rs_d5_require(
        !is.null(source),
        "The requested candidate or selection is unavailable."
    )

    stats::predict(
        source, newdata = newdata, ids = ids,
        type = match.arg(type)
    )
}

summary.ridge_logistic_fit <- function(object, ...) {

    list(
        family = object$family,
        event = object$event,
        loss = object$loss,
        objective = object$objective,
        allocation = object$allocation,
        source = object$source,
        adaptation_counts = object$adaptation_counts,
        validation_counts = object$validation_counts,
        candidates = object$eligibility,
        decisions = object$decisions,
        uncertainty = object$uncertainty,
        limitations = object$limitations
    )
}

print.ridge_logistic_fit <- function(x, ...) {
    print(summary(x))
    invisible(x)
}

summary.ridge_logistic_profile <- function(object, ...) {
    list(
        family = object$family,
        loss = object$loss,
        allocations = object$allocations,
        decisions = object$decisions,
        fits = lapply(object$fits, summary)
    )
}

print.ridge_logistic_profile <- function(x, ...) {
    print(summary(x))
    invisible(x)
}

# ============================================================
# Independent probability-model assessment
# ============================================================

rs_d5_calibration <- function(y, eta) {

    finite <- is.finite(eta)

    unavailable <- list(
        status = "unavailable",
        intercept = NA_real_,
        slope = NA_real_,
        reason = ""
    )

    if (!length(y) || !rs_d5_both(y)) {

        unavailable$reason <- "Both outcome classes are required."

        return(unavailable)
    }

    if (!all(finite)) {

        unavailable$reason <- "Finite link predictions are required."

        return(unavailable)
    }

    adjustment <- rs_d5_offset(y, eta)

    unavailable$intercept <- adjustment$delta
    unavailable$intercept_status <- adjustment$status

    if (length(unique(eta)) < 2L) {

        unavailable$reason <- "Constant predictions do not identify a calibration slope."

        return(unavailable)
    }

    # One-dimensional separation and quasi-separation check.
    a <- eta[y == 0]
    b <- eta[y == 1]

    if (max(a) <= min(b) || max(b) <= min(a)) {

        unavailable$reason <- "Separated calibration regression."

        return(unavailable)
    }

    warnings <- character()

    fitted <- tryCatch(

        withCallingHandlers(
            stats::glm.fit(
                x = cbind(1, eta), y = y,
                family = stats::binomial(),
                control = stats::glm.control(
                    epsilon = 1e-10, maxit = 100L
                )
            ),
            warning = function(w) {
                warnings <<- c(warnings, conditionMessage(w))
                invokeRestart("muffleWarning")
            }
        ),

        error = function(e) NULL
    )

    if (is.null(fitted) ||
        !isTRUE(fitted$converged) ||
        isTRUE(fitted$boundary) ||
        fitted$rank != 2L ||
        any(!is.finite(fitted$coefficients)) ||
        length(warnings)) {

        unavailable$reason <- "Calibration regression not reliably fitted."

        return(unavailable)
    }

    score <- rs_d5_eval(
        fitted$coefficients, cbind(1, eta),
        y, 0, FALSE
    )

    if (max(abs(score$gradient)) > 1e-6) {

        unavailable$reason <- "Calibration score did not converge."

        return(unavailable)
    }

    list(
        status = "available",
        intercept = adjustment$delta,
        intercept_status = adjustment$status,
        joint_intercept = unname(fitted$coefficients[1L]),
        slope = unname(fitted$coefficients[2L]),
        reason = ""
    )
}

rs_d5_roc <- function(y, probability) {

    if (!length(y) || !rs_d5_both(y)) {

        return(list(
            available = FALSE,
            auc = NA_real_,
            curve = NULL,
            reason = "ROC AUC requires both outcome classes."
        ))
    }

    n1 <- sum(y == 1)
    n0 <- sum(y == 0)

    ranks <- rank(probability, ties.method = "average")

    auc <- (
        sum(ranks[y == 1]) - n1 * (n1 + 1) / 2
    ) / (n1 * n0)

    o <- order(probability, decreasing = TRUE)

    v <- probability[o]

    ends <- c(which(diff(v) != 0), length(v))

    curve <- data.frame(
        FPR = c(0, cumsum(y[o] == 0)[ends] / n0),
        TPR = c(0, cumsum(y[o] == 1)[ends] / n1),
        threshold = c(Inf, v[ends])
    )

    list(
        available = TRUE,
        auc = auc,
        curve = curve,
        reason = ""
    )
}

rs_d5_assess <- function(y, eta, ids) {

    rs_d5_require(
        length(y) == length(eta) &&
            length(y) == length(ids),
        "Assessment vectors must have common observation alignment."
    )

    good <- !is.na(y) & !is.na(eta)

    y <- y[good]
    eta <- eta[good]
    ids <- ids[good]

    p <- stats::plogis(eta)

    ll <- rs_d5_losses(y, eta, "log_loss")
    bs <- rs_d5_losses(y, eta, "brier")

    breaks <- seq(0, 1, length.out = 11L)

    bin <- findInterval(
        p, breaks,
        rightmost.closed = TRUE, all.inside = TRUE
    )

    reliability <- do.call(rbind, lapply(seq_len(10L), function(i) {

        keep <- bin == i

        data.frame(
            bin = i,
            lower = breaks[i],
            upper = breaks[i + 1L],
            n = sum(keep),
            events = sum(y[keep]),
            observed = if (any(keep)) mean(y[keep]) else NA_real_,
            predicted = if (any(keep)) mean(p[keep]) else NA_real_
        )
    }))

    calibration <- rs_d5_calibration(y, eta)
    roc <- rs_d5_roc(y, p)

    list(
        counts = rs_d5_counts(y),
        designated_n = length(good),
        excluded_n = sum(!good),
        log_loss = if (length(y)) mean(ll) else NA_real_,
        brier = if (length(y)) mean(bs) else NA_real_,
        prevalence = if (length(y)) mean(y) else NA_real_,
        mean_probability = if (length(y)) mean(p) else NA_real_,
        calibration_in_large_difference = if (length(y)) {
            mean(y) - mean(p)
        } else NA_real_,
        calibration = calibration,
        ROC = roc,
        reliability = reliability,
        reliability_definition = "Fixed deciles [lower,upper), last interval includes 1.",
        observations = data.frame(
            id = ids, outcome = y, link = eta,
            probability = p, log_loss = ll, brier = bs,
            stringsAsFactors = FALSE
        ),
        limitations = c(
            "Calibration bins are descriptive, not a formal test.",
            "Calibration-in-the-large difference is not a fitted intercept.",
            "Infinite exact boundary log losses are not clipped.",
            "AUC measures ranking, not calibration.",
            "Rare-event reliability remains sample-dependent."
        )
    )
}

# ============================================================
# D3 diagnostic integration
#
# Predictor diagnostics delegate to D3 with no binary
# outcomes supplied to Gaussian residual calculations.
# ============================================================

rs_shift <- function(
    source_x = NULL, target_x,
    source_y = NULL, target_y = NULL,
    source_model = NULL, source_summary = NULL,
    fit = NULL, source_ids = NULL, target_ids = NULL,
    source_assessment = NULL, target_assessment = NULL,
    source_role = c(
        "unspecified", "training", "independent_assessment"
    ),
    target_role = c(
        "unspecified", "independent_assessment"
    ),
    source_groups = NULL, target_groups = NULL,
    group_levels = NULL, min_group = 5L,
    quantiles = c(.05, .25, .5, .75, .95),
    domain = FALSE, domain_exchangeable = FALSE,
    plot_predictors = NULL,
    source_provenance = "User-supplied source information",
    target_provenance = "User-supplied target information"
) {

    binary <- any(vapply(
        list(source_x, source_model, fit),
        rs_d5_is_binary, logical(1L)
    ))

    if (!binary) {

        return(rs_d5_gaussian_shift(
            source_x, target_x, source_y, target_y,
            source_model, source_summary, fit,
            source_ids, target_ids,
            source_assessment, target_assessment,
            source_role, target_role,
            source_groups, target_groups,
            group_levels, min_group, quantiles,
            domain, domain_exchangeable,
            plot_predictors,
            source_provenance, target_provenance
        ))
    }

    source_role <- match.arg(source_role)
    target_role <- match.arg(target_role)

    if (inherits(source_x, "ridge_logistic_source")) {

        rs_d5_require(
            is.null(source_model),
            "Ambiguous binary source representations."
        )

        source_model <- source_x
        source_x <- NULL
    }

    if (!is.null(fit)) {

        rs_d5_require(
            inherits(fit, "ridge_logistic_fit") &&
                is.null(source_model) &&
                !is.null(target_ids),
            "Independent assessment of a binary fit requires explicit new target IDs."
        )

        source_model <- rs_d5_get_model(fit, "A")

        reference_available <- !is.null(source_model)

        # A missing retained candidate is not replaced by a
        # validation-selected or deployed candidate.
        #
        # The original source record may still supply predictor
        # definitions and original source observations. It is
        # used only for diagnostic design in this situation.

        if (!reference_available) {
            source_model <- fit$source_model
        }
    }

    rs_d5_require(
        inherits(source_model, "ridge_logistic_source") &&
            is.null(source_summary),
        "Use a binary source model; Gaussian sufficient summaries do not identify its predictive likelihood."
    )

    if (is.null(fit)) {
        reference_available <-
            !is.null(source_model$beta) ||
            identical(source_model$representation, "predictions")
    }

    reference_reason <- if (reference_available) {
        ""
    } else if (!is.null(fit)) {
        paste(
            "Retained Candidate A is unavailable;",
            "no updating candidate is substituted.",
            paste(
                fit$eligibility$reason[
                    fit$eligibility$candidate == "A"
                ],
                collapse = " "
            )
        )
    } else {
        "The explicitly supplied source has no fitted prediction function."
    }

    tx <- rs_d2_design(source_model, target_x)

    tid <- rs_d5_ids(tx, target_ids)

    ta <- rs_d3_index(
        target_assessment, nrow(tx), "binary assessment"
    )

    if (!is.null(fit) &&
        target_role == "independent_assessment") {

        rs_d5_require(
            !length(intersect(
                tid[ta], c(fit$target_ids, fit$source_ids)
            )),
            "Independent assessment overlaps information used for fitting or selection."
        )
    }

    sx <- NULL

    if (!is.null(source_x)) {

        sx <- rs_d2_design(source_model, source_x)

    } else if (!is.null(source_model$data)) {

        sx <- source_model$data$x

        if (is.null(source_y)) source_y <- source_model$data$y

        if (is.null(source_ids)) source_ids <- source_model$data$ids

        rs_d5_require(
            source_role != "independent_assessment",
            "Stored source training observations cannot be relabeled as independent assessment."
        )

        source_role <- "training"
    }

    sid <- if (is.null(sx)) {
        character()
    } else rs_d5_ids(sx, source_ids, "S")

    rs_d5_require(
        !length(intersect(sid, tid)),
        "Source and target diagnostic identities overlap."
    )

    if (!is.null(target_y)) {
        if (!is.null(names(target_y))) {
            rs_d5_require(
                identical(names(target_y), tid),
                "Target diagnostic response identities disagree."
            )
        }

        target_y <- rs_d5_binary(
            target_y, nrow(tx), pending = TRUE
        )
    }

    if (!is.null(source_y)) {

        rs_d5_require(
            !is.null(sx),
            "Source outcomes require corresponding source observations."
        )

        source_y <- rs_d5_binary(
            source_y, nrow(sx), pending = TRUE
        )
    }

    predictor_diagnostics <- rs_d5_gaussian_shift(
        source_x = sx,
        target_x = tx,
        source_ids = if (is.null(sx)) NULL else sid,
        target_ids = tid,
        source_role = source_role,
        target_role = target_role,
        source_groups = source_groups,
        target_groups = target_groups,
        group_levels = group_levels,
        min_group = min_group,
        quantiles = quantiles,
        domain = domain,
        domain_exchangeable = domain_exchangeable,
        plot_predictors = plot_predictors,
        source_provenance = source_provenance,
        target_provenance = target_provenance
    )

    link <- function(xx, id) {

        if (!reference_available) {
            return(rep(NA_real_, nrow(xx)))
        }

        if (source_model$representation == "predictions") {
            return(unname(source_model$predictions[id]))
        }

        if (is.null(source_model$beta)) {
            return(rep(NA_real_, nrow(xx)))
        }

        rs_d2_linear(xx, source_model$beta)
    }

    te <- link(tx, tid)

    se <- if (is.null(sx)) numeric() else link(sx, sid)

    sa <- if (is.null(sx)) integer() else rs_d3_index(
        source_assessment, nrow(sx), "binary source assessment"
    )

    if (!is.null(fit) &&
        source_role == "independent_assessment") {

        rs_d5_require(
            !length(intersect(
                sid[sa], c(fit$source_ids, fit$target_ids)
            )),
            "Source assessment overlaps fitting information."
        )
    }

    target_metrics <- if (
        reference_available &&
        !is.null(target_y) &&
        target_role == "independent_assessment"
    ) {
        rs_d5_assess(target_y[ta], te[ta], tid[ta])
    } else NULL

    source_metrics <- if (
        reference_available &&
        !is.null(source_y) &&
        source_role == "independent_assessment"
    ) {
        rs_d5_assess(source_y[sa], se[sa], sid[sa])
    } else NULL

    structure(
        list(
            family = "binomial",
            event = 1,
            predictors = predictor_diagnostics,
            source_link = se,
            target_link = te,
            source_probability = stats::plogis(se),
            target_probability = stats::plogis(te),
            source_counts = if (is.null(source_y)) {
                NULL
            } else rs_d5_counts(source_y),
            target_counts = if (is.null(target_y)) {
                NULL
            } else rs_d5_counts(target_y),
            source_role = source_role,
            target_role = target_role,
            source_assessment = source_metrics,
            target_assessment = target_metrics,
            candidate_assessment = if (
                !is.null(fit) &&
                !is.null(target_y) &&
                target_role == "independent_assessment"
            ) rs_d5_assessment_compare(
                fit, target_x, target_y, tid, ta
            ) else NULL,
            source_ids = sid,
            target_ids = tid,
            source_model = if (reference_available || is.null(fit)) {
                summary(source_model)
            } else NULL,
            reference = list(
                candidate = if (is.null(fit)) {
                    NA_character_
                } else "A",
                origin = if (is.null(fit)) {
                    "explicit_source_model"
                } else "retained_source_candidate",
                status = if (reference_available) {
                    "available"
                } else "unavailable",
                reason = reference_reason,
                provenance = if (reference_available) {
                    source_model$provenance
                } else NULL,
                declared_source_provenance =
                    source_model$provenance,
                source_prediction_n = sum(!is.na(se)),
                target_prediction_n = sum(!is.na(te))
            ),
            limitations = c(
                "Predictor diagnostics use the unchanged D3 implementation.",
                "Outcome prevalence is descriptive and does not identify label shift.",
                "Calibration deterioration does not identify a causal concept-shift mechanism.",
                "Labeled performance requires declared independent assessment."
            )
        ),
        class = "ridge_logistic_shift"
    )
}

summary.ridge_logistic_shift <- function(object, ...) {
    list(
        family = object$family,
        predictors = summary(object$predictors),
        reference = object$reference,
        source_model = object$source_model,
        source_counts = object$source_counts,
        target_counts = object$target_counts,
        source_role = object$source_role,
        target_role = object$target_role,
        source_assessment = object$source_assessment,
        target_assessment = object$target_assessment,
        candidate_assessment = object$candidate_assessment,
        limitations = object$limitations
    )
}

print.ridge_logistic_shift <- function(x, ...) {
    print(summary(x))
    invisible(x)
}

# ============================================================
# D4 integration: chronological binary maintenance
#
# D4's fixed-vintage assessment and conservative information
# restrictions are retained.
# ============================================================

rs_d5_state <- function(model, id, available,
                         seen = character(), parent = NA_character_,
                         candidate = "original") {
    list(
        model = model, id = id,
        available = available,
        seen = seen, parent = parent,
        candidate = candidate
    )
}

rs_d5_state_record <- function(state) {

    if (is.null(state)) return(NULL)

    list(
        id = state$id,
        parent = state$parent,
        candidate = state$candidate,
        available = state$available,
        information_used_ids = state$seen,
        source = summary(state$model)
    )
}

rs_d5_seq_predict <- function(state, x, ids, at, pa) {

    if (is.null(state)) return(rep(NA_real_, length(ids)))

    model <- state$model

    if (model$representation == "predictions") {

        z <- unname(model$predictions[ids])

        ready <- unname(pa[ids])

        z[is.na(ready) | ready > at] <- NA_real_

        return(z)
    }

    if (is.null(model$beta)) {
        return(rep(NA_real_, length(ids)))
    }

    rs_d5_link(model, x)
}

rs_d5_maintain <- function(
    source_model, target_x, target_y, metadata,
    schedule, source_date, source_meta,
    window, lookback, start,
    reference, rule, deployment, insufficient,
    lambda, cv_folds, diagnostic,
    prediction_available, uncertainty, seed, loss
) {

    rs_d2_lambda(lambda)

    rs_d5_require(
        length(lambda) >= 2L &&
            is.numeric(cv_folds) &&
            length(cv_folds) == 1L &&
            is.finite(cv_folds) && cv_folds >= 2L &&
            cv_folds == floor(cv_folds),
        "Invalid sequential tuning configuration."
    )

    rs_d4_scalar(seed, "seed", 0)

    rs_d5_require(
        seed == floor(seed) && seed <= .Machine$integer.max,
        "Invalid declared seed."
    )

    rs_d5_require(
        is.matrix(target_x) || is.data.frame(target_x),
        "Sequential target predictor rows are required."
    )

    n <- nrow(target_x)

    # Validate response representation, without accessing
    # pending outcome values in any fitting operation.
    rs_d5_require(
        is.numeric(target_y) &&
            is.null(dim(target_y)) &&
            length(target_y) == n,
        "Sequential binary outcomes must be a numeric vector aligned with metadata."
    )

    dates <- inherits(source_date, "Date")

    sd <- rs_d4_time(
        source_date, dates, "source availability"
    )

    m <- rs_d4_metadata(metadata, n, dates, "target")

    s <- rs_d4_schedule(
        schedule, dates, window, lookback, start
    )

    rs_d5_require(
        length(sd) == 1L && sd <= s$decision[1L],
        "Original source model must be available at first decision."
    )

    ids <- rs_d5_ids(target_x, m$id)

    if (!is.null(names(target_y))) {

        rs_d5_require(
            identical(names(target_y), ids),
            "Sequential outcome identities disagree."
        )
    }

    sm <- NULL

    if (!is.null(source_model$data)) {

        sm <- rs_d4_metadata(
            source_meta, nrow(source_model$data$x),
            dates, "source"
        )

        rs_d5_require(
            !length(intersect(sm$id, m$id)) &&
                all(sm$observation <= sd) &&
                all(sm$predictor_available <= sd) &&
                all(sm$response_available <= sd),
            "Future or overlapping source information."
        )

        source_model$data$ids <- sm$id

    } else {

        rs_d5_require(
            is.null(source_meta),
            "Source-row metadata require actual source observations."
        )
    }

    pa <- NULL

    if (source_model$representation == "predictions") {

        stored_ids <- names(source_model$predictions)

        rs_d5_require(
            !is.null(prediction_available) &&
                !anyDuplicated(names(prediction_available)) &&
                setequal(names(prediction_available), stored_ids) &&
                all(stored_ids %in% ids),
            "Prediction-only sources require exact prediction availability identities."
        )

        pa <- stats::setNames(
            rs_d4_time(
                prediction_available[stored_ids],
                dates, "prediction availability"
            ),
            stored_ids
        )

        rs_d5_require(
            all(pa >= sd) &&
                all(pa >= m$predictor_available[
                    match(stored_ids, m$id)
                ]),
            "Stored prediction availability precedes its information."
        )

    } else {

        rs_d5_require(
            is.null(prediction_available),
            "Prediction availability is specific to prediction-only sources."
        )
    }

    source_plan <- source_tuning <- NULL

    if (source_model$representation == "raw_data") {

        source_plan <- rs_d4_plan(sm, cv_folds)

        initial <- rs_d5_raw_fit(
            source_model, lambda, source_plan, loss
        )

        source_tuning <- initial$tuning
        source_model <- initial$model

        rs_d5_require(
            !is.null(source_model$beta),
            "No verified original chronological binary fit is available."
        )
    }

    original <- rs_d5_state(
        source_model, "original", sd,
        if (is.null(sm)) character() else sm$id
    )

    previous <- original
    previous_known <- integer()

    periods <- vector("list", nrow(s))
    states <- vector("list", nrow(s))
    indices <- vector("list", nrow(s))

    lineage <- list(
        original = rs_d5_state_record(original)
    )

    row_data <- function(i) {

        z <- target_x[i, , drop = FALSE]

        rownames(z) <- m$id[i]

        z
    }

    # Decision loop: assessment outcomes are not evaluated.
    for (i in seq_len(nrow(s))) {

        si <- s[i, , drop = FALSE]

        ref <- if (reference == "original") original else previous

        in_window <- rs_d4_window(m, si, window)

        known <- in_window[
            m$predictor_available[in_window] <= si$decision
        ]

        labeled <- known[
            m$response_available[known] <= si$decision
        ]

        assessment <- which(
            m$observation >= si$assessment_start &
                m$observation <= si$assessment_end
        )

        stopifnot(!length(intersect(known, assessment)))

        if (length(labeled)) {
            rs_d5_binary(target_y[labeled], length(labeled))
        }

        fit <- NULL
        selected <- NA_character_
        selected_state <- NULL
        ai <- vi <- integer()
        target_plan <- pooled_plan <- NULL
        status <- "insufficient_labeled_information"

        if (length(labeled)) {

            size <- rs_allocation_size(
                length(labeled), si$allocation
            )

            ai <- head(labeled, size)

            vi <- tail(labeled, length(labeled) - size)
        }

        if (length(ai) >= 5L && length(vi) >= 2L) {

            origin <- min(m$observation[vi])

            valid <- max(m$observation[ai]) < origin &&
                all(m$response_available[ai] < origin) &&
                all(m$predictor_available[ai] <= origin) &&
                all(m$predictor_available[vi] <= m$observation[vi]) &&
                ref$available <= origin &&
                !length(intersect(ref$seen, m$id[vi]))

            if (valid) {

                target_plan <- rs_d4_plan(
                    m[ai, , drop = FALSE], cv_folds
                )

                model <- ref$model

                if (model$representation == "predictions") {

                    z <- model$predictions

                    valid_ids <- names(pa)[pa <= si$decision]

                    # Retain full original representation for
                    # future prediction after fitting. Only
                    # currently available predictions are passed
                    # to candidate evaluation.
                    model$predictions <- z[
                        names(z) %in% valid_ids
                    ]
                }

                if (!is.null(model$data)) {

                    pooled_plan <- rs_d4_plan(
                        rbind(sm, m[ai, , drop = FALSE]),
                        cv_folds
                    )
                }

                cfg <- rs_validation(
                    source_meta = if (is.null(model$data)) {
                        list()
                    } else list(ids = sm$id),
                    target_meta = list(ids = m$id[labeled]),
                    target = if (is.null(target_plan)) {
                        list(disabled = TRUE)
                    } else list(plan = target_plan),
                    pooled = if (is.null(pooled_plan)) {
                        list(disabled = TRUE)
                    } else list(plan = pooled_plan)
                )

                fit <- rs_update(
                    model,
                    target_x = row_data(labeled),
                    target_y = stats::setNames(
                        target_y[labeled], m$id[labeled]
                    ),
                    allocation = si$allocation,
                    target_order = seq_along(labeled),
                    lambda = lambda,
                    validation = cfg,
                    loss = loss
                )

                stopifnot(
                    identical(fit$adaptation_ids, m$id[ai]),
                    identical(fit$validation_ids, m$id[vi])
                )

                selected <- fit$decisions[[rule]]$selected

                status <- if (is.na(selected)) {
                    "selection_unavailable"
                } else "available"

            } else {

                status <- "chronological_partition_unavailable"
            }
        }

        candidate_state <- function(candidate) {

            if (is.null(fit) || is.na(candidate)) return(NULL)

            model <- rs_d5_get_model(fit, candidate)

            if (is.null(model)) return(NULL)

            if (candidate == "A") return(ref)

            if (candidate == "B" &&
                ref$model$representation == "predictions") {

                model$predictions <- ref$model$predictions +
                    fit$offset_recalibration$delta
            }

            rs_d5_state(
                model,
                sprintf("P%04d-%s", i, candidate),
                si$deployment,
                unique(c(ref$seen, m$id[ai], m$id[vi])),
                parent = ref$id,
                candidate = candidate
            )
        }

        F <- if (is.null(fit)) NULL else candidate_state(
            fit$decisions$F$selected
        )

        G <- if (is.null(fit)) NULL else candidate_state(
            fit$decisions$G$selected
        )

        E <- candidate_state("E")

        selected_state <- if (rule == "F") F else G

        deployed <- NULL
        action <- "none"

        if (!is.null(selected_state)) {

            if (deployment == "selected") {

                deployed <- selected_state

                deployed$available <- si$deployment

                deployed$seen <- unique(c(
                    deployed$seen, m$id[ai], m$id[vi]
                ))

                action <- "selected"

            } else {

                deployed <- previous

                action <- "retain_previous"
            }

        } else if (insufficient == "carry") {

            deployed <- previous
            action <- "carry_forward"
        }

        for (s0 in list(F, G, E)) {

            if (!is.null(s0) &&
                !s0$id %in% names(lineage)) {

                lineage[[s0$id]] <- rs_d5_state_record(s0)
            }
        }

        if (!is.null(deployed)) {

            # Deployment events are retained separately
            # even when an existing model ID is retained.
            lineage[[paste0("deployment-", i)]] <-
                rs_d5_state_record(deployed)
        }

        diagnostic_result <- NULL

        if (diagnostic != "none" && length(known)) {

            reference_model <- original$model

            reference_x <- NULL
            reference_ids <- NULL
            usable <- TRUE

            if (diagnostic == "recent") {

                usable <- length(previous_known) > 0L

                if (usable) {

                    # Repeated rolling-window observations
                    # are not used twice as separate samples.
                    prior_only <- setdiff(previous_known, known)

                    usable <- length(prior_only) > 0L

                    if (usable) {
                        reference_x <- row_data(prior_only)
                        reference_ids <- m$id[prior_only]
                    }
                }
            }

            if (usable) {

                if (reference_model$representation == "predictions") {

                    valid_ids <- names(pa)[pa <= si$decision]

                    reference_model$predictions <-
                        reference_model$predictions[
                            names(reference_model$predictions) %in%
                                valid_ids
                        ]
                }

                yy <- rep(NA_real_, length(known))

                ready <- m$response_available[known] <= si$decision

                yy[ready] <- target_y[known[ready]]

                diagnostic_result <- rs_shift(
                    source_x = reference_x,
                    target_x = row_data(known),
                    target_y = yy,
                    source_model = reference_model,
                    source_ids = reference_ids,
                    target_ids = m$id[known],
                    target_role = "unspecified"
                )
            }
        }

        periods[[i]] <- list(
            period = si$period,
            decision = si$decision,
            reference_id = ref$id,
            reference_information = ref$seen,
            status = status,
            window_ids = m$id[in_window],
            available_predictor_ids = m$id[known],
            labeled_ids = m$id[labeled],
            pending_response_ids = m$id[setdiff(known, labeled)],
            adaptation_ids = m$id[ai],
            validation_ids = m$id[vi],
            assessment_ids = m$id[assessment],
            fit = fit,
            selected = selected,
            selected_F = if (is.null(fit)) {
                NA_character_
            } else fit$decisions$F$selected,
            selected_G = if (is.null(fit)) {
                NA_character_
            } else fit$decisions$G$selected,
            deployed_model_id = if (is.null(deployed)) {
                NA_character_
            } else deployed$id,
            deployment_action = action,
            deployed_information = if (is.null(deployed)) {
                character()
            } else deployed$seen,
            target_plan = target_plan,
            pooled_plan = pooled_plan,
            diagnostic = diagnostic_result
        )

        states[[i]] <- list(
            deployed = deployed,
            original = original,
            previous = previous,
            F = F, G = G, E = E
        )

        indices[[i]] <- assessment

        if (!is.null(deployed)) previous <- deployed

        previous_known <- known
    }

    names(periods) <- s$period

    # Retrospective fixed-vintage independent assessment.
    observations <- list()
    metrics <- list()
    performance <- list()

    for (i in seq_len(nrow(s))) {

        si <- s[i, , drop = FALSE]
        j <- indices[[i]]

        ptime <- pmax(
            m$observation[j], m$predictor_available[j]
        )

        ready <- m$response_available[j] <= si$assessment_date

        yy <- rep(NA_real_, length(j))

        if (any(ready)) {
            yy[ready] <- rs_d5_binary(
                target_y[j[ready]], sum(ready)
            )
        }

        for (strategy in names(states[[i]])) {

            state <- states[[i]][[strategy]]

            eta <- rep(NA_real_, length(j))

            valid <- if (is.null(state)) {
                rep(FALSE, length(j))
            } else {
                ptime <= si$assessment_date &
                    ptime >= state$available &
                    m$response_available[j] >= ptime &
                    !m$id[j] %in% state$seen
            }

            if (any(valid)) {

                eta[valid] <- rs_d5_seq_predict(
                    state,
                    row_data(j[valid]),
                    m$id[j[valid]],
                    ptime[valid], pa
                )
            }

            z <- rs_d5_assess(
                yy, eta, m$id[j]
            )

            key <- paste(si$period, strategy, sep = "::")

            metrics[[key]] <- z

            nobs <- nrow(z$observations)

            observations[[key]] <- data.frame(
                period = rep(si$period, nobs),
                strategy = rep(strategy, nobs),
                z$observations,
                stringsAsFactors = FALSE
            )

            performance[[key]] <- data.frame(
                period = si$period,
                strategy = strategy,
                designated_n = length(j),
                n = unname(z$counts["n"]),
                events = unname(z$counts["events"]),
                pending_n = sum(!ready),
                log_loss = z$log_loss,
                brier = z$brier,
                prevalence = z$prevalence,
                mean_probability = z$mean_probability,
                calibration_difference =
                    z$calibration_in_large_difference,
                calibration_intercept = z$calibration$intercept,
                calibration_slope = z$calibration$slope,
                AUC = z$ROC$auc,
                stringsAsFactors = FALSE
            )
        }
    }

    observations <- do.call(rbind, observations)
    performance <- do.call(rbind, performance)

    strategies <- c("deployed", "original", "previous", "F", "G", "E")

    cumulative <- do.call(rbind, lapply(strategies, function(strategy) {

        z <- observations[
            observations$strategy == strategy, , drop = FALSE
        ]

        p <- performance[
            performance$strategy == strategy &
                performance$n > 0, , drop = FALSE
        ]

        value <- function(v) if (length(v)) mean(v) else NA_real_

        data.frame(
            strategy = strategy,
            aggregation = c(
                "observation_occurrence_weighted",
                "equal_nonempty_period"
            ),
            n = nrow(z),
            unique_n = length(unique(z$id)),
            repeated_occurrences = nrow(z) - length(unique(z$id)),
            log_loss = c(value(z$log_loss), value(p$log_loss)),
            brier = c(value(z$brier), value(p$brier)),
            stringsAsFactors = FALSE
        )
    }))

    pairs <- list()
    comparisons <- list()

    for (period in s$period) {

        for (strategy in setdiff(strategies, "deployed")) {

            a <- observations[
                observations$period == period &
                    observations$strategy == "deployed",
                , drop = FALSE
            ]

            b <- observations[
                observations$period == period &
                    observations$strategy == strategy,
                , drop = FALSE
            ]

            common <- intersect(a$id, b$id)

            ai <- match(common, a$id)
            bi <- match(common, b$id)

            stopifnot(identical(a$outcome[ai], b$outcome[bi]))

            left <- a[[loss]][ai]
            right <- b[[loss]][bi]

            difference <- left - right

            # Inf-Inf has no defined paired difference.
            # Retain the common count and disclose unavailable
            # differences; do not silently remove these pairs.
            difference[is.nan(difference)] <- NA_real_

            key <- paste(period, strategy, sep = "::")

            pairs[[key]] <- data.frame(
                period = rep(period, length(common)),
                reference = rep(strategy, length(common)),
                id = common,
                deployed_loss = left,
                reference_loss = right,
                difference = difference,
                stringsAsFactors = FALSE
            )

            comparisons[[key]] <- data.frame(
                period = period,
                reference = strategy,
                common_n = length(common),
                undefined_n = sum(is.na(difference)),
                difference = if (length(common) &&
                                 !anyNA(difference)) {
                    mean(difference)
                } else NA_real_,
                inference = "unsupported_sequential_dependence",
                stringsAsFactors = FALSE
            )
        }
    }

    pairs <- do.call(rbind, pairs)
    comparisons <- do.call(rbind, comparisons)

    comparison_cumulative <- do.call(rbind, lapply(
        setdiff(strategies, "deployed"), function(strategy) {

            z <- pairs[pairs$reference == strategy, , drop = FALSE]

            q <- comparisons[
                comparisons$reference == strategy &
                    comparisons$common_n > 0, , drop = FALSE
            ]

            mean_valid <- function(v) {
                if (!length(v) || anyNA(v)) return(NA_real_)
                out <- mean(v)
                if (is.nan(out)) NA_real_ else out
            }

            data.frame(
                reference = strategy,
                common_occurrences = nrow(z),
                unique_n = length(unique(z$id)),
                undefined_n = sum(is.na(z$difference)),
                occurrence_weighted_difference =
                    mean_valid(z$difference),
                equal_period_difference =
                    mean_valid(q$difference),
                inference = "unsupported_sequential_dependence",
                stringsAsFactors = FALSE
            )
        }
    ))

    schedule_summary <- do.call(rbind, lapply(periods, function(p) {

        data.frame(
            period = p$period,
            decision = p$decision,
            reference_id = p$reference_id,
            status = p$status,
            labeled_n = length(p$labeled_ids),
            pending_n = length(p$pending_response_ids),
            adaptation_n = length(p$adaptation_ids),
            validation_n = length(p$validation_ids),
            selected = p$selected,
            selected_F = p$selected_F,
            selected_G = p$selected_G,
            deployed_model_id = p$deployed_model_id,
            deployment_action = p$deployment_action,
            stringsAsFactors = FALSE
        )
    }))

    repeats <- table(unlist(
        lapply(periods, function(p) p$assessment_ids),
        use.names = FALSE
    ))

    structure(
        list(
            family = "binomial", event = 1,
            loss = loss,
            source = summary(source_model),
            source_plan = source_plan,
            source_tuning = source_tuning,
            source_metadata = sm,
            metadata = m,
            schedule = s,
            schedule_summary = schedule_summary,
            configuration = list(
                window = window, lookback = lookback,
                start = start, reference = reference,
                rule = rule, deployment = deployment,
                insufficient = insufficient, lambda = lambda,
                diagnostic = diagnostic, declared_seed = seed,
                assessment_design = "fixed model vintage"
            ),
            periods = periods,
            models = lineage,
            assessment = observations,
            assessment_metrics = metrics,
            performance = performance,
            cumulative = cumulative,
            comparisons = list(
                pairs = pairs, period = comparisons,
                cumulative = comparison_cumulative
            ),
            repeated_assessment_ids = repeats[repeats > 1L],
            uncertainty = list(
                status = "unsupported_sequential_dependence",
                request = uncertainty
            ),
            limitations = c(
                "Source availability and metadata are caller declarations.",
                "Pending labels are never converted to non-events.",
                "Independent assessment uses fixed-vintage follow-up.",
                "Overlapping assessment occurrences are not independent.",
                "F/G/E comparisons are conditional on the realized maintenance history.",
                "No independent counterfactual policy propagation.",
                "No sequential confidence intervals.",
                "No automatic retraining trigger."
            )
        ),
        class = "ridge_logistic_maintenance"
    )
}

rs_maintain <- function(
    source_model,
    target_x, target_y, metadata,
    schedule, source_date, source_meta = NULL,
    window = c("fixed", "rolling", "expanding"),
    lookback = NULL, start = NULL,
    reference = c("original", "deployed"),
    rule = c("F", "G"),
    deployment = c("selected", "retain_previous"),
    insufficient = c("none", "carry"),
    lambda = 10^seq(-4, 2, length.out = 25L),
    cv_folds = 5L,
    diagnostic = c("none", "original", "recent"),
    prediction_available = NULL,
    uncertainty = NULL, seed = 2001L,
    loss = c("log_loss", "brier")
) {

    if (rs_en_active(source_model)) stop("Sequential maintenance for positive alpha is deferred.", call. = FALSE)

    if (!inherits(source_model, "ridge_logistic_source")) {

        return(rs_d5_gaussian_maintain(
            source_model, target_x, target_y, metadata,
            schedule, source_date, source_meta,
            window, lookback, start, reference, rule,
            deployment, insufficient, lambda, cv_folds,
            diagnostic, prediction_available, uncertainty,
            seed
        ))
    }

    rs_d5_maintain(
        source_model, target_x, target_y, metadata,
        schedule, source_date, source_meta,
        match.arg(window), lookback, start,
        match.arg(reference), match.arg(rule),
        match.arg(deployment), match.arg(insufficient),
        lambda, cv_folds, match.arg(diagnostic),
        prediction_available, uncertainty, seed,
        match.arg(loss)
    )
}

summary.ridge_logistic_maintenance <- function(object, ...) {

    list(
        family = object$family,
        loss = object$loss,
        configuration = object$configuration,
        schedule = object$schedule_summary,
        performance = object$performance,
        cumulative = object$cumulative,
        comparisons = object$comparisons$cumulative,
        stability = rs_stability(object),
        uncertainty = object$uncertainty,
        limitations = object$limitations
    )
}

print.ridge_logistic_maintenance <- function(x, ...) {
    print(summary(x))
    invisible(x)
}

# ============================================================
# Stability, risk, reporting and auditing
# ============================================================

rs_stability <- function(
    object, rule = c("F", "G"),
    near_tie = NULL, materiality = NULL,
    relative_materiality = NULL, comparisons = NULL
) {

    if (!rs_d5_is_binary(object)) {

        return(rs_d5_gaussian_stability(
            object, rule, near_tie, materiality,
            relative_materiality, comparisons
        ))
    }

    rs_d5_require(
        inherits(object, c(
            "ridge_logistic_fit", "ridge_logistic_profile",
            "ridge_logistic_maintenance"
        )) &&
            is.null(comparisons),
        "Binary stability supports fitted, allocation and maintenance records on one loss scale."
    )

    rs_d5_require(
        is.character(rule) && length(rule) > 0L &&
            !anyNA(rule) && !anyDuplicated(rule) &&
            all(rule %in% c("F", "G")),
        "Specify F, G or both."
    )

    near_tie <- rs_d1_threshold(near_tie, "near_tie")

    materiality <- rs_d1_threshold(
        materiality, "materiality"
    )

    relative_materiality <- rs_d1_threshold(
        relative_materiality, "relative_materiality"
    )

    if (inherits(object, "ridge_logistic_fit")) {

        fits <- list(object)
        labels <- as.character(object$allocation)

    } else if (inherits(object, "ridge_logistic_profile")) {

        fits <- object$fits
        labels <- as.character(object$allocations)

    } else {

        fits <- lapply(object$periods, function(z) z$fit)
        labels <- object$schedule$period
    }

    selected <- lapply(rule, function(r) {

        vapply(fits, function(z) {

            if (is.null(z)) NA_character_ else {
                z$decisions[[r]]$selected
            }

        }, character(1L))
    })

    names(selected) <- rule

    frequencies <- do.call(rbind, lapply(rule, function(r) {

        z <- selected[[r]]
        valid <- !is.na(z)

        counts <- table(factor(
            z[valid], levels = LETTERS[1:5]
        ))

        data.frame(
            rule = r, candidate = LETTERS[1:5],
            count = as.integer(counts),
            denominator = sum(valid),
            missing = sum(!valid),
            frequency = if (any(valid)) {
                as.numeric(counts) / sum(valid)
            } else rep(NA_real_, 5L)
        )
    }))

    transitions <- lapply(selected, function(z) {

        a <- head(z, -1L)
        b <- tail(z, -1L)

        valid <- !is.na(a) & !is.na(b)

        out <- rs_d1_transition(a[valid], b[valid])

        out$missing_adjacent_pairs <- sum(!valid)

        out
    })

    tables <- lapply(seq_along(fits), function(i) {

        f <- fits[[i]]

        if (is.null(f)) return(NULL)

        z <- f$decisions$F$validation_loss

        if (all(is.na(z))) return(NULL)

        q <- rs_d1_candidates(
            z, near_tie, materiality, relative_materiality
        )

        names(q)[names(q) == "validation_mse"] <-
            "validation_loss"

        data.frame(configuration = labels[i], q)
    })

    tables <- Filter(Negate(is.null), tables)

    structure(
        list(
            family = "binomial",
            loss = object$loss,
            selected = selected,
            candidate_availability = do.call(rbind, lapply(
                seq_along(fits), function(i) {
                    f <- fits[[i]]
                    if (is.null(f)) {
                        return(data.frame(
                            configuration = labels[i],
                            candidate = LETTERS[1:5],
                            available = NA,
                            status = "decision_unavailable",
                            reason = "No supported fit.",
                            validation_loss = NA_real_,
                            penalty = NA_real_,
                            penalty_origin = "not_applicable_unavailable"
                        ))
                    }
                    q <- f$eligibility
                    if (is.null(q$penalty_origin)) {
                        q$penalty_origin <- "not_recorded"
                    }
                    data.frame(
                        configuration = labels[i],
                        q
                    )
                }
            )),
            frequencies = frequencies,
            transitions = transitions,
            materiality = if (length(tables)) {
                do.call(rbind, tables)
            } else data.frame(),
            FG_agreement = if (all(c("F", "G") %in% rule)) {
                mapply(
                    rs_d1_agreement,
                    selected$F, selected$G,
                    USE.NAMES = FALSE
                )
            } else NULL,
            thresholds = list(
                near_tie = near_tie,
                materiality = materiality,
                relative_materiality = relative_materiality
            ),
            limitations = c(
                "Materiality uses the declared proper-loss scale.",
                "Missing selections are excluded from frequency denominators.",
                "Adjacent records are not independent replications.",
                "Cross-loss and cross-family comparisons are unsupported."
            )
        ),
        class = "ridge_logistic_stability"
    )
}

rs_target_risk <- function(fit, target_parameters) {

    if (rs_d5_is_binary(fit)) {

        return(list(
            family = "binomial",
            status = "unsupported",
            reason = paste(
                "Gaussian quadratic population risk and",
                "Gaussian oracle quantities do not identify",
                "expected Bernoulli log loss or Brier loss."
            )
        ))
    }

    rs_d5_gaussian_risk(fit, target_parameters)
}

rs_compare_risk <- function(
    decisions, allocations = c(0.5, 0.8),
    conf_level = 0.95, method = "normal",
    bootstrap_reps = 3999L, seed = NULL
) {

    if (rs_d5_is_binary(decisions) ||
        (is.data.frame(decisions) &&
         "family" %in% names(decisions) &&
         any(decisions$family == "binomial", na.rm = TRUE))) {

        return(list(
            family = "binomial",
            status = "unsupported",
            reason = paste(
                "Use common-observation empirical probability",
                "loss comparisons. Gaussian oracle and risk",
                "inference are not available for binary objects."
            )
        ))
    }

    rs_d5_gaussian_compare(
        decisions, allocations, conf_level,
        method, bootstrap_reps, seed
    )
}

rs_report <- function(
    fit = NULL, profile = NULL, comparison = NULL,
    digits = 5L, display = interactive(),
    plots = interactive(), stability = NULL
) {

    objects <- list(fit = fit, profile = profile,
                    comparison = comparison, stability = stability)

    binary <- vapply(objects, rs_d5_is_binary, logical(1L))

    if (!any(binary)) {

        return(rs_d5_gaussian_report(
            fit, profile, comparison, digits,
            display, plots, stability
        ))
    }

    present <- !vapply(objects, is.null, logical(1L))

    rs_d5_require(
        all(binary[present]),
        "Do not combine Gaussian and binary report objects."
    )

    scales <- unique(Filter(Negate(is.null), lapply(
        objects[present], function(z) z$loss
    )))

    rs_d5_require(
        length(scales) <= 1L,
        "Report objects must use a common binary loss."
    )

    # Match the established Gaussian reporting precision
    # range without changing statistical result objects.
    rs_d5_require(
        is.numeric(digits) &&
            length(digits) == 1L &&
            is.finite(digits) &&
            digits >= 1 && digits <= 12,
        "digits must be a finite numeric value between 1 and 12."
    )

    result <- lapply(objects[present], function(z) {
        if (inherits(z, "ridge_logistic_stability")) z else summary(z)
    })

    # Specialized Gaussian report branches already use
    # display to control optional console presentation.
    # Binary reports retain this specialized-object contract.
    #
    # Display precision is local to printing. Neither the
    # returned summaries nor audit objects are rounded.

    if (isTRUE(display)) {

        show <- function() {

            previous_options <- options(
                digits = as.integer(digits)
            )

            on.exit(options(previous_options), add = TRUE)

            print(
                result,
                digits = as.integer(digits)
            )
        }

        show()
    }

    if (plots) {

        if (!is.null(fit)) {
            graphics::plot(fit)
        } else if (!is.null(profile)) {
            graphics::plot(profile)
        }
    }

    invisible(c(list(family = "binomial"), result))
}

rs_audit <- function(
    fit = NULL, profile = NULL,
    comparison = NULL, seed = NULL, stability = NULL
) {

    objects <- list(fit = fit, profile = profile,
                    comparison = comparison, stability = stability)

    binary <- vapply(objects, rs_d5_is_binary, logical(1L))

    if (!any(binary)) {

        return(rs_d5_gaussian_audit(
            fit, profile, comparison, seed, stability
        ))
    }

    present <- !vapply(objects, is.null, logical(1L))

    rs_d5_require(
        all(binary[present]),
        "Do not combine Gaussian and binary audit objects."
    )

    scales <- unique(Filter(Negate(is.null), lapply(
        objects[present], function(z) z$loss
    )))

    rs_d5_require(
        length(scales) <= 1L,
        "Binary audit loss definitions differ."
    )

    list(
        metadata = list(
            package = "ridgeShift",
            package_version = as.character(
                getNamespaceVersion("ridgeShift")
            ),
            family = "binomial",
            event = 1,
            objective = rs_d5_objective_name(),
            declared_seed = seed,
            seed_verified = FALSE,
            randomness = "deterministic binary tuning and partitioning"
        ),
        objects = objects[present],
        limitations = "External model provenance remains caller-declared."
    )
}

# ============================================================
# Academic responsive probability-model graphics
# ============================================================

rs_d5_graphics <- function(draw) {

    old <- graphics::par(no.readonly = TRUE)

    on.exit({

        graphics::par(old)

        graphics::par(
            ps = old$ps,
            cex = old$cex,
            mex = old$mex
        )

        graphics::par(
            mar = old$mar, oma = old$oma,
            mgp = old$mgp, tcl = old$tcl
        )

    }, add = TRUE)

    dimensions <- grDevices::dev.size("in")

    graphics::par(
        mfrow = c(1, 1),
        oma = rep(0, 4),
        ps = if (min(dimensions) < 4) 9 else 10,
        cex = 1, mex = 1,
        family = "sans", las = 1, bty = "l",
        mgp = c(2, .5, 0), tcl = -.23,
        cex.axis = .82, cex.lab = .88,
        col = "#29384D", fg = "#29384D",
        col.axis = "#29384D", col.lab = "#29384D",
        xpd = FALSE
    )

    margins <- c(.70, .82, .73, .18)

    margins[c(1, 3)] <- margins[c(1, 3)] *
        min(1, .55 * dimensions[2] /
            sum(margins[c(1, 3)]))

    margins[c(2, 4)] <- margins[c(2, 4)] *
        min(1, .50 * dimensions[1] /
            sum(margins[c(2, 4)]))

    graphics::par(mai = margins)

    titles <- list()

    heading <- function(label, line = 1.75,
                        cex = 1, font = 2) {

        allowed <- .94 * graphics::par("fin")[1L]

        width <- graphics::strwidth(
            label, units = "inches", cex = cex, font = font
        )

        if (width > allowed) cex <- cex * allowed / width

        graphics::mtext(
            label, side = 3, line = line,
            cex = cex, font = font,
            at = mean(graphics::par("usr")[1:2])
        )

        titles[[length(titles) + 1L]] <<- c(
            width = graphics::strwidth(
                label, units = "inches",
                cex = cex, font = font
            ),
            available = allowed
        )
    }

    unavailable <- function(reason) {

        graphics::plot.new()

        graphics::plot.window(
            xlim = c(0, 1), ylim = c(0, 1)
        )

        heading("Diagnostic unavailable")

        graphics::text(
            .5, .5,
            paste(strwrap(
                reason,
                width = max(
                    14L,
                    floor(graphics::par("pin")[1L] * 10)
                )
            ), collapse = "\n"),
            cex = .83
        )

        list(available = FALSE, reason = reason)
    }

    result <- draw(
        heading, unavailable,
        "#365D88", "#B57643"
    )

    result$geometry <- list(
        device = dimensions,
        pin = graphics::par("pin"),
        usr = graphics::par("usr"),
        titles = titles
    )

    invisible(result)
}

rs_d5_range <- function(x, zero = FALSE) {

    x <- x[is.finite(x)]

    if (zero) x <- c(x, 0)

    if (!length(x)) return(c(0, 1))

    r <- range(x)

    if (diff(r) == 0) {
        d <- max(.01, abs(r[1L]) * .05)
        return(r + c(-d, d))
    }

    r + c(-.05, .05) * diff(r)
}

plot.ridge_logistic_fit <- function(
    x, type = c("validation", "materiality"), ...
) {

    type <- match.arg(type)

    rs_d5_graphics(function(heading, unavailable, blue, brown) {

        z <- x$decisions$F$validation_loss

        if (type == "materiality") z <- z["A"] - z

        if (!any(is.finite(z))) {
            return(unavailable("No finite comparable validation losses."))
        }

        graphics::plot(
            1:5, z,
            type = "n", xaxt = "n",
            xlim = c(.5, 5.5),
            ylim = rs_d5_range(z, TRUE),
            xlab = "Candidate",
            ylab = if (type == "validation") {
                if (x$loss == "log_loss") "Mean log loss" else "Brier score"
            } else "Retention minus candidate loss"
        )

        graphics::axis(1, 1:5, LETTERS[1:5])

        graphics::abline(h = 0, col = "#909AA6", lty = 2)

        good <- which(is.finite(z))

        graphics::segments(
            good, 0, good, z[good],
            col = blue, lwd = 2
        )

        graphics::points(
            good, z[good], pch = 16, col = blue
        )

        heading(if (type == "validation") {
            "Candidate validation loss"
        } else "Selection materiality")

        heading(
            paste(
                x$loss,
                "| Missing candidates are not scored"
            ),
            line = .35, font = 1, cex = .75
        )

        list(available = TRUE, type = type, data = z)
    })
}

plot.ridge_logistic_profile <- function(x, ...) {

    rs_d5_graphics(function(heading, unavailable, blue, brown) {

        z <- vapply(x$fits, function(f) {

            k <- f$decisions$F$selected

            if (is.na(k)) NA_real_ else {
                unname(f$decisions$F$validation_loss[k])
            }

        }, numeric(1L))

        if (!any(is.finite(z))) {
            return(unavailable("No finite selected allocation losses."))
        }

        o <- order(x$allocations)
        xr <- range(x$allocations[is.finite(x$allocations)])
        xp <- max(.02, .06 * diff(xr))
        xl <- xr + c(-xp, xp)
        yr <- range(z[is.finite(z)])
        # Keep a readable minimum scale even for near-constant losses.
        yp <- max(.05 * diff(yr), .01 * max(abs(yr)), .0025)
        yl <- c(max(0, yr[1L] - yp), yr[2L] + yp)
        ticks <- pretty(yl, n = 5L)
        ticks <- ticks[ticks >= yl[1L] & ticks <= yl[2L]]
        labels <- format(ticks, trim = TRUE, digits = 7L)
        margins <- graphics::par("mai")
        ylabel <- rs_m2_left_label_plan(labels, "Selected validation loss",
            margins[1L], margins[3L], axis_cex = .82, label_cex = .88)
        margins[2L] <- max(margins[2L], ylabel$margin)
        graphics::par(mai = margins, xaxs = "i", yaxs = "i")
        rs_m2_plot_space()
        graphics::plot(
            x$allocations[o], z[o],
            type = "b", pch = 16, col = blue,
            xlab = "Adaptation allocation", ylab = "", yaxt = "n",
            xlim = xl, ylim = yl, xaxs = "i", yaxs = "i"
        )
        graphics::axis(2, at = ticks, labels = labels, las = 1,
            cex.axis = rs_m2_axis_cex(ticks, labels, .82, side = 2))
        rs_m2_draw_left_label(ylabel)
        heading("Allocation sensitivity")
        subtitle <- paste(x$loss, "| F (separate splits)")
        subtitle_cex <- rs_m2_fit_text(subtitle, .75, graphics::par("pin")[1L] - .10,
            minimum = .60)
        heading(subtitle, line = .35, cex = subtitle_cex, font = 1)
        list(available = TRUE, data = z)
    })
}

plot.ridge_logistic_shift <- function(
    x,
    type = c(
        "probabilities", "calibration", "ROC",
        "observed_predicted", "location", "dispersion",
        "distribution", "correlation", "extrapolation"
    ),
    predictor = NULL, ...
) {

    type <- match.arg(type)

    if (type %in% c(
        "location", "dispersion", "distribution",
        "correlation", "extrapolation"
    )) {

        return(graphics::plot(
            x$predictors, type = type,
            predictor = predictor, ...
        ))
    }

    rs_d5_graphics(function(heading, unavailable, blue, brown) {

        if (type == "probabilities") {

            a <- x$source_probability
            b <- x$target_probability

            a <- a[is.finite(a)]
            b <- b[is.finite(b)]

            if (!length(a) || !length(b)) {
                return(unavailable(
                    "Both source and target probability samples are required."
                ))
            }

            graphics::plot(
                stats::ecdf(a),
                main = "", xlim = c(0, 1), ylim = c(0, 1),
                xlab = "Predicted event probability",
                ylab = "Empirical cumulative probability",
                col = blue, verticals = TRUE,
                do.points = FALSE, lwd = 1.5
            )

            graphics::lines(
                stats::ecdf(b),
                col = brown, lty = 2,
                verticals = TRUE, do.points = FALSE,
                lwd = 1.5
            )

            heading("Probability distributions")

            heading(
                "Solid: source | Dashed: target",
                line = .35, cex = .76, font = 1
            )

            return(list(
                available = TRUE, source = a, target = b
            ))
        }

        a <- x$target_assessment

        if (is.null(a) || !nrow(a$observations)) {
            return(unavailable("Independent labeled assessment is required."))
        }

        if (type == "ROC") {

            if (!isTRUE(a$ROC$available)) {
                return(unavailable(a$ROC$reason))
            }

            z <- a$ROC$curve

            graphics::plot(
                z$FPR, z$TPR,
                type = "l", col = blue, lwd = 1.5,
                xlim = c(0, 1), ylim = c(0, 1),
                xlab = "False-positive rate",
                ylab = "True-positive rate"
            )

            graphics::abline(0, 1, col = "#909AA6", lty = 2)

            heading("Receiver operating characteristic")

            heading(
                sprintf("AUC = %.3f", a$ROC$auc),
                line = .35, cex = .76, font = 1
            )

            return(list(available = TRUE, data = z))
        }

        if (type == "observed_predicted") {

            z <- c(a$prevalence, a$mean_probability)

            graphics::plot(
                1:2, z, pch = 16, col = c(blue, brown),
                xaxt = "n", xlim = c(.5, 2.5),
                ylim = c(0, 1),
                xlab = "", ylab = "Event probability"
            )

            graphics::axis(
                1, 1:2, c("Observed", "Predicted")
            )

            heading("Mean event probabilities")

            heading(
                paste("Independent observations:", nrow(a$observations)),
                line = .35, cex = .76, font = 1
            )

            return(list(available = TRUE, data = z))
        }

        z <- a$reliability
        z <- z[z$n > 0, , drop = FALSE]

        # Count annotations are separated from the plotted
        # observations. Their original bin identities,
        # interval boundaries and counts remain unchanged.

        bin_labels <- paste0(
            sprintf("[%.1f, %.1f", z$lower, z$upper),
            ifelse(z$upper == 1, "]", ")"),
            ": n=", format(z$n, scientific = FALSE, trim = TRUE)
        )

        dimensions <- grDevices::dev.size("in")

        entries_per_row <- if (dimensions[1L] < 5) {
            2L
        } else if (dimensions[1L] < 8) {
            3L
        } else {
            4L
        }

        groups <- split(
            seq_along(bin_labels),
            ceiling(seq_along(bin_labels) / entries_per_row)
        )

        count_rows <- vapply(
            groups,
            function(i) paste(
                bin_labels[i], collapse = "    |    "
            ),
            character(1L)
        )

        count_rows <- unname(count_rows)

        row_lines <- 3.65 +
            (seq_along(count_rows) - 1L) * .95

        line_inches <- graphics::par("csi") *
            graphics::par("mex")

        margins <- graphics::par("mai")

        margins[1L] <- max(
            margins[1L],
            (max(row_lines) + 1.05) * line_inches
        )

        graphics::par(mai = margins)

        # Preserve the original observed and predicted
        # probabilities and original relative point sizes.

        graphics::plot(
            z$predicted, z$observed,
            pch = 16, col = blue,
            cex = .75 + sqrt(z$n / max(z$n)),
            xlim = c(0, 1), ylim = c(0, 1),
            xlab = "Mean predicted probability",
            ylab = "Observed event proportion"
        )

        graphics::abline(
            0, 1, col = "#909AA6", lty = 2
        )

        heading("Reliability by probability bin")

        heading(
            "Fixed probability deciles; bin counts below",
            line = .35, cex = .75, font = 1
        )

        # Measure text using the active graphics device.
        # A shared count-label size preserves consistency.

        available_width <- .96 * graphics::par("pin")[1L]

        label_cex <- .85

        widths <- graphics::strwidth(
            count_rows,
            units = "inches",
            cex = label_cex
        )

        if (max(widths) > available_width) {

            label_cex <- label_cex *
                available_width / max(widths)
        }

        widths <- graphics::strwidth(
            count_rows,
            units = "inches",
            cex = label_cex
        )

        heights <- graphics::strheight(
            count_rows,
            units = "inches",
            cex = label_cex
        )

        for (i in seq_along(count_rows)) {

            graphics::mtext(
                count_rows[i],
                side = 1,
                line = row_lines[i],
                at = mean(graphics::par("usr")[1:2]),
                adj = .5,
                cex = label_cex,
                font = 1,
                col = "#29384D"
            )
        }

        # Retain measurable graphical layout information
        # without changing the numerical plot contract.

        layout <- data.frame(
            row = seq_along(count_rows),
            text = count_rows,
            line = row_lines,
            width_inches = widths,
            height_inches = heights,
            available_width_inches = available_width,
            bottom_margin_inches = margins[1L],
            line_inches = line_inches,
            cex = label_cex,
            stringsAsFactors = FALSE
        )

        list(
            available = TRUE,
            data = z,
            bin_counts = data.frame(
                bin = z$bin,
                lower = z$lower,
                upper = z$upper,
                n = z$n,
                label = bin_labels,
                stringsAsFactors = FALSE
            ),
            bin_count_layout = layout
        )
    })
}

plot.ridge_logistic_maintenance <- function(
    x, type = c("performance", "calibration", "selection"), ...
) {

    type <- match.arg(type)

    rs_d5_graphics(function(heading, unavailable, blue, brown) {

        q <- x$schedule_summary
        index <- seq_len(nrow(q))

        if (type == "selection") {

            z <- match(q$selected, LETTERS[1:5])

            graphics::plot(
                index, z,
                type = "n", yaxt = "n",
                ylim = c(.5, 5.5),
                xlim = c(.5, length(index) + .5),
                xlab = "Maintenance period",
                ylab = "Selected candidate"
            )

            graphics::axis(2, 1:5, LETTERS[1:5])

            graphics::points(index, z, pch = 16, col = blue)

            heading("Sequential selection")

            heading(
                "Missing decisions remain missing",
                line = .35, cex = .76, font = 1
            )

            return(list(available = TRUE, data = q$selected))
        }

        z <- x$performance[
            x$performance$strategy == "deployed",
            , drop = FALSE
        ]

        if (type == "performance") {

            v <- z[[x$loss]]

            v[!is.finite(v)] <- NA_real_

            if (!any(is.finite(v))) {
                return(unavailable("No finite scored assessment loss."))
            }

            graphics::plot(
                index, v,
                type = "b", pch = 16, col = blue,
                xlab = "Maintenance period",
                ylab = if (x$loss == "log_loss") {
                    "Assessment log loss"
                } else "Assessment Brier score",
                ylim = rs_d5_range(v, TRUE)
            )

            heading("Sequential independent assessment")

            heading(
                "Deployed model; nonfinite or missing losses shown as gaps",
                line = .35, cex = .72, font = 1
            )

            return(list(available = TRUE, data = z))
        }

        if (!any(is.finite(z$prevalence))) {
            return(unavailable("No mature independent binary outcomes."))
        }

        graphics::plot(
            index, z$prevalence,
            type = "b", pch = 16, col = blue,
            ylim = c(0, 1),
            xlab = "Maintenance period",
            ylab = "Event probability"
        )

        graphics::lines(
            index, z$mean_probability,
            type = "b", pch = 1,
            lty = 2, col = brown
        )

        heading("Sequential calibration summary")

        heading(
            "Filled: observed | Open: mean predicted",
            line = .35, cex = .75, font = 1
        )

        list(available = TRUE, data = z)
    })
}




rs_d5_assessment_compare <- function(fit, target_x,
                                      y, ids, indices) {

    x <- target_x[indices, , drop = FALSE]
    y <- y[indices]
    ids <- ids[indices]

    records <- list()
    metrics <- list()

    for (candidate in LETTERS[1:5]) {

        model <- rs_d5_get_model(fit, candidate)

        if (is.null(model)) next

        eta <- if (model$representation == "predictions") {
            unname(model$predictions[ids])
        } else {
            rs_d5_link(model, x)
        }

        z <- rs_d5_assess(y, eta, ids)

        metrics[[candidate]] <- z

        records[[candidate]] <- z$observations
    }

    pairs <- list()

    if (!is.null(records[["A"]])) {

        a <- records[["A"]]

        for (candidate in setdiff(names(records), "A")) {

            b <- records[[candidate]]

            id <- intersect(a$id, b$id)

            ai <- match(id, a$id)
            bi <- match(id, b$id)

            stopifnot(identical(a$outcome[ai], b$outcome[bi]))

            for (loss in c("log_loss", "brier")) {

                difference <- b[[loss]][bi] - a[[loss]][ai]

                difference[is.nan(difference)] <- NA_real_

                value <- if (
                    length(difference) && !anyNA(difference)
                ) mean(difference) else NA_real_

                if (is.nan(value)) value <- NA_real_

                pairs[[paste(candidate, loss, sep = "::")]] <-
                    data.frame(
                        candidate = candidate,
                        reference = "A",
                        loss = loss,
                        common_n = length(id),
                        undefined_n = sum(is.na(difference)),
                        mean_difference = value,
                        inference = "descriptive_only",
                        stringsAsFactors = FALSE
                    )
            }
        }
    }

    list(
        candidate_metrics = metrics,
        comparisons = if (length(pairs)) {
            do.call(rbind, pairs)
        } else data.frame(),
        alignment = "Common independent assessment identities",
        inference = "unsupported_without_declared_valid_dependence_design"
    )
}


