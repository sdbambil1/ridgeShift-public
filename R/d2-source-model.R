# D2 source-model interoperability
rs_d2_original_update <- rs_update
rs_d2_original_sensitivity <- rs_sensitivity
rs_d2_original_target_risk <- rs_target_risk
rs_d2_original_compare_risk <- rs_compare_risk
rs_d2_original_report <- rs_report
rs_d2_original_audit <- rs_audit

plot.ridge_d2_fit <-
function(x, ...) {
                        plot(rs_stability(x), ...)
                    }
plot.ridge_d2_profile <-
function(x, ...) {
                        plot(rs_stability(x), ...)
                    }
predict.ridge_d2_fit <-
function(
        object, newdata, rule = c("F", "G"), ...
                    ) {
                        
                        rule <- match.arg(rule)
                        
                        selected <- object$decisions[[rule]]$selected
                        
                        source <- object$d2$prediction_model
                        
                        x <- rs_d2_design(source, newdata)
                        
                        if (source$representation == "predictions" &&
                            selected %in% c("A", "B")) {
                            
                            ids <- rownames(x)
                            
                            rs_d2_ids(ids, nrow(x), "prediction-only IDs")
                            
                            original <- object$d2$prediction_only_design
                            
                            if (!all(ids %in% rownames(original)) ||
                                !identical(
                                    unname(x),
                                    unname(original[ids, , drop = FALSE])
                                )) {
                                rs_d2_stop("Prediction-only retention cannot predict arbitrary new rows.")
                            }
                            
                            result <- predict(source, ids = ids)
                            
                            if (selected == "B") {
                                result <- result + object$d2$recalibration_offset
                            }
                            
                            return(result)
                        }
                        
                        b <- object$coefficients[, selected]
                        
                        stopifnot(all(is.finite(b)))
                        
                        rs_d2_linear(x, b)
                    }
predict.ridge_source_model <-
function(
        object, newdata = NULL, ids = NULL, ...
                    ) {
                        
                        if (object$representation == "raw_data") {
                            rs_d2_stop("Fit raw-source information through rs_update().")
                        }
                        
                        if (object$representation == "predictions") {
                            
                            if (!is.null(newdata) || is.null(ids)) {
                                rs_d2_stop("Prediction-only sources require existing IDs.")
                            }
                            
                            rs_d2_ids(ids, length(ids), "prediction IDs")
                            
                            if (!all(ids %in% names(object$predictions))) {
                                rs_d2_stop("Unknown source prediction identity.")
                            }
                            
                            return(unname(object$predictions[ids]))
                        }
                        
                        stopifnot(is.null(ids))
                        
                        rs_d2_linear(
                            rs_d2_design(object, newdata), object$beta
                        )
                    }
print.ridge_d2_fit <-
function(x, ...) {
                        
                        result <- summary(x)
                        
                        cat("ridgeShift external-source update\n")
                        cat("Representation:", result$source$representation, "\n")
                        cat("Allocation:", result$allocation, "\n")
                        
                        print(result$candidates, row.names = FALSE)
                        
                        cat(
                            "F:", x$decisions$F$selected,
                            "| G:", x$decisions$G$selected, "\n"
                        )
                        
                        invisible(x)
                    }
print.ridge_d2_profile <-
function(x, ...) {
                        
                        cat("ridgeShift external-source allocation sensitivity\n")
                        print(x$decisions, row.names = FALSE)
                        print(x$candidates, row.names = FALSE)
                        
                        invisible(x)
                    }
print.ridge_source_model <-
function(x, ...) {
                        
                        cat("ridgeShift source model\n")
                        cat("Representation:", x$representation, "\n")
                        cat("Provenance:", x$provenance, "\n")
                        cat("Verification:", x$verification, "\n")
                        print(x$capabilities)
                        
                        invisible(x)
                    }
rs_audit <-
function(
        fit = NULL, profile = NULL, comparison = NULL,
        seed = NULL, stability = NULL
                    ) {
                        
                        ef <- inherits(fit, "ridge_d2_fit")
                        ep <- inherits(profile, "ridge_d2_profile")
                        
                        source <- list(
                            fit = rs_d2_record(fit),
                            profile = rs_d2_record(profile)
                        )
                        
                        if (!ef && !ep) {
                            
                            result <- rs_d2_original_audit(
                                fit, profile, comparison, seed, stability
                            )
                            
                            if (any(!vapply(source, is.null, logical(1L)))) {
                                attr(result, "ridgeShift_source_model") <- source
                            }
                            
                            return(result)
                        }
                        
                        if (!is.null(seed)) {
                            
                            stopifnot(
                                is.numeric(seed),
                                length(seed) == 1L,
                                is.finite(seed),
                                seed >= 0,
                                seed == floor(seed),
                                seed <= .Machine$integer.max
                            )
                        }
                        
                        if (!is.null(stability)) {
                            stopifnot(inherits(stability, "ridge_stability"))
                        }
                        
                        existing_fit <- if (ef) NULL else fit
                        existing_profile <- if (ep) NULL else profile
                        
                        existing <- NULL
                        
                        if (!is.null(existing_fit) ||
                            !is.null(existing_profile) ||
                            !is.null(comparison) ||
                            !is.null(stability)) {
                            
                            existing <- rs_d2_original_audit(
                                existing_fit, existing_profile,
                                comparison, seed, stability
                            )
                        }
                        
                        structure(
                            list(
                                metadata = list(
                                    package = "ridgeShift",
                                    package_version = as.character(
                                        getNamespaceVersion("ridgeShift")
                                    ),
                                    R_version = R.version.string,
                                    declared_seed = seed,
                                    seed_verified = FALSE
                                ),
                                existing = existing,
                                source_model = source,
                                limitations = c(
                                    "Source provenance may be externally declared.",
                                    "Prediction equivalence is not fitting-objective equivalence.",
                                    "Unavailable candidates have missing losses.",
                                    "Oracle risk uses the eligible fitted candidate set."
                                )
                            ),
                            class = "ridge_shift_audit"
                        )
                    }
rs_compare_risk <-
function(
        decisions, allocations = c(0.5, 0.8),
        conf_level = 0.95, method = "normal",
        bootstrap_reps = 3999L, seed = NULL
                    ) {
                        
                        if (is.data.frame(decisions) &&
                            "oracle_scope" %in% names(decisions)) {
                            
                            if (anyNA(decisions$oracle_scope) ||
                                length(unique(decisions$oracle_scope)) != 1L) {
                                rs_d2_stop("Incompatible candidate-set oracle scopes.")
                            }
                        }
                        
                        rs_d2_original_compare_risk(
                            decisions, allocations, conf_level,
                            method, bootstrap_reps, seed
                        )
                    }
rs_d2_design <-
function(object, newdata) {
                        
                        if (is.null(object$schema)) {
                            return(rs_d2_matrix(
                                newdata, object$predictors
                            ))
                        }
                        
                        if (is.matrix(newdata)) {
                            newdata <- as.data.frame(newdata)
                        }
                        
                        if (!is.data.frame(newdata) ||
                            anyDuplicated(names(newdata)) ||
                            !all(object$schema$required_variables %in%
                                 names(newdata))) {
                            rs_d2_stop("Missing or ambiguous raw lm predictors.")
                        }
                        
                        mf <- stats::model.frame(
                            object$schema$terms,
                            data = newdata,
                            na.action = stats::na.fail,
                            xlev = object$schema$xlevels
                        )
                        
                        x <- stats::model.matrix(
                            object$schema$terms,
                            data = mf,
                            contrasts.arg = object$schema$contrasts
                        )
                        
                        x <- x[, colnames(x) != "(Intercept)", drop = FALSE]
                        
                        stopifnot(nrow(x) == nrow(newdata))
                        
                        rs_d2_matrix(x, object$predictors)
                    }
rs_d2_fit <-
function(
        object, prepared, entry, lambda,
        source_path, path_failure,
        target_parameters, uncertainty, alpha = 0
                    ) {
                        if (alpha > 0 && !is.null(prepared$configuration) &&
                            prepared$configuration$partition_mode != "ordinary") {
                            mode <- prepared$configuration$partition_mode
                            plans <- Filter(Negate(is.null), list(entry$pooled_plan, entry$target_plan))
                            stopifnot(all(vapply(plans, function(z) identical(z$restriction, mode), logical(1L))))
                        }
                        
                        x <- prepared$x
                        y <- prepared$y
                        
                        ai <- entry$adaptation
                        vi <- entry$validation
                        
                        xa <- x[ai, , drop = FALSE]
                        ya <- y[ai]
                        xv <- x[vi, , drop = FALSE]
                        
                        candidates <- LETTERS[1:5]
                        
                        coefficients <- matrix(
                            NA_real_,
                            ncol(x) + 1L,
                            5L,
                            dimnames = list(
                                c("(Intercept)", colnames(x)), candidates
                            )
                        )
                        
                        predictions <- matrix(
                            NA_real_,
                            length(vi),
                            5L,
                            dimnames = list(NULL, candidates)
                        )
                        
                        penalties <- stats::setNames(
                            rep(NA_real_, 5L), candidates
                        )
                        
                        status <- stats::setNames(
                            rep("structurally_unavailable", 5L), candidates
                        )
                        
                        reasons <- stats::setNames(
                            rep("Required source information unavailable", 5L),
                            candidates
                        )
                        
                        tuning <- list(
                            source = NULL,
                            retuning_mse = NULL,
                            pooled = NULL,
                            target = NULL
                        )
                        
                        set_candidate <- function(
        name, b = NULL, pred = NULL, penalty = NA_real_
                        ) {
                            
                            if (!is.null(b)) {
                                
                                stopifnot(
                                    length(b) == nrow(coefficients),
                                    all(is.finite(b))
                                )
                                
                                pred <- rs_d2_linear(xv, b)
                                
                                coefficients[, name] <<- b
                            }
                            
                            rs_d2_vector(
                                pred, length(vi), "candidate predictions"
                            )
                            
                            stopifnot(all(is.finite((y[vi] - pred)^2)))
                            
                            predictions[, name] <<- pred
                            penalties[name] <<- penalty
                            status[name] <<- "available_fitted"
                            reasons[name] <<- ""
                        }
                        
                        failed <- function(name, e) {
                            
                            coefficients[, name] <<- NA_real_
                            predictions[, name] <<- NA_real_
                            penalties[name] <<- NA_real_
                            status[name] <<- "fitting_failure"
                            reasons[name] <<- conditionMessage(e)
                        }
                        
                        retained <- prepared$retained
                        
                        penalty <- if (is.null(object$selected_lambda)) {
                            NA_real_
                        } else object$selected_lambda
                        
                        # A: retain the existing source prediction function.
                        
                        set_candidate(
                            "A",
                            b = object$beta,
                            pred = retained[vi],
                            penalty = penalty
                        )
                        
                        # B: intercept recalibration using adaptation rows only.
                        
                        delta <- mean(ya - retained[ai])
                        
                        tryCatch({
                            
                            if (is.null(object$beta)) {
                                
                                set_candidate(
                                    "B", pred = retained[vi] + delta,
                                    penalty = penalty
                                )
                                
                            } else {
                                
                                b <- object$beta
                                b[1L] <- b[1L] + delta
                                
                                set_candidate("B", b = b, penalty = penalty)
                            }
                            
                        }, error = function(e) failed("B", e))
                        
                        # C: source ridge path, adaptation MSE selection.
                        
                        if (!is.null(source_path)) {
                            
                            tryCatch({
                                
                                score <- colMeans(
                                    (ya - cbind(1, xa) %*% source_path)^2
                                )
                                
                                stopifnot(all(is.finite(score)))
                                
                                j <- which.min(score)
                                
                                tuning$retuning_mse <- score
                                if (alpha > 0) tuning$retuning_path <- attr(source_path, "regularization_path")
                                
                                set_candidate(
                                    "C", b = source_path[, j],
                                    penalty = lambda[j]
                                )
                                
                            }, error = function(e) failed("C", e))
                            
                        } else if (!is.null(path_failure)) {
                            
                            status["C"] <- "fitting_failure"
                            reasons["C"] <- path_failure
                            
                        } else {
                            
                            reasons["C"] <- "Compatible complete source path unavailable"
                        }
                        
                        audit <- if (is.null(prepared$configuration)) {
                            "compact"
                        } else prepared$configuration$audit
                        
                        # D: pooled CV and pooled ridge refitting.
                        
                        if (!is.null(object$data)) {
                            
                            tryCatch({
                                
                                px <- rbind(object$data$x, xa)
                                py <- c(object$data$y, ya)
                                
                                cv <- rs_d2_tune(
                                    px, py, lambda, entry$pooled_plan, audit, alpha
                                )
                                
                                tuning$pooled <- cv
                                
                                j <- cv$index
                                
                                final_path <- rs_en_gaussian_path(px, py, lambda[j], alpha)
                                if (alpha > 0) tuning$pooled$final_fit <- attr(final_path, "regularization_path")
                                set_candidate(
                                    "D",
                                    b = drop(final_path),
                                    penalty = lambda[j]
                                )
                                
                            }, error = function(e) failed("D", e))
                            
                        } else {
                            
                            reasons["D"] <-
                                "Pooled CV requires source rows; aggregate statistics are insufficient"
                        }
                        
                        # E: target-only ridge.
                        
                        tryCatch({
                            
                            cv <- rs_d2_tune(
                                xa, ya, lambda, entry$target_plan, audit, alpha
                            )
                            
                            tuning$target <- cv
                            
                            j <- cv$index
                            
                            final_path <- rs_en_gaussian_path(xa, ya, lambda[j], alpha)
                            if (alpha > 0) tuning$target$final_fit <- attr(final_path, "regularization_path")
                            set_candidate(
                                "E",
                                b = drop(final_path),
                                penalty = lambda[j]
                            )
                            
                        }, error = function(e) failed("E", e))
                        
                        available <- status == "available_fitted"
                        
                        if (!available[["E"]]) {
                            rs_d2_stop(
                                "Target-only fitting failed: ", reasons[["E"]]
                            )
                        }
                        
                        losses <- (y[vi] - predictions)^2
                        
                        decisions <- rs_d2_select(losses, available)
                        
                        eligibility <- data.frame(
                            candidate = candidates,
                            available = unname(available),
                            status = unname(status),
                            reason = unname(reasons),
                            selected_F = candidates == decisions$F$selected,
                            selected_G = candidates == decisions$G$selected,
                            stringsAsFactors = FALSE
                        )
                        
                        compact_source <- object
                        compact_source$data <- NULL
                        compact_source$sufficient <- NULL
                        compact_source$path <- NULL
                        
                        result <- structure(
                            list(
                                allocation = entry$allocation,
                                adaptation = ai,
                                validation = vi,
                                coefficients = coefficients,
                                lambda = lambda,
                                selected_penalties = penalties,
                                tuning = tuning,
                                validation_predictions = predictions,
                                validation_losses = losses,
                                decisions = decisions,
                                risk = NULL,
                                d2 = list(
                                    schema = 1L,
                                    source = summary(object),
                                    eligibility = eligibility,
                                    prediction_model = compact_source,
                                    recalibration_offset = delta,
                                    prediction_only_design = if (
                                        object$representation == "predictions"
                                    ) x else NULL,
                                    adaptation_ids = prepared$metadata$ids[ai],
                                    validation_ids = prepared$metadata$ids[vi],
                                    outer_partition = entry$outer,
                                    target_plan = entry$target_plan,
                                    pooled_plan = entry$pooled_plan
                                )
                            ),
                            class = c("ridge_d2_fit", "ridge_shift")
                        )
                        
                        if (!is.null(target_parameters)) {
                            result$risk <- rs_d2_risk(result, target_parameters)
                        }
                        
                        result$d2$uncertainty <- rs_d2_uncertainty(
                            result, uncertainty,
                            prepared$metadata, nrow(x)
                        )
                        
                        result
                    }
rs_d2_ids <-
function(x, n, label) {
                        if (!is.character(x) ||
                            length(x) != n ||
                            anyNA(x) ||
                            any(!nzchar(trimws(x))) ||
                            anyDuplicated(x)) {
                            rs_d2_stop("Invalid or duplicated ", label, ".")
                        }
                        invisible(TRUE)
                    }
rs_d2_lambda <-
function(x) {
                        if (!is.numeric(x) ||
                            !is.null(dim(x)) ||
                            !length(x) ||
                            any(!is.finite(x) | x <= 0) ||
                            anyDuplicated(x)) {
                            rs_d2_stop("Invalid ridge penalty grid.")
                        }
                        invisible(TRUE)
                    }
rs_d2_linear <-
function(x, beta) {
                        result <- drop(beta[1L] + x %*% beta[-1L])
                        if (any(!is.finite(result))) {
                            rs_d2_stop("Nonfinite linear predictions.")
                        }
                        result
                    }
rs_d2_lm_schema <-
function(model) {
                        
                        if (!inherits(model, "lm") ||
                            inherits(model, "glm") ||
                            inherits(model, "mlm") ||
                            !is.null(model$weights) ||
                            !is.null(model$offset) ||
                            !is.null(model$na.action) ||
                            length(attr(model$terms, "offset"))) {
                            rs_d2_stop(
                                "Unsupported lm configuration: ",
                                paste(c(
                                    if (!inherits(model, "lm") ||
                                        inherits(model, "glm") ||
                                        inherits(model, "mlm"))
                                        "unsupported model or response representation",
                                    if (!is.null(model$weights))
                                        "observation weights are unsupported",
                                    if (!is.null(model$offset) ||
                                        length(attr(model$terms, "offset")))
                                        "offsets are unsupported",
                                    if (!is.null(model$na.action))
                                        "omitted observations are unsupported"
                                ), collapse = "; "),
                                "."
                            )
                        }
                        
                        b <- stats::coef(model)
                        
                        if (!is.numeric(b) ||
                            !is.null(dim(b)) ||
                            any(!is.finite(b)) ||
                            model$rank != length(b)) {
                            rs_d2_stop("Rank-deficient or aliased lm model.")
                        }
                        
                        terms <- stats::delete.response(model$terms)
                        
                        allowed <- c(
                            "list", "c", "I", "poly", "scale",
                            "log", "log1p", "sqrt", "exp", "abs",
                            "+", "-", "*", "/", "^", ":", "("
                        )
                        
                        original_environment <- environment(terms)
                        
                        verify <- function(expr) {
                            
                            if (!is.call(expr)) return(invisible(NULL))
                            
                            head <- expr[[1L]]
                            
                            if (!is.symbol(head) ||
                                !as.character(head) %in% allowed) {
                                rs_d2_stop("Unsupported lm transformation.")
                            }
                            
                            name <- as.character(head)
                            
                            f <- get(
                                name,
                                envir = original_environment,
                                mode = "function",
                                inherits = TRUE
                            )
                            
                            reference <- get(
                                name,
                                envir = asNamespace("stats"),
                                mode = "function",
                                inherits = TRUE
                            )
                            
                            if (!identical(f, reference)) {
                                rs_d2_stop("Masked transformation: ", name)
                            }
                            
                            if (length(expr) > 1L) {
                                for (i in seq.int(2L, length(expr))) {
                                    verify(expr[[i]])
                                }
                            }
                            
                            invisible(NULL)
                        }
                        
                        verify(attr(terms, "variables"))
                        verify(attr(terms, "predvars"))
                        
                        required_variables <- all.vars(
                            attr(terms, "variables")
                        )
                        
                        environment(terms) <- asNamespace("stats")
                        
                        levels <- model$xlevels
                        contrasts <- model$contrasts
                        
                        for (name in names(contrasts)) {
                            
                            lev <- levels[[name]]
                            z <- contrasts[[name]]
                            
                            if (is.null(lev)) {
                                rs_d2_stop("Unrecoverable contrast levels.")
                            }
                            
                            if (is.character(z) && length(z) == 1L) {
                                
                                if (!z %in% c(
                                    "contr.treatment", "contr.sum",
                                    "contr.helmert", "contr.SAS"
                                )) {
                                    rs_d2_stop("Unsupported named contrast.")
                                }
                                
                                z <- getExportedValue("stats", z)(lev)
                            }
                            
                            if (!is.matrix(z) ||
                                !is.numeric(z) ||
                                nrow(z) != length(lev) ||
                                any(!is.finite(z))) {
                                rs_d2_stop("Invalid contrast matrix.")
                            }
                            
                            if (is.null(rownames(z))) rownames(z) <- lev
                            
                            if (!identical(rownames(z), lev)) {
                                rs_d2_stop("Ambiguous contrast row identities.")
                            }
                            
                            contrasts[[name]] <- z
                        }
                        
                        list(
                            terms = terms,
                            required_variables = required_variables,
                            xlevels = levels,
                            contrasts = contrasts,
                            intercept = attr(terms, "intercept") == 1L
                        )
                    }
rs_d2_make_statistics <-
function(x, y) {
                        
                        xm <- colMeans(x)
                        ym <- mean(y)
                        xc <- sweep(x, 2L, xm, "-")
                        yc <- y - ym
                        
                        list(
                            n = nrow(x),
                            x_mean = xm,
                            y_mean = ym,
                            xx = crossprod(xc),
                            xy = stats::setNames(
                                drop(crossprod(xc, yc)),
                                colnames(x)
                            ),
                            yy = sum(yc^2)
                        )
                    }
rs_d2_matrix <-
function(x, predictors = NULL) {
                        
                        x <- rs_predictor_matrix(x, "Predictors")
                        
                        if (!is.matrix(x) ||
                            !is.numeric(x) ||
                            ncol(x) < 1L ||
                            any(!is.finite(x))) {
                            rs_d2_stop("Invalid finite numeric predictor matrix.")
                        }
                        
                        if (!is.null(predictors)) {
                            rs_d2_ids(colnames(x), ncol(x), "predictor names")
                            if (!setequal(colnames(x), predictors)) {
                                rs_d2_stop("Incompatible predictor identities.")
                            }
                            x <- x[, predictors, drop = FALSE]
                        }
                        
                        x
                    }
rs_d2_merge_statistics <-
function(a, b) {
                        
                        n <- a$n + b$n
                        w <- a$n * (b$n / n)
                        dx <- b$x_mean - a$x_mean
                        dy <- b$y_mean - a$y_mean
                        
                        list(
                            n = n,
                            x_mean = a$x_mean + b$n / n * dx,
                            y_mean = a$y_mean + b$n / n * dy,
                            xx = a$xx + b$xx + w * tcrossprod(dx),
                            xy = a$xy + b$xy + w * dx * dy,
                            yy = a$yy + b$yy + w * dy^2
                        )
                    }
rs_d2_near <-
function(x, y, tolerance = 1e-8) {
                        length(x) == length(y) &&
                            all(is.finite(x)) &&
                            all(is.finite(y)) &&
                            all(abs(as.numeric(x) - as.numeric(y)) <=
                                    tolerance * pmax(1, abs(x), abs(y)))
                    }
rs_d2_objective <-
function() {
                        "ridgeShift_mean_mse_l2_unpenalized_intercept"
                    }
rs_d2_prepare <-
function(
        object, target_x, target_y, allocations,
        target_order, lambda, validation
                    ) {
                        
                        x <- rs_d2_design(object, target_x)
                        n <- nrow(x)
                        
                        rs_d2_vector(target_y, n, "target responses")
                        rs_d2_lambda(lambda)
                        
                        stopifnot(
                            is.numeric(allocations),
                            is.null(dim(allocations)),
                            length(allocations) > 0L,
                            all(is.finite(allocations)),
                            all(allocations > 0 & allocations < 1),
                            !anyDuplicated(allocations)
                        )
                        
                        sizes <- rs_allocation_size(n, allocations)
                        
                        stopifnot(all(sizes >= 5L), all(n - sizes >= 2L))
                        
                        prediction_only <- object$representation == "predictions"
                        
                        if (prediction_only) {
                            
                            ids <- rownames(x)
                            
                            rs_d2_ids(ids, n, "target observation IDs")
                            
                            stopifnot(
                                setequal(ids, names(object$predictions)),
                                identical(names(target_y), ids)
                            )
                            
                            retained <- unname(object$predictions[ids])
                            
                        } else {
                            
                            ids <- paste0("T", seq_len(n))
                            retained <- rs_d2_linear(x, object$beta)
                        }
                        
                        cfg <- validation
                        sm <- registry <- order_stream <- NULL
                        
                        tm <- list(ids = ids)
                        
                        if (!is.null(cfg)) {
                            
                            stopifnot(inherits(cfg, "ridgeShift_validation"))
                            
                            do.call(rs_validation, unclass(cfg))
                            
                            if (!is.null(cfg$source)) {
                                rs_d2_stop("Fixed external retention does not use source CV.")
                            }
                            
                            if (is.null(object$data) &&
                                (!is.null(cfg$pooled) ||
                                 length(cfg$source_meta) ||
                                 cfg$partition_mode != "ordinary")) {
                                rs_d2_stop("Requested source-dependent validation requires source rows.")
                            }
                            
                            tm <- rs_q7_metadata(cfg$target_meta, n, "T")
                            
                            if (prediction_only) {
                                
                                if (!is.null(cfg$target_meta$ids)) {
                                    stopifnot(identical(tm$ids, ids))
                                }
                                
                                tm$ids <- ids
                            }
                            
                            if (!is.null(object$data)) {
                                
                                sm <- rs_q7_metadata(
                                    cfg$source_meta,
                                    nrow(object$data$x),
                                    "S"
                                )
                                
                                stopifnot(!length(intersect(sm$ids, tm$ids)))
                            }
                            
                            if (cfg$partition_mode == "chronological") {
                                rs_q7_temporal(sm)
                                rs_q7_temporal(tm)
                            }
                            
                            registry <- cfg$registry
                            
                            if (!is.null(registry)) {
                                
                                rs_q7_validate_registry(registry)
                                
                                mapped <- vapply(
                                    allocations,
                                    rs_q7_match,
                                    integer(1L),
                                    available = registry$allocations
                                )
                                
                                stopifnot(!anyDuplicated(mapped))
                                
                                order_stream <- registry$order
                            }
                            
                            if (cfg$audit == "full") {
                                stopifnot(length(lambda) >= 2L)
                            }
                        }
                        
                        original_order <- target_order
                        
                        if (is.null(target_order)) {
                            
                            if (!is.null(cfg) && !is.null(cfg$partitions)) {
                                
                                first <- rs_q7_record(
                                    cfg$partitions, allocations[1L]
                                )
                                
                                target_order <- c(
                                    first$adaptation, first$validation
                                )
                                
                            } else {
                                
                                if (!is.null(cfg) &&
                                    cfg$partition_mode != "ordinary") {
                                    rs_d2_stop("Explicit outer partition required.")
                                }
                                
                                target_order <- rs_q7_draw(n, order_stream)
                            }
                        }
                        
                        rs_m3_target_order(target_order, n)
                        
                        entries <- vector("list", length(allocations))
                        
                        for (i in seq_along(allocations)) {
                            
                            a <- allocations[i]
                            m <- sizes[i]
                            
                            ai <- target_order[seq_len(m)]
                            vi <- target_order[seq.int(m + 1L, n)]
                            
                            if (!is.null(cfg) && !is.null(cfg$partitions)) {
                                
                                z <- rs_q7_record(cfg$partitions, a)
                                
                                ai <- z$adaptation
                                vi <- z$validation
                                
                                if (!is.null(original_order)) {
                                    stopifnot(identical(
                                        as.integer(original_order),
                                        as.integer(c(ai, vi))
                                    ))
                                }
                            }
                            
                            rs_m3_target_order(c(ai, vi), n)
                            
                            stopifnot(length(ai) == m)
                            
                            ai <- as.integer(ai)
                            vi <- as.integer(vi)
                            
                            outer <- pooled <- target <- NULL
                            
                            if (!is.null(cfg)) {
                                
                                outer <- rs_q7_q4$outer_partition(
                                    source_ids = if (is.null(sm)) character() else sm$ids,
                                    target_ids = tm$ids,
                                    adaptation = ai,
                                    validation = vi,
                                    mode = cfg$partition_mode,
                                    source_groups = sm$groups,
                                    target_groups = tm$groups,
                                    source_time = sm$time,
                                    target_time = tm$time,
                                    source_label_available = sm$label_available,
                                    target_label_available = tm$label_available
                                )
                                
                                if (cfg$partition_mode == "chronological") {
                                    
                                    origin <- min(tm$time[vi])
                                    
                                    stopifnot(
                                        !any(sm$predictor_available > origin),
                                        !any(tm$predictor_available[ai] > origin)
                                    )
                                }
                                
                                am <- lapply(tm, function(z) z[ai])
                                
                                ps <- ts <- NULL
                                
                                if (!is.null(registry)) {
                                    
                                    ps <- registry$streams[[
                                        rs_q7_match(a, registry$allocations)
                                    ]]
                                    
                                    ts <- parallel::nextRNGSubStream(ps)
                                }
                                
                                if (!is.null(object$data)) {
                                    
                                    shared <- intersect(names(sm), names(am))
                                    
                                    pm <- stats::setNames(
                                        lapply(shared, function(k) c(sm[[k]], am[[k]])),
                                        shared
                                    )
                                    
                                    pooled <- rs_q7_plan(
                                        rs_q7_specification(cfg$pooled, a),
                                        pm,
                                        "pooled",
                                        function(n) rs_q7_draw(n, ps)
                                    )
                                }
                                
                                target <- rs_q7_plan(
                                    rs_q7_specification(cfg$target, a),
                                    am,
                                    "target",
                                    function(n) rs_q7_draw(n, ts)
                                )
                            }
                            
                            entries[[i]] <- list(
                                allocation = a,
                                adaptation = ai,
                                validation = vi,
                                outer = outer,
                                pooled_plan = pooled,
                                target_plan = target
                            )
                        }
                        
                        list(
                            x = x,
                            y = target_y,
                            retained = retained,
                            order = as.integer(target_order),
                            entries = entries,
                            metadata = tm,
                            configuration = cfg
                        )
                    }
rs_d2_record <-
function(x) {
                        
                        if (inherits(x, "ridge_d2_fit")) {
                            
                            return(list(
                                source = x$d2$source,
                                candidates = summary(x)$candidates,
                                decisions = x$decisions,
                                validation = x$d2[c(
                                    "adaptation_ids", "validation_ids",
                                    "outer_partition", "target_plan", "pooled_plan",
                                    "validation_configuration",
                                    "RNG_initial", "RNG_final"
                                )],
                                risk = x$risk,
                                uncertainty = x$d2$uncertainty
                            ))
                        }
                        
                        if (inherits(x, "ridge_d2_profile")) {
                            
                            return(list(
                                source = x$d2$source,
                                decisions = x$decisions,
                                candidates = x$candidates,
                                fits = lapply(x$fits, rs_d2_record)
                            ))
                        }
                        
                        attr(x, "ridgeShift_source_model", exact = TRUE)
                    }
rs_d2_risk <-
function(fit, target_parameters) {
                        
                        if (fit$d2$source$representation == "predictions") {
                            rs_d2_stop("Population risk is unsupported for prediction-only A/B.")
                        }
                        
                        available <- fit$d2$eligibility
                        
                        eligible <- available$candidate[available$available]
                        
                        b <- fit$coefficients[, eligible, drop = FALSE]
                        
                        stopifnot(all(is.finite(b)))
                        
                        selected <- vapply(
                            fit$decisions,
                            function(z) z$selected,
                            character(1L)
                        )
                        
                        result <- rs_exact_risk(
                            b, selected, target_parameters
                        )
                        
                        result$oracle_scope <- eligible
                        
                        result$risk_definition <-
                            "population linear-model mean squared prediction error"
                        
                        result
                    }
rs_d2_run <-
function(
        object, target_x, target_y, allocations,
        target_order, lambda, target_parameters,
        validation, uncertainty, sensitivity, alpha = 0
                    ) {
                        
                        initial_rng <- rs_q7_get_rng()
                        success <- FALSE
                        
                        on.exit({
                            if (!success) rs_q7_restore_rng(initial_rng)
                        }, add = TRUE)
                        
                        if (!sensitivity) stopifnot(length(allocations) == 1L)
                        
                        prepared <- rs_d2_prepare(
                            object, target_x, target_y, allocations,
                            target_order, lambda, validation
                        )
                        
                        path <- path_failure <- NULL
                        
                        compatible <- isTRUE(object$capabilities[["retune"]])
                        
                        if (compatible &&
                            is.null(object$data) &&
                            is.null(object$sufficient) &&
                            !all(lambda %in% object$path_lambda)) {
                            compatible <- FALSE
                        }
                        
                        if (compatible) {
                            
                            path <- tryCatch(
                                rs_source_path(object, lambda),
                                error = function(e) {
                                    path_failure <<- conditionMessage(e)
                                    NULL
                                }
                            )
                        }
                        
                        fits <- lapply(
                            prepared$entries,
                            function(entry) {
                                rs_d2_fit(
                                    object, prepared, entry, lambda,
                                    path, path_failure,
                                    target_parameters, uncertainty, alpha
                                )
                            }
                        )
                        
                        final_rng <- rs_q7_get_rng()
                        
                        fits <- lapply(fits, function(fit) {
                            
                            fit$d2$RNG_initial <- initial_rng
                            fit$d2$RNG_final <- final_rng
                            fit$d2$validation_configuration <- validation
                            
                            fit
                        })
                        
                        if (!sensitivity) {
                            success <- TRUE
                            return(fits[[1L]])
                        }
                        
                        decisions <- do.call(rbind, lapply(fits, function(fit) {
                            
                            result <- data.frame(
                                allocation = fit$allocation,
                                adaptation_n = length(fit$adaptation),
                                validation_n = length(fit$validation),
                                rule = c("F", "G"),
                                selected = unname(vapply(
                                    fit$decisions,
                                    function(z) z$selected,
                                    character(1L)
                                )),
                                stringsAsFactors = FALSE
                            )
                            
                            if (!is.null(fit$risk)) {
                                
                                result$selected_risk <- unname(fit$risk$selected_risk)
                                result$oracle_risk <- fit$risk$oracle_risk
                                result$selection_regret <- unname(fit$risk$selection_regret)
                                
                                result$risk_difference_vs_retention <-
                                    unname(fit$risk$risk_difference_vs_retention)
                                
                                result$oracle_scope <- paste(
                                    fit$risk$oracle_scope, collapse = ","
                                )
                            }
                            
                            result
                        }))
                        
                        candidates <- do.call(rbind, lapply(fits, function(fit) {
                            
                            result <- data.frame(
                                allocation = fit$allocation,
                                candidate = LETTERS[1:5],
                                penalty = unname(fit$selected_penalties),
                                validation_mse = unname(fit$decisions$F$validation_mse),
                                available = fit$d2$eligibility$available,
                                status = fit$d2$eligibility$status,
                                reason = fit$d2$eligibility$reason,
                                stringsAsFactors = FALSE
                            )
                            
                            if (!is.null(fit$risk)) {
                                result$target_risk <- unname(
                                    fit$risk$candidate_risk[LETTERS[1:5]]
                                )
                            }
                            
                            result
                        }))
                        
                        success <- TRUE
                        
                        structure(
                            list(
                                target_order = prepared$order,
                                decisions = decisions,
                                candidates = candidates,
                                fits = fits,
                                d2 = list(
                                    schema = 1L,
                                    source = summary(object),
                                    source_path_reused = !is.null(path),
                                    validation_configuration = validation,
                                    RNG_initial = initial_rng,
                                    RNG_final = final_rng
                                )
                            ),
                            class = c("ridge_d2_profile", "ridge_sensitivity")
                        )
                    }
rs_d2_select <-
function(losses, available) {
                        
                        candidates <- LETTERS[1:5]
                        
                        stopifnot(
                            is.matrix(losses),
                            is.numeric(losses),
                            identical(colnames(losses), candidates),
                            nrow(losses) >= 2L,
                            is.logical(available),
                            identical(names(available), candidates),
                            !anyNA(available)
                        )
                        
                        eligible <- candidates[available]
                        
                        if (!"A" %in% eligible) {
                            rs_d2_stop("Policy G requires valid retention.")
                        }
                        
                        observed <- losses[, eligible, drop = FALSE]
                        
                        stopifnot(
                            all(is.finite(observed)),
                            all(observed >= 0),
                            all(is.na(losses[, !available, drop = FALSE]))
                        )
                        
                        if (all(available)) {
                            return(list(
                                F = rs_select_candidate(losses, "minimum_mse"),
                                G = rs_select_candidate(losses, "conservative")
                            ))
                        }
                        
                        mse <- stats::setNames(rep(NA_real_, 5L), candidates)
                        mse[eligible] <- colMeans(observed)
                        
                        updates <- setdiff(eligible, "A")
                        
                        best <- NA_character_
                        mu <- se <- NA_real_
                        selected_G <- "A"
                        
                        if (length(updates)) {
                            
                            best <- updates[which.min(mse[updates])]
                            improvement <- losses[, "A"] - losses[, best]
                            
                            mu <- mean(improvement)
                            se <- stats::sd(improvement) / sqrt(nrow(losses))
                            
                            if (mu > se) selected_G <- best
                        }
                        
                        common <- list(
                            validation_mse = mse,
                            best_update = best,
                            mean_improvement = mu,
                            standard_error = se
                        )
                        
                        list(
                            F = c(list(
                                selected = eligible[which.min(mse[eligible])],
                                rule = "minimum_mse"
                            ), common),
                            G = c(list(
                                selected = selected_G,
                                rule = "conservative"
                            ), common)
                        )
                    }
rs_d2_statistics <-
function(s, predictors) {
                        
                        required <- c("n", "x_mean", "y_mean", "xx", "xy", "yy")
                        
                        if (!is.list(s) ||
                            !all(required %in% names(s))) {
                            rs_d2_stop("Incomplete source sufficient statistics.")
                        }
                        
                        p <- length(predictors)
                        
                        rs_d2_vector(s$n, 1L, "source sample size")
                        rs_d2_vector(s$x_mean, p, "source means")
                        rs_d2_vector(s$y_mean, 1L, "source outcome mean")
                        rs_d2_vector(s$xy, p, "source cross-products")
                        rs_d2_vector(s$yy, 1L, "source outcome sum of squares")
                        
                        stopifnot(
                            s$n >= 5L,
                            s$n == floor(s$n),
                            identical(names(s$x_mean), predictors),
                            identical(names(s$xy), predictors),
                            is.matrix(s$xx),
                            is.numeric(s$xx),
                            identical(dim(s$xx), c(p, p)),
                            identical(rownames(s$xx), predictors),
                            identical(colnames(s$xx), predictors),
                            all(is.finite(s$xx)),
                            s$yy >= 0
                        )
                        
                        joint <- rbind(
                            cbind(unname(s$xx), unname(s$xy)),
                            c(unname(s$xy), s$yy)
                        )
                        
                        rs_m2_covariance_certificate(joint, p + 1L)
                        
                        s
                    }
rs_d2_statistics_path <-
function(s, lambda, predictors) {
                        
                        rs_d2_lambda(lambda)
                        
                        p <- length(predictors)
                        
                        result <- matrix(
                            NA_real_,
                            p + 1L,
                            length(lambda),
                            dimnames = list(c("(Intercept)", predictors), NULL)
                        )
                        
                        G <- s$xx / s$n
                        h <- s$xy / s$n
                        
                        for (j in seq_along(lambda)) {
                            
                            H <- G + diag(lambda[j], p)
                            
                            if (any(!is.finite(H)) || rcond(H) < 1e-12) {
                                rs_d2_stop("Numerically unresolved statistics system.")
                            }
                            
                            R <- chol(H)
                            b <- backsolve(R, forwardsolve(t(R), h))
                            
                            residual <- drop(H %*% b) - h
                            
                            bound <- 1e-9 * max(
                                1, max(abs(h)), max(abs(H)) * sum(abs(b))
                            )
                            
                            if (any(!is.finite(b)) ||
                                max(abs(residual)) > bound) {
                                rs_d2_stop("Statistics solution residual check failed.")
                            }
                            
                            result[, j] <- c(
                                s$y_mean - sum(s$x_mean * b), b
                            )
                        }
                        
                        stopifnot(all(is.finite(result)))
                        result
                    }
rs_d2_stop <-
function(...) {
                        stop(..., call. = FALSE)
                    }
rs_d2_tune <-
function(x, y, lambda, plan, audit, alpha = 0) {
                        if (alpha > 0) {
                            stopifnot(!is.null(plan))
                            return(rs_en_gaussian_tune(x, y, lambda, plan$plan, audit, alpha))
                        }
                        
                        if (is.null(plan)) {
                            return(rs_cv_penalty(x, y, lambda))
                        }
                        
                        if (audit == "full") {
                            rs_q7_q4$tune_plan(x, y, lambda, plan$plan)
                        } else {
                            rs_q7_q6$compact_tuning(x, y, lambda, plan$plan)
                        }
                    }
rs_d2_uncertainty <-
function(fit, cfg, meta, n) {
                        
                        if (is.null(cfg)) return(NULL)
                        
                        stopifnot(inherits(cfg, "ridgeShift_uncertainty"))
                        
                        do.call(rs_uncertainty, unclass(cfg))
                        
                        e <- fit$d2$eligibility
                        updates <- e$candidate[e$available & e$candidate != "A"]
                        
                        if (!length(updates)) {
                            return(list(
                                status = "unsupported",
                                reason = "No eligible updating alternative."
                            ))
                        }
                        
                        d <- sweep(
                            -fit$validation_losses[, updates, drop = FALSE],
                            1L,
                            fit$validation_losses[, "A"],
                            "+"
                        )
                        
                        time <- groups <- details <- NULL
                        
                        if (cfg$method == "iid") {
                            
                            V <- rs_q7_q5$iid_covariance(d)
                            
                        } else if (cfg$method == "hac") {
                            
                            time <- if (is.null(cfg$time)) meta$time else cfg$time
                            
                            stopifnot(length(time) == n)
                            
                            time <- time[fit$validation]
                            
                            details <- rs_q7_q5$hac_covariance(
                                d, cfg$lag, time
                            )
                            
                            V <- details$covariance
                            
                        } else {
                            
                            groups <- if (is.null(cfg$groups)) {
                                meta$groups
                            } else cfg$groups
                            
                            stopifnot(length(groups) == n)
                            
                            groups <- groups[fit$validation]
                            
                            details <- rs_q7_q5$cluster_covariance(d, groups)
                            
                            V <- details$covariance
                        }
                        
                        stopifnot(
                            all(is.finite(V)),
                            all(diag(V) >= 0)
                        )
                        
                        dimnames(V) <- list(updates, updates)
                        
                        mu <- colMeans(d)
                        se <- stats::setNames(sqrt(diag(V)), updates)
                        
                        experimental <- NULL
                        
                        if (isTRUE(cfg$experimental_G)) {
                            
                            best <- fit$decisions$G$best_update
                            
                            experimental <- list(
                                selected = if (mu[[best]] > se[[best]]) best else "A",
                                best_update = best,
                                mean_improvement = mu[[best]],
                                standard_error = se[[best]],
                                experimental = TRUE,
                                formal_hypothesis_test = FALSE
                            )
                        }
                        
                        list(
                            status = "supported",
                            method = cfg$method,
                            eligible_updates = updates,
                            mean_improvement = mu,
                            covariance = V,
                            standard_errors = se,
                            lag = cfg$lag,
                            time = time,
                            groups = groups,
                            details = details,
                            default_G = fit$decisions$G,
                            experimental_G = experimental,
                            limitations = c(
                                "Conditional on fitted candidates.",
                                "Does not correct selection-induced optimism."
                            )
                        )
                    }
rs_d2_vector <-
function(x, n, label) {
                        if (!is.numeric(x) ||
                            !is.null(dim(x)) ||
                            length(x) != n ||
                            any(!is.finite(x))) {
                            rs_d2_stop("Invalid ", label, ".")
                        }
                        invisible(TRUE)
                    }
rs_report <-
function(
        fit = NULL, profile = NULL, comparison = NULL,
        digits = 5L, display = interactive(),
        plots = interactive(), stability = NULL
                    ) {
                        
                        ef <- inherits(fit, "ridge_d2_fit")
                        ep <- inherits(profile, "ridge_d2_profile")
                        
                        source <- list(
                            fit = rs_d2_record(fit),
                            profile = rs_d2_record(profile)
                        )
                        
                        if (!ef && !ep) {
                            
                            result <- rs_d2_original_report(
                                fit, profile, comparison,
                                digits, display, plots, stability
                            )
                            
                            if (any(!vapply(source, is.null, logical(1L)))) {
                                attr(result, "ridgeShift_source_model") <- source
                            }
                            
                            return(invisible(result))
                        }
                        
                        if (!is.null(stability)) {
                            stopifnot(inherits(stability, "ridge_stability"))
                        }
                        
                        existing_fit <- if (ef) NULL else fit
                        existing_profile <- if (ep) NULL else profile
                        
                        existing <- NULL
                        
                        if (!is.null(existing_fit) ||
                            !is.null(existing_profile) ||
                            !is.null(comparison)) {
                            
                            existing <- rs_d2_original_report(
                                existing_fit, existing_profile,
                                comparison, digits, display, plots, NULL
                            )
                        }
                        
                        if (isTRUE(display)) {
                            if (ef) print(fit)
                            if (ep) print(profile)
                            if (!is.null(stability)) print(stability)
                        }
                        
                        if (isTRUE(plots)) {
                            if (ef) plot(fit)
                            if (ep) plot(profile)
                        }
                        
                        invisible(list(
                            existing = existing,
                            source_model = source,
                            stability = stability
                        ))
                    }
rs_sensitivity <-
function(
        source_x, source_y = NULL, target_x, target_y,
        allocations = c(0.5, 0.8),
        target_order = NULL,
        lambda = 10^seq(-4, 2, length.out = 25L),
        target_parameters = NULL,
        validation = NULL, uncertainty = NULL
                    ) {
                        
                        if (!inherits(source_x, "ridge_source_model")) {
                            
                            return(rs_d2_original_sensitivity(
                                source_x, source_y, target_x, target_y,
                                allocations, target_order, lambda,
                                target_parameters, validation, uncertainty
                            ))
                        }
                        
                        stopifnot(is.null(source_y))
                        
                        object <- source_x
                        
                        if (object$representation == "raw_data") {
                            
                            result <- rs_d2_original_sensitivity(
                                object$data$x, object$data$y,
                                target_x, target_y, allocations,
                                target_order, lambda, target_parameters,
                                validation, uncertainty
                            )
                            
                            attr(result, "ridgeShift_source_model") <- summary(object)
                            
                            result$fits <- lapply(result$fits, function(fit) {
                                attr(fit, "ridgeShift_source_model") <- summary(object)
                                fit
                            })
                            
                            return(result)
                        }
                        
                        rs_d2_run(
                            object, target_x, target_y, allocations,
                            target_order, lambda, target_parameters,
                            validation, uncertainty, TRUE
                        )
                    }
rs_source_model <-
function(
        model = NULL,
        coefficients = NULL,
        intercept = 0,
        predictors = NULL,
        center = NULL,
        scale = NULL,
        source_x = NULL,
        source_y = NULL,
        predictions = NULL,
        path = NULL,
        path_lambda = NULL,
        path_objective = NULL,
        sufficient = NULL,
        lambda = NULL,
        verification_data = NULL,
        provenance = "User-supplied source model"
                    ) {
                        
                        stopifnot(
                            is.character(provenance),
                            length(provenance) == 1L,
                            !is.na(provenance),
                            nzchar(provenance)
                        )
                        
                        kinds <- c(
                            !is.null(model),
                            !is.null(coefficients),
                            !is.null(predictions)
                        )
                        
                        if (sum(kinds) > 1L) {
                            rs_d2_stop("Ambiguous source-model representation.")
                        }
                        
                        if (xor(is.null(source_x), is.null(source_y))) {
                            rs_d2_stop("Source predictors and responses must be paired.")
                        }
                        
                        has_data <- !is.null(source_x)
                        schema <- beta <- NULL
                        verification <- "externally_declared"
                        
                        fitting <- list(
                            family = "gaussian",
                            objective = "not established",
                            ridge_objective_equivalence = FALSE
                        )
                        
                        if (!any(kinds)) {
                            
                            if (!has_data ||
                                !is.null(path) ||
                                !is.null(sufficient) ||
                                !is.null(center) ||
                                !is.null(scale) ||
                                !is.null(lambda) ||
                                !is.null(path_lambda) ||
                                !is.null(path_objective) ||
                                !is.null(verification_data)) {
                                rs_d2_stop("Invalid raw-source representation.")
                            }
                            
                            x <- rs_d2_matrix(source_x)
                            
                            rs_d2_vector(source_y, nrow(x), "source responses")
                            stopifnot(nrow(x) >= 5L)
                            
                            return(structure(
                                list(
                                    representation = "raw_data",
                                    family = "gaussian",
                                    predictors = colnames(x),
                                    data = list(x = x, y = source_y),
                                    provenance = provenance,
                                    verification = "input_validated",
                                    information = list(source_rows = "available"),
                                    fitting = list(
                                        objective = rs_d2_objective(),
                                        selection = "existing source-domain CV"
                                    ),
                                    capabilities = c(
                                        retain = TRUE,
                                        recalibrate = TRUE,
                                        retune = TRUE,
                                        pooled_cv = TRUE,
                                        target_only = TRUE,
                                        fixed_penalty_pool = TRUE
                                    )
                                ),
                                class = "ridge_source_model"
                            ))
                        }
                        
                        if (!is.null(model)) {
                            
                            if (!is.null(center) || !is.null(scale)) {
                                rs_d2_stop("External model already defines transformations.")
                            }
                            
                            if (inherits(model, "lm") &&
                                !inherits(model, "glm")) {
                                
                                if (!is.null(lambda)) {
                                    rs_d2_stop("A penalty is not an lm parameter.")
                                }
                                
                                schema <- rs_d2_lm_schema(model)
                                
                                original <- stats::coef(model)
                                
                                predictors <- setdiff(
                                    names(original), "(Intercept)"
                                )
                                
                                coefficients <- original[predictors]
                                
                                intercept <- if ("(Intercept)" %in% names(original)) {
                                    unname(original["(Intercept)"])
                                } else 0
                                
                                representation <- "lm"
                                
                                fitting <- list(
                                    family = "gaussian",
                                    objective = "unweighted least squares",
                                    original_intercept = schema$intercept,
                                    ridge_objective_equivalence = FALSE
                                )
                                
                                if (is.null(verification_data)) {
                                    verification_data <- model$model
                                }
                                
                                if (is.null(verification_data)) {
                                    rs_d2_stop("Supply raw verification_data for lm.")
                                }
                                
                            } else if (inherits(model, "glmnet") &&
                                       inherits(model, "elnet")) {
                                
                                if (!requireNamespace("glmnet", quietly = TRUE)) {
                                    rs_d2_stop("glmnet is required for this adapter.")
                                }
                                
                                alpha <- model$call$alpha
                                
                                if (!is.numeric(alpha) ||
                                    length(alpha) != 1L ||
                                    !is.finite(alpha) ||
                                    alpha != 0 ||
                                    isTRUE(model$offset) ||
                                    !is.null(model$call$offset)) {
                                    rs_d2_stop("Only explicitly identified Gaussian ridge is supported.")
                                }
                                
                                rs_d2_vector(lambda, 1L, "selected glmnet penalty")
                                
                                stopifnot(lambda > 0, lambda %in% model$lambda)
                                
                                z <- as.matrix(stats::coef(model, s = lambda))
                                
                                stopifnot(
                                    ncol(z) == 1L,
                                    rownames(z)[1L] == "(Intercept)",
                                    all(is.finite(z))
                                )
                                
                                predictors <- rownames(z)[-1L]
                                coefficients <- stats::setNames(
                                    z[-1L, 1L], predictors
                                )
                                
                                intercept <- z[1L, 1L]
                                
                                standardize <- model$call$standardize
                                if (is.null(standardize)) standardize <- TRUE
                                
                                use_intercept <- model$call$intercept
                                if (is.null(use_intercept)) use_intercept <- TRUE
                                
                                stopifnot(
                                    is.logical(standardize),
                                    length(standardize) == 1L,
                                    !is.na(standardize),
                                    is.logical(use_intercept),
                                    length(use_intercept) == 1L,
                                    !is.na(use_intercept)
                                )
                                
                                factors <- model$call$penalty.factor
                                
                                if (is.null(factors)) {
                                    factors <- rep(1, length(predictors))
                                } else if (
                                    is.call(factors) &&
                                    identical(factors[[1L]], as.name("c"))
                                ) {
                                    
                                    pieces <- as.list(factors)[-1L]
                                    
                                    stopifnot(all(vapply(
                                        pieces,
                                        function(x) {
                                            is.numeric(x) &&
                                                length(x) == 1L &&
                                                is.finite(x)
                                        },
                                        logical(1L)
                                    )))
                                    
                                    factors <- unlist(pieces, use.names = FALSE)
                                }
                                
                                rs_d2_vector(
                                    factors, length(predictors), "penalty factors"
                                )
                                
                                stopifnot(all(factors >= 0), sum(factors) > 0)
                                
                                representation <- "glmnet_ridge"
                                
                                fitting <- list(
                                    family = "gaussian",
                                    alpha = 0,
                                    selected_lambda = lambda,
                                    standardize = standardize,
                                    original_intercept = use_intercept,
                                    penalty_factors = factors,
                                    penalty_normalization =
                                        "glmnet internal penalty-factor normalization",
                                    weight_call = if (is.null(model$call$weights)) {
                                        NULL
                                    } else deparse(model$call$weights),
                                    objective = "external glmnet ridge objective",
                                    ridge_objective_equivalence = FALSE
                                )
                                
                                if (is.null(verification_data)) {
                                    
                                    p <- length(predictors)
                                    
                                    verification_data <- rbind(
                                        rep(0, p), diag(p), -diag(p)
                                    )
                                    
                                    colnames(verification_data) <- predictors
                                }
                                
                            } else {
                                rs_d2_stop("Unsupported external model class.")
                            }
                            
                        } else if (!is.null(coefficients)) {
                            
                            representation <- "coefficients"
                            
                            if (is.null(predictors)) {
                                predictors <- names(coefficients)
                            }
                            
                        } else {
                            
                            representation <- "predictions"
                            
                            if (has_data ||
                                !is.null(sufficient) ||
                                !is.null(path) ||
                                !is.null(path_lambda) ||
                                !is.null(path_objective) ||
                                !is.null(lambda) ||
                                !is.null(center) ||
                                !is.null(scale) ||
                                !is.null(verification_data)) {
                                rs_d2_stop("Invalid prediction-only configuration.")
                            }
                            
                            rs_d2_vector(
                                predictions, length(predictions), "source predictions"
                            )
                            
                            stopifnot(length(predictions) > 0L)
                            
                            rs_d2_ids(
                                names(predictions),
                                length(predictions),
                                "prediction IDs"
                            )
                        }
                        
                        p <- length(predictors)
                        
                        stopifnot(p > 0L)
                        
                        rs_d2_ids(predictors, p, "fitted predictor names")
                        
                        stopifnot(!"(Intercept)" %in% predictors)
                        
                        if (!is.null(coefficients)) {
                            
                            rs_d2_vector(coefficients, p, "source coefficients")
                            rs_d2_vector(intercept, 1L, "source intercept")
                            rs_d2_ids(names(coefficients), p, "coefficient names")
                            
                            stopifnot(setequal(names(coefficients), predictors))
                            
                            coefficients <- coefficients[predictors]
                            
                            if (xor(is.null(center), is.null(scale))) {
                                rs_d2_stop("Center and scale must be supplied together.")
                            }
                            
                            if (!is.null(center)) {
                                
                                rs_d2_vector(center, p, "centering parameters")
                                rs_d2_vector(scale, p, "scaling parameters")
                                
                                stopifnot(
                                    identical(names(center), predictors),
                                    identical(names(scale), predictors),
                                    all(scale > 0)
                                )
                                
                                coefficients <- coefficients / scale
                                intercept <- intercept - sum(center * coefficients)
                            }
                            
                            beta <- stats::setNames(
                                c(intercept, unname(coefficients)),
                                c("(Intercept)", predictors)
                            )
                            
                            stopifnot(all(is.finite(beta)))
                        }
                        
                        if (!is.null(lambda)) {
                            rs_d2_vector(lambda, 1L, "selected source penalty")
                            stopifnot(lambda > 0)
                        }
                        
                        if (has_data) {
                            
                            source_x <- rs_d2_matrix(source_x, predictors)
                            
                            rs_d2_vector(
                                source_y, nrow(source_x), "source responses"
                            )
                            
                            stopifnot(nrow(source_x) >= 5L)
                        }
                        
                        if (!is.null(sufficient)) {
                            
                            stopifnot(!has_data)
                            
                            sufficient <- rs_d2_statistics(
                                sufficient, predictors
                            )
                        }
                        
                        if (!is.null(path)) {
                            
                            rs_d2_lambda(path_lambda)
                            
                            stopifnot(
                                identical(path_objective, rs_d2_objective()),
                                is.matrix(path),
                                is.numeric(path),
                                nrow(path) == p + 1L,
                                ncol(path) == length(path_lambda),
                                all(is.finite(path)),
                                !anyDuplicated(rownames(path)),
                                setequal(
                                    rownames(path),
                                    c("(Intercept)", predictors)
                                )
                            )
                            
                            path <- path[
                                c("(Intercept)", predictors),
                                ,
                                drop = FALSE
                            ]
                            
                            if (has_data) {
                                reference <- rs_ridge_path(
                                    source_x, source_y, path_lambda
                                )
                                stopifnot(rs_d2_near(path, reference))
                            } else if (!is.null(sufficient)) {
                                reference <- rs_d2_statistics_path(
                                    sufficient, path_lambda, predictors
                                )
                                stopifnot(rs_d2_near(path, reference))
                            }
                            
                        } else {
                            stopifnot(
                                is.null(path_lambda),
                                is.null(path_objective)
                            )
                        }
                        
                        object <- structure(
                            list(
                                representation = representation,
                                family = "gaussian",
                                beta = beta,
                                predictors = predictors,
                                schema = schema,
                                transformation = list(
                                    center = center,
                                    scale = scale,
                                    coefficient_units = "original design units"
                                ),
                                selected_lambda = lambda,
                                predictions = predictions,
                                data = if (has_data) {
                                    list(x = source_x, y = source_y)
                                } else NULL,
                                sufficient = sufficient,
                                path = path,
                                path_lambda = path_lambda,
                                path_objective = path_objective,
                                provenance = provenance,
                                verification = verification,
                                fitting = fitting,
                                capabilities = c(
                                    retain = TRUE,
                                    recalibrate = TRUE,
                                    retune = has_data ||
                                        !is.null(path) ||
                                        !is.null(sufficient),
                                    pooled_cv = has_data,
                                    target_only = TRUE,
                                    fixed_penalty_pool = has_data ||
                                        !is.null(sufficient)
                                )
                            ),
                            class = "ridge_source_model"
                        )
                        
                        if (!is.null(model)) {
                            
                            design <- rs_d2_design(object, verification_data)
                            
                            reference <- if (representation == "lm") {
                                as.numeric(stats::predict(
                                    model, newdata = verification_data
                                ))
                            } else {
                                as.numeric(stats::predict(
                                    model, newx = design, s = lambda
                                ))
                            }
                            
                            canonical <- rs_d2_linear(design, beta)
                            
                            stopifnot(
                                length(reference) > 0L,
                                rs_d2_near(reference, canonical)
                            )
                            
                            object$verification <- "prediction_verified"
                            object$fitting$prediction_verified <- TRUE
                            object$fitting$maximum_prediction_discrepancy <-
                                max(abs(reference - canonical))
                        }
                        
                        object$information <- list(
                            coefficients = if (is.null(beta)) {
                                "unavailable"
                            } else object$verification,
                            source_rows = if (has_data) {
                                "externally_supplied"
                            } else "unavailable",
                            sufficient_statistics = if (is.null(sufficient)) {
                                "unavailable"
                            } else "externally_declared",
                            source_path = if (is.null(path)) {
                                "not_supplied"
                            } else if (has_data || !is.null(sufficient)) {
                                "numerically_verified"
                            } else "externally_declared",
                            original_fitting_objective = object$fitting$objective
                        )
                        
                        object
                    }
rs_source_path <-
function(
        object, lambda,
        adaptation_x = NULL,
        adaptation_y = NULL
                    ) {
                        
                        stopifnot(inherits(object, "ridge_source_model"))
                        
                        rs_d2_lambda(lambda)
                        
                        stopifnot(
                            !xor(is.null(adaptation_x), is.null(adaptation_y))
                        )
                        
                        pooling <- !is.null(adaptation_x)
                        
                        if (pooling) {
                            
                            adaptation_x <- rs_d2_design(object, adaptation_x)
                            
                            rs_d2_vector(
                                adaptation_y,
                                nrow(adaptation_x),
                                "adaptation responses"
                            )
                            
                            stopifnot(nrow(adaptation_x) > 0L)
                        }
                        
                        if (!is.null(object$data)) {
                            
                            x <- object$data$x
                            y <- object$data$y
                            
                            if (pooling) {
                                x <- rbind(x, adaptation_x)
                                y <- c(y, adaptation_y)
                            }
                            
                            result <- rs_ridge_path(x, y, lambda)
                            
                        } else if (!is.null(object$sufficient)) {
                            
                            s <- object$sufficient
                            
                            if (pooling) {
                                s <- rs_d2_merge_statistics(
                                    s,
                                    rs_d2_make_statistics(adaptation_x, adaptation_y)
                                )
                            }
                            
                            result <- rs_d2_statistics_path(
                                s, lambda, object$predictors
                            )
                            
                        } else if (!pooling && !is.null(object$path)) {
                            
                            indices <- match(lambda, object$path_lambda)
                            
                            if (anyNA(indices)) {
                                rs_d2_stop("Requested source path penalties unavailable.")
                            }
                            
                            result <- object$path[, indices, drop = FALSE]
                            
                        } else {
                            rs_d2_stop("Insufficient information for requested ridge path.")
                        }
                        
                        if (!is.null(object$predictors)) {
                            rownames(result) <- c(
                                "(Intercept)", object$predictors
                            )
                        }
                        
                        stopifnot(all(is.finite(result)))
                        
                        result
                    }
rs_target_risk <-
function(fit, target_parameters) {
                        
                        if (inherits(fit, "ridge_d2_fit")) {
                            return(rs_d2_risk(fit, target_parameters))
                        }
                        
                        rs_d2_original_target_risk(fit, target_parameters)
                    }
rs_update <-
function(
        source_x, source_y = NULL, target_x, target_y,
        allocation = 0.5, target_order = NULL,
        lambda = 10^seq(-4, 2, length.out = 25L),
        target_parameters = NULL,
        validation = NULL, uncertainty = NULL
                    ) {
                        
                        if (!inherits(source_x, "ridge_source_model")) {
                            
                            return(rs_d2_original_update(
                                source_x, source_y, target_x, target_y,
                                allocation, target_order, lambda,
                                target_parameters, validation, uncertainty
                            ))
                        }
                        
                        stopifnot(is.null(source_y))
                        
                        object <- source_x
                        
                        if (object$representation == "raw_data") {
                            
                            fit <- rs_d2_original_update(
                                object$data$x, object$data$y,
                                target_x, target_y, allocation,
                                target_order, lambda, target_parameters,
                                validation, uncertainty
                            )
                            
                            attr(fit, "ridgeShift_source_model") <- summary(object)
                            
                            return(fit)
                        }
                        
                        rs_d2_run(
                            object, target_x, target_y, allocation,
                            target_order, lambda, target_parameters,
                            validation, uncertainty, FALSE
                        )
                    }
summary.ridge_d2_fit <-
function(object, ...) {
                        
                        table <- object$d2$eligibility
                        
                        table$validation_mse <- unname(
                            object$decisions$F$validation_mse
                        )
                        
                        table$penalty <- unname(object$selected_penalties)
                        
                        if (!is.null(object$risk)) {
                            table$population_risk <- unname(
                                object$risk$candidate_risk[table$candidate]
                            )
                        }
                        
                        list(
                            source = object$d2$source,
                            allocation = object$allocation,
                            candidates = table,
                            decisions = object$decisions,
                            risk = object$risk,
                            uncertainty = object$d2$uncertainty
                        )
                    }
summary.ridge_d2_profile <-
function(object, ...) {
                        
                        list(
                            source = object$d2$source,
                            decisions = object$decisions,
                            candidates = object$candidates,
                            fits = lapply(object$fits, summary)
                        )
                    }
summary.ridge_source_model <-
function(object, ...) {
                        
                        list(
                            representation = object$representation,
                            family = object$family,
                            predictors = object$predictors,
                            provenance = object$provenance,
                            verification = object$verification,
                            information = object$information,
                            capabilities = object$capabilities,
                            fitting = object$fitting,
                            source_n = if (!is.null(object$data)) {
                                nrow(object$data$x)
                            } else if (!is.null(object$sufficient)) {
                                object$sufficient$n
                            } else NA_integer_
                        )
                    }
