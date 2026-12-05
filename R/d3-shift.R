# D3: descriptive distribution-shift diagnostics
rs_d3_original_report <- rs_report
rs_d3_original_audit <- rs_audit

rs_d3_stop <-
function(...) {
                        stop(..., call. = FALSE)
                    }
rs_d3_scalar <-
function(x, name) {
                        
                        if (!is.numeric(x) ||
                            length(x) != 1L ||
                            !is.finite(x)) {
                            rs_d3_stop("Invalid ", name, ".")
                        }
                        
                        invisible(TRUE)
                    }
rs_d3_string <-
function(x, name) {
                        
                        if (!is.character(x) ||
                            length(x) != 1L ||
                            is.na(x) ||
                            !nzchar(trimws(x))) {
                            rs_d3_stop("Invalid ", name, ".")
                        }
                        
                        invisible(TRUE)
                    }
rs_d3_named <-
function(x, predictors, label) {
                        
                        rs_d2_vector(x, length(predictors), label)
                        
                        rs_d2_ids(
                            names(x), length(predictors),
                            paste(label, "names")
                        )
                        
                        if (!setequal(names(x), predictors)) {
                            rs_d3_stop("Incompatible ", label, " identities.")
                        }
                        
                        x[predictors]
                    }
rs_d3_matrix <-
function(x, predictors = NULL) {
                        
                        x <- rs_d2_matrix(x, predictors)
                        
                        rs_d2_ids(
                            colnames(x), ncol(x),
                            "diagnostic predictor names"
                        )
                        
                        if (nrow(x) < 1L) {
                            rs_d3_stop("At least one predictor observation is required.")
                        }
                        
                        x
                    }
rs_d3_ids <-
function(x, supplied, prefix) {
                        
                        n <- nrow(x)
                        
                        if (is.null(supplied)) {
                            supplied <- paste0(prefix, seq_len(n))
                        }
                        
                        rs_d2_ids(
                            supplied, n,
                            paste(prefix, "observation IDs")
                        )
                        
                        supplied
                    }
rs_d3_response <-
function(y, ids, label) {
                        
                        if (is.null(y)) return(NULL)
                        
                        if (!is.numeric(y) ||
                            !is.null(dim(y)) ||
                            length(y) != length(ids) ||
                            any(is.infinite(y)) ||
                            any(is.nan(y))) {
                            rs_d3_stop("Invalid ", label, ".")
                        }
                        
                        if (!is.null(names(y)) &&
                            !identical(names(y), ids)) {
                            rs_d3_stop(label, " names do not match observation IDs.")
                        }
                        
                        unname(y)
                    }
rs_d3_index <-
function(x, n, label) {
                        
                        if (is.null(x)) return(seq_len(n))
                        
                        if (!is.numeric(x) ||
                            !is.null(dim(x)) ||
                            !length(x) ||
                            any(!is.finite(x)) ||
                            any(x != floor(x)) ||
                            any(x < 1 | x > n) ||
                            anyDuplicated(x)) {
                            rs_d3_stop("Invalid ", label, " indices.")
                        }
                        
                        as.integer(x)
                    }
rs_d3_moments <-
function(x) {
                        
                        n <- nrow(x)
                        p <- ncol(x)
                        nm <- colnames(x)
                        
                        mu <- colMeans(x)
                        
                        if (any(!is.finite(mu))) {
                            rs_d3_stop("Numerical failure in predictor means.")
                        }
                        
                        sd <- stats::setNames(
                            rep(NA_real_, p), nm
                        )
                        
                        covariance <- NULL
                        
                        if (n >= 2L) {
                            
                            covariance <- stats::cov(x)
                            
                            if (any(!is.finite(covariance)) ||
                                any(diag(covariance) < 0)) {
                                rs_d3_stop("Numerical failure in sample covariance.")
                            }
                            
                            sd <- sqrt(diag(covariance))
                        }
                        
                        list(
                            n = n,
                            mean = mu,
                            sd = sd,
                            covariance = covariance,
                            origin = "individual observations"
                        )
                    }
rs_d3_source_summary <-
function(z, predictors) {
                        
                        if (!is.list(z) ||
                            !all(c("n", "mean") %in% names(z)) ||
                            anyDuplicated(names(z)) ||
                            !all(names(z) %in% c(
                                "n", "mean", "sd", "covariance"
                            ))) {
                            rs_d3_stop("Invalid source-summary fields.")
                        }
                        
                        rs_d3_scalar(z$n, "source-summary sample size")
                        
                        if (z$n < 2 ||
                            z$n != floor(z$n)) {
                            rs_d3_stop("Source-summary sample size must be an integer >= 2.")
                        }
                        
                        mu <- rs_d3_named(
                            z$mean, predictors, "source means"
                        )
                        
                        p <- length(predictors)
                        
                        V <- z$covariance
                        
                        if (!is.null(V)) {
                            
                            if (!is.matrix(V) ||
                                !is.numeric(V) ||
                                !identical(dim(V), c(p, p)) ||
                                any(!is.finite(V))) {
                                rs_d3_stop("Invalid source covariance.")
                            }
                            
                            rs_d2_ids(
                                rownames(V), p,
                                "covariance row identities"
                            )
                            
                            rs_d2_ids(
                                colnames(V), p,
                                "covariance column identities"
                            )
                            
                            if (!setequal(rownames(V), predictors) ||
                                !setequal(colnames(V), predictors)) {
                                rs_d3_stop("Incompatible covariance identities.")
                            }
                            
                            V <- V[
                                predictors,
                                predictors,
                                drop = FALSE
                            ]
                            
                            rs_m2_covariance_certificate(V, p)
                        }
                        
                        sd <- if (!is.null(z$sd)) {
                            
                            rs_d3_named(
                                z$sd, predictors,
                                "source standard deviations"
                            )
                            
                        } else if (!is.null(V)) {
                            
                            sqrt(diag(V))
                            
                        } else {
                            
                            stats::setNames(
                                rep(NA_real_, p), predictors
                            )
                        }
                        
                        if (any(sd < 0, na.rm = TRUE)) {
                            rs_d3_stop("Negative source standard deviations.")
                        }
                        
                        if (!is.null(V)) {
                            
                            if (!rs_d2_near(
                                sd, sqrt(diag(V)), tolerance = 1e-10
                            )) {
                                rs_d3_stop("Source covariance and SDs disagree.")
                            }
                        }
                        
                        list(
                            n = z$n,
                            mean = mu,
                            sd = sd,
                            covariance = V,
                            origin = "externally declared sample summaries"
                        )
                    }
rs_d3_empty_moments <-
function(predictors) {
                        
                        missing <- stats::setNames(
                            rep(NA_real_, length(predictors)),
                            predictors
                        )
                        
                        list(
                            n = NA_real_,
                            mean = missing,
                            sd = missing,
                            covariance = NULL,
                            origin = "unavailable"
                        )
                    }
rs_d3_location <-
function(source, target, predictors) {
                        
                        delta <- target$mean - source$mean
                        
                        if (any(is.infinite(delta))) {
                            rs_d3_stop("Numerical failure in mean differences.")
                        }
                        
                        smd <- ratio <- rep(
                            NA_real_, length(predictors)
                        )
                        
                        location_status <- dispersion_status <- rep(
                            "unavailable_source_information",
                            length(predictors)
                        )
                        
                        for (j in seq_along(predictors)) {
                            
                            a <- source$sd[j]
                            b <- target$sd[j]
                            d <- delta[j]
                            
                            if (is.finite(d)) {
                                
                                if (is.na(a)) {
                                    
                                    location_status[j] <- "source_sd_unavailable"
                                    
                                } else if (a == 0) {
                                    
                                    location_status[j] <- if (
                                        !is.na(b) && b == 0 && d == 0
                                    ) {
                                        "identical_constants_undefined_smd"
                                    } else if (
                                        !is.na(b) && b == 0 && d != 0
                                    ) {
                                        "different_constants_undefined_smd"
                                    } else {
                                        "zero_source_sd_undefined_smd"
                                    }
                                    
                                } else {
                                    
                                    value <- d / a
                                    
                                    if (is.finite(value)) {
                                        smd[j] <- value
                                        location_status[j] <- "available"
                                    } else {
                                        location_status[j] <- "numerical_failure"
                                    }
                                }
                            }
                            
                            if (is.finite(a) && is.finite(b)) {
                                
                                if (a == 0) {
                                    
                                    dispersion_status[j] <- if (b == 0) {
                                        "both_zero_undefined_ratio"
                                    } else {
                                        "zero_source_sd_undefined_ratio"
                                    }
                                    
                                } else {
                                    
                                    value <- b / a
                                    
                                    if (is.finite(value) &&
                                        !(value == 0 && b > 0)) {
                                        
                                        ratio[j] <- value
                                        
                                        dispersion_status[j] <- if (b == 0) {
                                            "target_constant"
                                        } else {
                                            "available"
                                        }
                                        
                                    } else {
                                        
                                        dispersion_status[j] <- "numerical_failure"
                                    }
                                }
                                
                            } else if (is.finite(a) && is.na(b)) {
                                
                                dispersion_status[j] <- "target_sd_unavailable"
                            }
                        }
                        
                        data.frame(
                            predictor = predictors,
                            source_mean = unname(source$mean),
                            target_mean = unname(target$mean),
                            mean_difference = unname(delta),
                            source_sd = unname(source$sd),
                            target_sd = unname(target$sd),
                            standardized_mean_difference = smd,
                            sd_ratio = ratio,
                            location_status = location_status,
                            dispersion_status = dispersion_status,
                            stringsAsFactors = FALSE
                        )
                    }
rs_d3_quantiles <-
function(x, probabilities, predictors) {
                        
                        result <- matrix(
                            NA_real_,
                            length(probabilities),
                            length(predictors),
                            dimnames = list(
                                format(probabilities, trim = TRUE),
                                predictors
                            )
                        )
                        
                        if (is.null(x)) return(result)
                        
                        for (j in seq_along(predictors)) {
                            
                            result[, j] <- stats::quantile(
                                x[, j],
                                probs = probabilities,
                                names = FALSE,
                                type = 7
                            )
                        }
                        
                        if (any(!is.finite(result))) {
                            rs_d3_stop("Numerical failure in empirical quantiles.")
                        }
                        
                        result
                    }
rs_d3_correlation <-
function(moment, predictors) {
                        
                        p <- length(predictors)
                        
                        result <- matrix(
                            NA_real_, p, p,
                            dimnames = list(predictors, predictors)
                        )
                        
                        if (is.null(moment$covariance)) {
                            return(result)
                        }
                        
                        usable <- which(
                            is.finite(moment$sd) & moment$sd > 0
                        )
                        
                        if (!length(usable)) return(result)
                        
                        V <- moment$covariance[
                            usable, usable, drop = FALSE
                        ]
                        
                        sd <- moment$sd[usable]
                        
                        R <- sweep(
                            sweep(V, 1L, sd, "/"),
                            2L, sd, "/"
                        )
                        
                        if (any(!is.finite(R)) ||
                            any(abs(R) > 1 + 1e-10)) {
                            rs_d3_stop("Numerical failure in correlation calculation.")
                        }
                        
                        diag(R) <- 1
                        
                        result[usable, usable] <- R
                        
                        result
                    }
rs_d3_dependence <-
function(source, target, predictors) {
                        
                        S <- rs_d3_correlation(source, predictors)
                        T <- rs_d3_correlation(target, predictors)
                        
                        D <- T - S
                        
                        valid <- upper.tri(D) & is.finite(D)
                        
                        differences <- D[valid]
                        
                        list(
                            source = S,
                            target = T,
                            difference = D,
                            comparable_pairs = sum(valid),
                            possible_pairs = length(predictors) *
                                (length(predictors) - 1L) / 2,
                            rms_off_diagonal_difference = if (length(differences)) {
                                sqrt(mean(differences^2))
                            } else NA_real_,
                            maximum_absolute_difference = if (length(differences)) {
                                max(abs(differences))
                            } else NA_real_,
                            definition = paste(
                                "Target minus source correlations.",
                                "Aggregate RMS uses finite unique off-diagonal pairs."
                            )
                        )
                    }
rs_d3_ranges <-
function(source, target, ids, probabilities) {
                        
                        predictors <- colnames(target)
                        
                        if (is.null(source)) {
                            
                            return(list(
                                status = "unavailable",
                                reason = "Individual source observations are unavailable.",
                                predictors = NULL,
                                outside_ids = character(),
                                outside_fraction = NA_real_,
                                contributors = NULL
                            ))
                        }
                        
                        p <- ncol(target)
                        
                        low <- vapply(
                            seq_len(p),
                            function(j) min(source[, j]),
                            numeric(1L)
                        )
                        
                        high <- vapply(
                            seq_len(p),
                            function(j) max(source[, j]),
                            numeric(1L)
                        )
                        
                        qlow <- vapply(
                            seq_len(p),
                            function(j) stats::quantile(
                                source[, j], min(probabilities),
                                names = FALSE, type = 7
                            ),
                            numeric(1L)
                        )
                        
                        qhigh <- vapply(
                            seq_len(p),
                            function(j) stats::quantile(
                                source[, j], max(probabilities),
                                names = FALSE, type = 7
                            ),
                            numeric(1L)
                        )
                        
                        below <- sweep(target, 2L, low, "<")
                        above <- sweep(target, 2L, high, ">")
                        
                        outside <- below | above
                        
                        qbelow <- sweep(target, 2L, qlow, "<")
                        qabove <- sweep(target, 2L, qhigh, ">")
                        
                        outside_rows <- which(rowSums(outside) > 0L)
                        
                        contributors <- lapply(
                            outside_rows,
                            function(i) {
                                stats::setNames(
                                    ifelse(
                                        below[i, outside[i, ]],
                                        "below",
                                        "above"
                                    ),
                                    predictors[outside[i, ]]
                                )
                            }
                        )
                        
                        names(contributors) <- ids[outside_rows]
                        
                        list(
                            status = "available",
                            reason = "",
                            predictors = data.frame(
                                predictor = predictors,
                                source_min = low,
                                source_max = high,
                                source_lower_quantile = qlow,
                                source_upper_quantile = qhigh,
                                below_min_n = colSums(below),
                                above_max_n = colSums(above),
                                outside_n = colSums(outside),
                                outside_fraction = colMeans(outside),
                                below_quantile_n = colSums(qbelow),
                                above_quantile_n = colSums(qabove),
                                outside_quantile_fraction =
                                    colMeans(qbelow | qabove),
                                row.names = NULL
                            ),
                            outside_ids = ids[outside_rows],
                            outside_fraction = length(outside_rows) / nrow(target),
                            contributors = contributors,
                            reference_probabilities = range(probabilities),
                            definition = paste(
                                "Strict violations of observed marginal ranges.",
                                "Inside all marginal ranges does not establish joint support."
                            )
                        )
                    }
rs_d3_distance <-
function(
        source_moments, source, target, ids,
        condition_tolerance = 1e-8
                    ) {
                        
                        unavailable <- function(reason, status = "unavailable") {
                            list(
                                status = status,
                                reason = reason,
                                source_squared_distance = NULL,
                                target_squared_distance = NULL,
                                source_reference_quantiles = NULL
                            )
                        }
                        
                        p <- ncol(target)
                        
                        if (is.null(source_moments$covariance)) {
                            return(unavailable("Source covariance unavailable."))
                        }
                        
                        if (is.na(source_moments$n) ||
                            source_moments$n <= p + 1L) {
                            return(unavailable(
                                "Requires source sample size greater than p + 1."
                            ))
                        }
                        
                        sd <- source_moments$sd
                        
                        if (any(!is.finite(sd)) ||
                            any(sd <= 0)) {
                            return(unavailable(
                                "Constant or undefined source predictor variance."
                            ))
                        }
                        
                        R <- rs_d3_correlation(
                            source_moments, colnames(target)
                        )
                        
                        e <- eigen(R, symmetric = TRUE)
                        
                        if (any(!is.finite(e$values)) ||
                            any(!is.finite(e$vectors))) {
                            return(unavailable(
                                "Nonfinite covariance eigendecomposition.",
                                "numerical_failure"
                            ))
                        }
                        
                        relative_eigenvalue <- min(e$values) / max(e$values)
                        
                        if (!is.finite(relative_eigenvalue) ||
                            relative_eigenvalue <= condition_tolerance) {
                            return(unavailable(
                                "Singular or insufficiently conditioned source correlation."
                            ))
                        }
                        
                        calculate <- function(x) {
                            
                            z <- sweep(
                                sweep(x, 2L, source_moments$mean, "-"),
                                2L, sd, "/"
                            )
                            
                            projected <- z %*% e$vectors
                            
                            whitened <- sweep(
                                projected,
                                2L,
                                sqrt(e$values),
                                "/"
                            )
                            
                            result <- rowSums(whitened^2)
                            
                            if (any(!is.finite(result))) {
                                rs_d3_stop("Nonfinite squared distance.")
                            }
                            
                            result
                        }
                        
                        tryCatch({
                            
                            td <- calculate(target)
                            
                            names(td) <- ids
                            
                            sr <- if (is.null(source)) {
                                NULL
                            } else calculate(source)
                            
                            list(
                                status = if (is.null(sr)) "partial" else "available",
                                reason = if (is.null(sr)) {
                                    "Distances available; empirical source reference unavailable."
                                } else "",
                                source_squared_distance = sr,
                                target_squared_distance = td,
                                source_reference_quantiles = if (is.null(sr)) {
                                    NULL
                                } else stats::quantile(
                                    sr, c(.5, .9, .95, .99), type = 7
                                ),
                                minimum_relative_eigenvalue = relative_eigenvalue,
                                condition_tolerance = condition_tolerance,
                                reference = paste(
                                    "Squared Mahalanobis distance using source mean",
                                    "and sample covariance.",
                                    "Source reference distances reuse fitted source moments.",
                                    "No chi-square calibration or universal threshold."
                                )
                            )
                            
                        }, error = function(e) {
                            unavailable(
                                conditionMessage(e),
                                "numerical_failure"
                            )
                        })
                    }
rs_d3_prediction_moments <-
function(moment, beta) {
                        
                        if (is.null(beta) ||
                            any(!is.finite(moment$mean))) {
                            return(NULL)
                        }
                        
                        b <- beta[-1L]
                        
                        mu <- beta[1L] + sum(b * moment$mean)
                        
                        if (!is.finite(mu)) {
                            rs_d3_stop("Nonfinite aggregate prediction mean.")
                        }
                        
                        sd <- NA_real_
                        
                        if (!is.null(moment$covariance)) {
                            
                            v <- drop(crossprod(
                                b, moment$covariance %*% b
                            ))
                            
                            if (!is.finite(v) || v < 0) {
                                rs_d3_stop("Unresolved aggregate prediction variance.")
                            }
                            
                            sd <- sqrt(v)
                            
                        } else {
                            
                            nonzero <- which(b != 0)
                            
                            if (!length(nonzero)) {
                                
                                sd <- 0
                                
                            } else if (
                                length(nonzero) == 1L &&
                                is.finite(moment$sd[nonzero])
                            ) {
                                
                                sd <- abs(b[nonzero]) * moment$sd[nonzero]
                            }
                        }
                        
                        list(
                            n = moment$n,
                            mean = stats::setNames(mu, "prediction"),
                            sd = stats::setNames(sd, "prediction"),
                            covariance = NULL,
                            origin = "linear-model aggregate moments"
                        )
                    }
rs_d3_predictions <-
function(
        sp, tp, source_moments, target_moments,
        beta, probabilities
                    ) {
                        
                        sm <- if (!is.null(sp)) {
                            
                            rs_d3_moments(cbind(prediction = sp))
                            
                        } else {
                            
                            aggregate <- rs_d3_prediction_moments(
                                source_moments, beta
                            )
                            
                            if (is.null(aggregate)) {
                                rs_d3_empty_moments("prediction")
                            } else aggregate
                        }
                        
                        tm <- if (is.null(tp)) {
                            rs_d3_empty_moments("prediction")
                        } else {
                            rs_d3_moments(cbind(prediction = tp))
                        }
                        
                        location <- rs_d3_location(
                            sm, tm, "prediction"
                        )
                        
                        sq <- rs_d3_quantiles(
                            if (is.null(sp)) NULL else cbind(prediction = sp),
                            probabilities, "prediction"
                        )
                        
                        tq <- rs_d3_quantiles(
                            if (is.null(tp)) NULL else cbind(prediction = tp),
                            probabilities, "prediction"
                        )
                        
                        list(
                            status = if (is.null(tp)) {
                                "unavailable"
                            } else if (is.null(sp)) {
                                "partial"
                            } else {
                                "available"
                            },
                            reason = if (is.null(tp)) {
                                "No compatible fixed source prediction function."
                            } else if (is.null(sp)) {
                                "Source empirical predictions unavailable."
                            } else "",
                            comparison = location,
                            source_n = sm$n,
                            target_n = tm$n,
                            source_origin = sm$origin,
                            quantiles = data.frame(
                                probability = probabilities,
                                source = drop(sq),
                                target = drop(tq),
                                difference = drop(tq - sq)
                            ),
                            source_range = if (is.null(sp)) {
                                c(NA_real_, NA_real_)
                            } else range(sp),
                            target_range = if (is.null(tp)) {
                                c(NA_real_, NA_real_)
                            } else range(tp),
                            range_diagnostics = if (
                                is.null(sp) || is.null(tp)
                            ) {
                                NULL
                            } else {
                                rs_d3_ranges(
                                    cbind(prediction = sp),
                                    cbind(prediction = tp),
                                    as.character(seq_along(tp)),
                                    probabilities
                                )
                            }
                        )
                    }
rs_d3_performance <-
function(y, prediction, ids, role) {
                        
                        result <- list(
                            status = "unavailable",
                            reason = "Aligned outcomes and predictions are required.",
                            role = role,
                            supplied_n = length(ids),
                            observed_n = 0L,
                            missing_outcome_ids = if (is.null(y)) {
                                ids
                            } else ids[is.na(y)],
                            metrics = c(
                                mean_residual = NA_real_,
                                residual_sd = NA_real_,
                                MAE = NA_real_,
                                MSE = NA_real_,
                                RMSE = NA_real_
                            ),
                            observed_predicted_correlation = NA_real_,
                            observations = NULL
                        )
                        
                        if (is.null(y) || is.null(prediction)) {
                            return(result)
                        }
                        
                        keep <- !is.na(y)
                        
                        result$observed_n <- sum(keep)
                        
                        if (!any(keep)) {
                            
                            result$reason <- "No observed responses."
                            
                            return(result)
                        }
                        
                        r <- y[keep] - prediction[keep]
                        
                        loss <- r^2
                        
                        if (any(!is.finite(r)) ||
                            any(!is.finite(loss))) {
                            
                            result$status <- "numerical_failure"
                            result$reason <- "Residual or squared loss exceeds numerical range."
                            
                            return(result)
                        }
                        
                        result$metrics <- c(
                            mean_residual = mean(r),
                            residual_sd = if (length(r) >= 2L) {
                                stats::sd(r)
                            } else NA_real_,
                            MAE = mean(abs(r)),
                            MSE = mean(loss),
                            RMSE = sqrt(mean(loss))
                        )
                        
                        if (any(!is.finite(
                            result$metrics[
                                names(result$metrics) != "residual_sd"
                            ]
                        )) ||
                        is.infinite(result$metrics["residual_sd"])) {
                            
                            result$status <- "numerical_failure"
                            result$reason <- "Nonfinite residual summary."
                            
                            result$metrics[] <- NA_real_
                            
                            return(result)
                        }
                        
                        if (sum(keep) >= 2L) {
                            
                            a <- stats::sd(y[keep])
                            b <- stats::sd(prediction[keep])
                            
                            if (is.finite(a) && is.finite(b) &&
                                a > 0 && b > 0) {
                                
                                result$observed_predicted_correlation <-
                                    stats::cor(y[keep], prediction[keep])
                            }
                        }
                        
                        result$observations <- data.frame(
                            id = ids[keep],
                            observed = y[keep],
                            predicted = prediction[keep],
                            residual = r,
                            absolute_error = abs(r),
                            squared_error = loss,
                            stringsAsFactors = FALSE
                        )
                        
                        result$status <- if (
                            sum(keep) < length(ids) ||
                            sum(keep) < 2L
                        ) "partial" else "available"
                        
                        result$reason <- if (sum(keep) < 2L) {
                            "Only one observed response; residual SD undefined."
                        } else if (sum(keep) < length(ids)) {
                            "Missing outcomes excluded explicitly."
                        } else ""
                        
                        result
                    }
rs_d3_aggregate_performance <-
function(statistics, beta) {
                        
                        if (is.null(statistics) || is.null(beta)) {
                            return(NULL)
                        }
                        
                        n <- statistics$n
                        b <- beta[-1L]
                        
                        mr <- unname(statistics$y_mean - beta[1L] - sum(statistics$x_mean * b))
                        
                        centered_ss <- statistics$yy -
                            2 * sum(statistics$xy * b) +
                            drop(crossprod(
                                b, statistics$xx %*% b
                            ))
                        
                        mse <- centered_ss / n + mr^2
                        
                        good <- all(is.finite(c(mr, centered_ss, mse))) &&
                            centered_ss >= 0 && mse >= 0
                        
                        list(
                            status = if (good) "partial" else "numerical_failure",
                            reason = if (good) {
                                paste(
                                    "Aggregate residual moments available.",
                                    "MAE, individual residuals and residual regions unavailable."
                                )
                            } else {
                                "Aggregate residual variance is numerically unresolved."
                            },
                            role = "declared source training summaries",
                            supplied_n = n,
                            observed_n = n,
                            missing_outcome_ids = NULL,
                            metrics = if (good) {
                                c(
                                    mean_residual = mr,
                                    residual_sd = sqrt(centered_ss / (n - 1)),
                                    MAE = NA_real_,
                                    MSE = mse,
                                    RMSE = sqrt(mse)
                                )
                            } else {
                                stats::setNames(
                                    rep(NA_real_, 5L),
                                    c(
                                        "mean_residual", "residual_sd",
                                        "MAE", "MSE", "RMSE"
                                    )
                                )
                            },
                            observed_predicted_correlation = NA_real_,
                            observations = NULL
                        )
                    }
rs_d3_groups <-
function(groups, n, label) {
                        
                        if (is.null(groups)) {
                            return(rep(NA_character_, n))
                        }
                        
                        if ((!is.character(groups) && !is.factor(groups)) ||
                            !is.null(dim(groups)) ||
                            length(groups) != n) {
                            rs_d3_stop("Invalid ", label, " group assignments.")
                        }
                        
                        groups <- as.character(groups)
                        
                        if (any(!nzchar(trimws(groups[!is.na(groups)])))) {
                            rs_d3_stop("Empty group labels are not permitted.")
                        }
                        
                        groups
                    }
rs_d3_subgroups <-
function(
        sx, tx, sy, ty, sp, tp, sid, tid,
        source_groups, target_groups,
        group_levels, min_group,
        source_assessment, target_assessment,
        source_role, target_role
                    ) {
                        
                        ns <- if (is.null(sx)) 0L else nrow(sx)
                        nt <- nrow(tx)
                        
                        requested <- !is.null(source_groups) ||
                            !is.null(target_groups) ||
                            !is.null(group_levels)
                        
                        if (!requested) {
                            return(list(
                                status = "not_requested",
                                groups = NULL,
                                details = NULL
                            ))
                        }
                        
                        sg <- rs_d3_groups(
                            source_groups, ns, "source"
                        )
                        
                        tg <- rs_d3_groups(
                            target_groups, nt, "target"
                        )
                        
                        if (!is.null(group_levels)) {
                            
                            rs_d2_ids(
                                group_levels,
                                length(group_levels),
                                "declared group levels"
                            )
                        }
                        
                        levels <- unique(c(
                            group_levels,
                            sg[!is.na(sg)],
                            tg[!is.na(tg)]
                        ))
                        
                        if (!length(levels)) {
                            
                            return(list(
                                status = "unavailable",
                                reason = "No nonmissing subgroup definitions.",
                                groups = NULL,
                                details = NULL,
                                missing_source_n = sum(is.na(sg)),
                                missing_target_n = sum(is.na(tg))
                            ))
                        }
                        
                        predictors <- colnames(tx)
                        
                        details <- lapply(levels, function(g) {
                            
                            a <- which(!is.na(sg) & sg == g)
                            b <- which(!is.na(tg) & tg == g)
                            
                            sa <- intersect(source_assessment, a)
                            ta <- intersect(target_assessment, b)
                            
                            enough_source <- length(a) >= min_group
                            enough_target <- length(b) >= min_group
                            
                            source_moments <- if (enough_source) {
                                rs_d3_moments(sx[a, , drop = FALSE])
                            } else rs_d3_empty_moments(predictors)
                            
                            target_moments <- if (enough_target) {
                                rs_d3_moments(tx[b, , drop = FALSE])
                            } else rs_d3_empty_moments(predictors)
                            
                            subset_or_null <- function(x, indices) {
                                if (is.null(x)) NULL else x[indices]
                            }
                            
                            performance <- function(y, p, ids, i, role) {
                                
                                if (length(i) < min_group ||
                                    is.null(y) ||
                                    sum(!is.na(y[i])) < min_group) {
                                    
                                    return(list(
                                        status = "insufficient_information",
                                        reason = "Too few labeled assessment observations."
                                    ))
                                }
                                
                                rs_d3_performance(
                                    subset_or_null(y, i),
                                    subset_or_null(p, i),
                                    ids[i],
                                    role
                                )
                            }
                            
                            list(
                                group = g,
                                source_n = length(a),
                                target_n = length(b),
                                source_assessment_n = length(sa),
                                target_assessment_n = length(ta),
                                status = if (
                                    enough_source && enough_target
                                ) "available" else "insufficient_information",
                                predictors = rs_d3_location(
                                    source_moments,
                                    target_moments,
                                    predictors
                                ),
                                predictions = rs_d3_predictions(
                                    if (enough_source) {
                                        subset_or_null(sp, a)
                                    } else NULL,
                                    if (enough_target) {
                                        subset_or_null(tp, b)
                                    } else NULL,
                                    rs_d3_empty_moments(predictors),
                                    rs_d3_empty_moments(predictors),
                                    NULL,
                                    c(.05, .5, .95)
                                ),
                                source_performance = performance(
                                    sy, sp, sid, sa, source_role
                                ),
                                target_performance = performance(
                                    ty, tp, tid, ta, target_role
                                )
                            )
                        })
                        
                        names(details) <- levels
                        
                        table <- do.call(rbind, lapply(details, function(z) {
                            
                            data.frame(
                                group = z$group,
                                source_n = z$source_n,
                                target_n = z$target_n,
                                source_assessment_n = z$source_assessment_n,
                                target_assessment_n = z$target_assessment_n,
                                status = z$status,
                                stringsAsFactors = FALSE
                            )
                        }))
                        
                        rownames(table) <- NULL
                        
                        list(
                            status = if (all(table$status == "available")) {
                                "available"
                            } else "partial",
                            groups = table,
                            details = details,
                            min_group = min_group,
                            missing_source_n = sum(is.na(sg)),
                            missing_target_n = sum(is.na(tg)),
                            source_assignment = stats::setNames(sg, sid),
                            target_assignment = stats::setNames(tg, tid),
                            interpretation = "Exploratory user-defined subgroup comparisons."
                        )
                    }
rs_d3_regions <-
function(
        source, target,
        source_predictions, target_predictions,
        y, indices, ids, min_group
                    ) {
                        
                        if (is.null(y) ||
                            is.null(target_predictions)) {
                            return(list(
                                status = "unavailable",
                                reason = "Labeled target predictions unavailable.",
                                table = NULL
                            ))
                        }
                        
                        calculate <- function(values, reference, name) {
                            
                            reference_origin <- if (is.null(reference)) {
                                "target predictor-only reference"
                            } else "source empirical reference"
                            
                            if (is.null(reference)) reference <- values
                            
                            cutoffs <- stats::quantile(
                                reference, c(.25, .75),
                                names = FALSE, type = 7
                            )
                            
                            region <- ifelse(
                                values < cutoffs[1L],
                                "lower",
                                ifelse(
                                    values > cutoffs[2L],
                                    "upper",
                                    "central"
                                )
                            )
                            
                            do.call(rbind, lapply(
                                c("lower", "central", "upper"),
                                function(g) {
                                    
                                    rows <- indices[region[indices] == g]
                                    
                                    observed <- rows[!is.na(y[rows])]
                                    
                                    enough <- length(observed) >= min_group
                                    
                                    m <- if (enough) {
                                        
                                        rs_d3_performance(
                                            y[observed],
                                            target_predictions[observed],
                                            ids[observed],
                                            "target assessment region"
                                        )
                                        
                                    } else NULL
                                    
                                    data.frame(
                                        variable = name,
                                        region = g,
                                        lower_reference = cutoffs[1L],
                                        upper_reference = cutoffs[2L],
                                        reference_origin = reference_origin,
                                        assessment_n = length(rows),
                                        labeled_n = length(observed),
                                        mean_residual = if (is.null(m)) {
                                            NA_real_
                                        } else unname(m$metrics["mean_residual"]),
                                        MAE = if (is.null(m)) {
                                            NA_real_
                                        } else unname(m$metrics["MAE"]),
                                        MSE = if (is.null(m)) {
                                            NA_real_
                                        } else unname(m$metrics["MSE"]),
                                        status = if (is.null(m)) {
                                            "insufficient_information"
                                        } else m$status,
                                        stringsAsFactors = FALSE
                                    )
                                }
                            ))
                        }
                        
                        result <- lapply(
                            seq_len(ncol(target)),
                            function(j) {
                                
                                calculate(
                                    target[, j],
                                    if (is.null(source)) NULL else source[, j],
                                    paste0("predictor:", colnames(target)[j])
                                )
                            }
                        )
                        
                        result[[length(result) + 1L]] <- calculate(
                            target_predictions,
                            source_predictions,
                            "prediction"
                        )
                        
                        table <- do.call(rbind, result)
                        
                        rownames(table) <- NULL
                        
                        list(
                            status = if (all(table$status == "available")) {
                                "available"
                            } else "partial",
                            table = table,
                            definition = paste(
                                "Lower: below reference Q25;",
                                "central: Q25 to Q75 inclusive;",
                                "upper: above Q75.",
                                "Boundaries use no response information.",
                                "Exploratory, descriptive regions."
                            )
                        )
                    }
rs_d3_domain <-
function(
        source, target, sid, tid,
        requested, exchangeable, dependent
                    ) {
                        
                        unavailable <- function(status, reason) {
                            list(status = status, reason = reason)
                        }
                        
                        if (!requested) {
                            return(unavailable(
                                "not_requested",
                                "Optional domain classification not requested."
                            ))
                        }
                        
                        if (!exchangeable || dependent) {
                            return(unavailable(
                                "unavailable",
                                paste(
                                    "Random held-out domain evaluation requires",
                                    "explicit exchangeability and no known grouped",
                                    "or chronological partition."
                                )
                            ))
                        }
                        
                        if (is.null(source)) {
                            return(unavailable(
                                "unavailable",
                                "Individual source predictor observations required."
                            ))
                        }
                        
                        ns <- nrow(source)
                        nt <- nrow(target)
                        
                        if (ns < 4L || nt < 4L) {
                            return(unavailable(
                                "unavailable",
                                "At least four observations per domain are required."
                            ))
                        }
                        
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
                        
                        set.seed(
                            2001L,
                            kind = "L'Ecuyer-CMRG",
                            normal.kind = "Inversion",
                            sample.kind = "Rejection"
                        )
                        
                        si <- sample.int(ns, floor(ns / 2))
                        ti <- sample.int(nt, floor(nt / 2))
                        
                        se <- setdiff(seq_len(ns), si)
                        te <- setdiff(seq_len(nt), ti)
                        
                        tryCatch({
                            
                            training <- rbind(
                                source[si, , drop = FALSE],
                                target[ti, , drop = FALSE]
                            )
                            
                            center <- colMeans(training)
                            
                            scale <- apply(training, 2L, stats::sd)
                            
                            if (any(!is.finite(center)) ||
                                any(!is.finite(scale))) {
                                rs_d3_stop("Domain preprocessing numerical failure.")
                            }
                            
                            usable <- scale > 0
                            
                            score <- function(x, weight, midpoint) {
                                
                                if (!any(usable)) {
                                    return(rep(0, nrow(x)))
                                }
                                
                                z <- sweep(
                                    sweep(
                                        x[, usable, drop = FALSE],
                                        2L, center[usable], "-"
                                    ),
                                    2L, scale[usable], "/"
                                )
                                
                                result <- drop(
                                    sweep(z, 2L, midpoint, "-") %*% weight
                                )
                                
                                if (any(!is.finite(result))) {
                                    rs_d3_stop("Nonfinite domain-classification score.")
                                }
                                
                                result
                            }
                            
                            if (any(usable)) {
                                
                                st <- sweep(
                                    sweep(
                                        source[si, usable, drop = FALSE],
                                        2L, center[usable], "-"
                                    ),
                                    2L, scale[usable], "/"
                                )
                                
                                tt <- sweep(
                                    sweep(
                                        target[ti, usable, drop = FALSE],
                                        2L, center[usable], "-"
                                    ),
                                    2L, scale[usable], "/"
                                )
                                
                                a <- colMeans(st)
                                b <- colMeans(tt)
                                
                                weight <- b - a
                                midpoint <- (a + b) / 2
                                
                            } else {
                                
                                weight <- midpoint <- numeric()
                            }
                            
                            sscore <- score(
                                source[se, , drop = FALSE],
                                weight, midpoint
                            )
                            
                            tscore <- score(
                                target[te, , drop = FALSE],
                                weight, midpoint
                            )
                            
                            # A score of zero is assigned to the source class.
                            
                            specificity <- mean(sscore <= 0)
                            sensitivity <- mean(tscore > 0)
                            
                            ranks <- rank(
                                c(sscore, tscore),
                                ties.method = "average"
                            )
                            
                            n0 <- length(sscore)
                            n1 <- length(tscore)
                            
                            auc <- (
                                sum(ranks[n0 + seq_len(n1)]) -
                                    n1 * (n1 + 1) / 2
                            ) / (n0 * n1)
                            
                            list(
                                status = "available",
                                reason = "",
                                method = "Training-standardized nearest-centroid linear score",
                                seed = 2001L,
                                rng_kind = "L'Ecuyer-CMRG",
                                class_proportions = c(
                                    source = ns / (ns + nt),
                                    target = nt / (ns + nt)
                                ),
                                fitting_class_proportions = c(
                                    source = length(si) / (length(si) + length(ti)),
                                    target = length(ti) / (length(si) + length(ti))
                                ),
                                evaluation_class_proportions = c(
                                    source = n0 / (n0 + n1),
                                    target = n1 / (n0 + n1)
                                ),
                                training = list(
                                    source = sid[si],
                                    target = tid[ti]
                                ),
                                evaluation = list(
                                    source = sid[se],
                                    target = tid[te]
                                ),
                                preprocessing = list(
                                    center = center,
                                    scale = scale,
                                    included = names(scale)[usable],
                                    excluded_constant = names(scale)[!usable],
                                    weights = weight,
                                    midpoint = midpoint
                                ),
                                scores = list(
                                    source = stats::setNames(sscore, sid[se]),
                                    target = stats::setNames(tscore, tid[te])
                                ),
                                metrics = c(
                                    accuracy = (
                                        sum(sscore <= 0) + sum(tscore > 0)
                                    ) / (n0 + n1),
                                    balanced_accuracy = (
                                        sensitivity + specificity
                                    ) / 2,
                                    target_sensitivity = sensitivity,
                                    source_specificity = specificity,
                                    AUC = auc
                                ),
                                limitations = c(
                                    "Single stratified held-out split.",
                                    "Equal class weighting in decision boundary.",
                                    "Balanced accuracy is mean class recall.",
                                    "AUC uses average ranks for ties.",
                                    "Linear distinguishability, not conditional-response change.",
                                    "No model-updating recommendation."
                                )
                            )
                            
                        }, error = function(e) {
                            unavailable(
                                "numerical_failure",
                                conditionMessage(e)
                            )
                        })
                    }
rs_shift <-
function(
        source_x = NULL,
        target_x,
        source_y = NULL,
        target_y = NULL,
        source_model = NULL,
        source_summary = NULL,
        fit = NULL,
        source_ids = NULL,
        target_ids = NULL,
        source_assessment = NULL,
        target_assessment = NULL,
        source_role = c(
            "unspecified", "training", "independent_assessment"
        ),
        target_role = c(
            "unspecified", "independent_assessment"
        ),
        source_groups = NULL,
        target_groups = NULL,
        group_levels = NULL,
        min_group = 5L,
        quantiles = c(.05, .25, .5, .75, .95),
        domain = FALSE,
        domain_exchangeable = FALSE,
        plot_predictors = NULL,
        source_provenance = "User-supplied source information",
        target_provenance = "User-supplied target information"
                    ) {
                        
                        source_role <- match.arg(source_role)
                        target_role <- match.arg(target_role)
                        
                        rs_d3_string(source_provenance, "source provenance")
                        rs_d3_string(target_provenance, "target provenance")
                        
                        rs_d3_scalar(min_group, "minimum subgroup information")
                        
                        if (min_group < 2 ||
                            min_group != floor(min_group)) {
                            rs_d3_stop("min_group must be an integer >= 2.")
                        }
                        
                        if (!is.numeric(quantiles) ||
                            !is.null(dim(quantiles)) ||
                            length(quantiles) < 2L ||
                            any(!is.finite(quantiles)) ||
                            any(quantiles <= 0 | quantiles >= 1) ||
                            anyDuplicated(quantiles)) {
                            rs_d3_stop("Supply distinct quantile probabilities inside (0,1).")
                        }
                        
                        quantiles <- sort(quantiles)
                        
                        if (!is.logical(domain) ||
                            length(domain) != 1L ||
                            is.na(domain) ||
                            !is.logical(domain_exchangeable) ||
                            length(domain_exchangeable) != 1L ||
                            is.na(domain_exchangeable)) {
                            rs_d3_stop("Invalid domain-classification configuration.")
                        }
                        
                        if (inherits(source_x, "ridge_source_model")) {
                            
                            if (!is.null(source_model)) {
                                rs_d3_stop("Ambiguous source-model inputs.")
                            }
                            
                            source_model <- source_x
                            source_x <- NULL
                        }
                        
                        if (!is.null(source_model) &&
                            !inherits(source_model, "ridge_source_model")) {
                            rs_d3_stop("Use an authenticated D2 source-model representation.")
                        }
                        
                        if (!is.null(fit) &&
                            !inherits(fit, "ridge_shift")) {
                            rs_d3_stop("fit must be one existing ridgeShift fitted object.")
                        }
                        
                        if (!is.null(fit) && !is.null(source_model)) {
                            rs_d3_stop(
                                "Use either a fixed source model or an existing fit."
                            )
                        }
                        
                        object <- source_model
                        beta <- NULL
                        model_provenance <- NULL
                        fitted_design <- FALSE
                        statistics <- NULL
                        dependent <- FALSE
                        
                        if (!is.null(fit)) {
                            
                            if (inherits(fit, "ridge_d2_fit")) {
                                
                                object <- fit$d2$prediction_model
                                
                                model_provenance <- fit$d2$source
                                
                                configuration <- fit$d2$validation_configuration
                                
                                dependent <- !is.null(configuration) &&
                                    configuration$partition_mode != "ordinary"
                                
                            } else {
                                
                                model_provenance <- list(
                                    representation = "existing ridgeShift retention",
                                    candidate = "A",
                                    source_training_identity_verified = FALSE
                                )
                                
                                # Q7 configured validation can contain dependent data.
                                # Conservatively exclude random domain classification
                                # for configured legacy fits unless no Q7 record exists.
                                
                                dependent <- !is.null(fit$q7)
                            }
                            
                            if (!is.matrix(fit$coefficients) ||
                                !"A" %in% colnames(fit$coefficients)) {
                                rs_d3_stop("Unsupported retained-candidate structure.")
                            }
                            
                            retained <- fit$coefficients[, "A"]
                            
                            if (all(is.finite(retained))) {
                                beta <- retained
                            }
                            
                        } else if (!is.null(object)) {
                            
                            model_provenance <- summary(object)
                            
                            beta <- object$beta
                            
                            statistics <- if (is.null(source_x) && is.null(source_summary)) object$sufficient else NULL
                        }
                        
                        if (!is.null(source_summary) &&
                            !is.null(source_x)) {
                            rs_d3_stop("Choose source observations or source summaries.")
                        }
                        
                        if (!is.null(object)) {
                            
                            if (is.null(object$predictors)) {
                                rs_d3_stop("Named fitted predictor identities are required.")
                            }
                            
                            predictors <- object$predictors
                            
                            tx <- rs_d3_matrix(
                                rs_d2_design(object, target_x),
                                predictors
                            )
                            
                            if (is.null(source_x) &&
                                is.null(source_summary) &&
                                !is.null(object$data)) {
                                
                                if (!is.null(source_y)) {
                                    rs_d3_stop("Stored source outcomes cannot be replaced implicitly.")
                                }
                                
                                if (source_role == "independent_assessment") {
                                    rs_d3_stop(
                                        "Stored source training rows are not independent assessment."
                                    )
                                }
                                
                                source_x <- object$data$x
                                source_y <- object$data$y
                                
                                fitted_design <- TRUE
                                source_role <- "training"
                            }
                            
                            if (!is.null(statistics) &&
                                is.null(source_x) &&
                                is.null(source_summary)) {
                                
                                statistics <- rs_d2_statistics(
                                    statistics, predictors
                                )
                                
                                source_summary <- list(
                                    n = statistics$n,
                                    mean = statistics$x_mean,
                                    covariance = statistics$xx / (statistics$n - 1)
                                )
                                
                                if (source_role == "independent_assessment") {
                                    rs_d3_stop(
                                        "Stored training statistics are not independent assessment."
                                    )
                                }
                                
                                source_role <- "training"
                            }
                            
                            sx <- if (is.null(source_x)) {
                                NULL
                            } else if (fitted_design) {
                                rs_d3_matrix(source_x, predictors)
                            } else {
                                rs_d3_matrix(
                                    rs_d2_design(object, source_x),
                                    predictors
                                )
                            }
                            
                        } else {
                            
                            predictors <- if (!is.null(beta)) {
                                names(beta)[-1L]
                            } else if (!is.null(source_x)) {
                                colnames(rs_d3_matrix(source_x))
                            } else if (!is.null(source_summary)) {
                                names(source_summary$mean)
                            } else {
                                colnames(rs_d3_matrix(target_x))
                            }
                            
                            if (is.null(predictors) || !length(predictors)) {
                                rs_d3_stop("Named predictors are required.")
                            }
                            
                            rs_d2_ids(
                                predictors,
                                length(predictors),
                                "diagnostic predictors"
                            )
                            
                            tx <- rs_d3_matrix(target_x, predictors)
                            
                            sx <- if (is.null(source_x)) {
                                NULL
                            } else rs_d3_matrix(source_x, predictors)
                        }
                        
                        if (!is.null(beta)) {
                            
                            if (length(beta) != length(predictors) + 1L ||
                                !identical(
                                    names(beta),
                                    c("(Intercept)", predictors)
                                ) ||
                                any(!is.finite(beta))) {
                                rs_d3_stop("Retained coefficient identities are incompatible.")
                            }
                        }
                        
                        if (!is.null(source_summary) &&
                            !is.null(sx)) {
                            rs_d3_stop("Ambiguous source predictor information.")
                        }
                        
                        if (is.null(sx) && !is.null(source_y)) {
                            rs_d3_stop("Source outcomes require individual source rows.")
                        }
                        
                        ns <- if (is.null(sx)) 0L else nrow(sx)
                        nt <- nrow(tx)
                        
                        prediction_only <- !is.null(object) &&
                            identical(object$representation, "predictions")
                        
                        if (prediction_only) {
                            
                            rn <- rownames(tx)
                            
                            rs_d2_ids(
                                rn, nt,
                                "prediction-only target row identities"
                            )
                            
                            if (!is.null(target_ids) &&
                                !identical(target_ids, rn)) {
                                rs_d3_stop("Prediction-only IDs must match target row names.")
                            }
                            
                            target_ids <- rn
                            
                            if (!setequal(
                                target_ids, names(object$predictions)
                            )) {
                                rs_d3_stop("Prediction-only observations do not match stored IDs.")
                            }
                            
                            if (!is.null(target_y) &&
                                !identical(names(target_y), target_ids)) {
                                rs_d3_stop("Prediction-only response names must match row IDs.")
                            }
                        }
                        
                        sid <- if (is.null(sx)) {
                            
                            if (!is.null(source_ids) ||
                                !is.null(source_assessment)) {
                                rs_d3_stop("Source row identifiers require individual rows.")
                            }
                            
                            character()
                            
                        } else {
                            
                            rs_d3_ids(sx, source_ids, "S")
                        }
                        
                        tid <- rs_d3_ids(tx, target_ids, "T")
                        
                        sy <- rs_d3_response(
                            source_y, sid, "source responses"
                        )
                        
                        ty <- rs_d3_response(
                            target_y, tid, "target responses"
                        )
                        
                        sa <- if (ns) {
                            rs_d3_index(
                                source_assessment, ns, "source assessment"
                            )
                        } else integer()
                        
                        ta <- rs_d3_index(
                            target_assessment, nt, "target assessment"
                        )
                        
                        partition <- list(
                            source_assessment_ids = sid[sa],
                            target_assessment_ids = tid[ta],
                            target_adaptation_ids = character(),
                            source_role = source_role,
                            target_role = target_role,
                            fit_alignment = "not applicable",
                            assessment_identity = "caller supplied"
                        )
                        
                        if (!is.null(fit)) {
                            
                            ai <- rs_d3_index(
                                fit$adaptation, nt,
                                "existing adaptation partition"
                            )
                            
                            vi <- rs_d3_index(
                                fit$validation, nt,
                                "existing validation partition"
                            )
                            
                            if (length(intersect(ai, vi)) ||
                                !setequal(c(ai, vi), seq_len(nt))) {
                                rs_d3_stop("Existing fit partitions do not match target rows.")
                            }
                            
                            if (!is.null(target_assessment) &&
                                !identical(ta, vi)) {
                                rs_d3_stop("Use the existing fitted validation partition.")
                            }
                            
                            if (target_role == "independent_assessment") {
                                rs_d3_stop(
                                    "Selection-validation is not an independent final test."
                                )
                            }
                            
                            ta <- vi
                            
                            target_role <- "selection_validation"
                            
                            if (inherits(fit, "ridge_d2_fit")) {
                                
                                if (!identical(
                                    tid[ta], fit$d2$validation_ids
                                ) ||
                                !identical(
                                    tid[ai], fit$d2$adaptation_ids
                                )) {
                                    rs_d3_stop(
                                        "D2 fitted partition IDs disagree with supplied target IDs."
                                    )
                                }
                            }
                            
                            partition <- list(
                                source_assessment_ids = sid[sa],
                                target_assessment_ids = tid[ta],
                                target_adaptation_ids = tid[ai],
                                source_role = source_role,
                                target_role = target_role,
                                fit_alignment = "candidate A prediction check",
                                assessment_identity = paste(
                                    "Existing selection-validation partition.",
                                    "Not an independent final generalization assessment."
                                )
                            )
                        }
                        
                        sm <- if (!is.null(sx)) {
                            
                            rs_d3_moments(sx)
                            
                        } else if (!is.null(source_summary)) {
                            
                            rs_d3_source_summary(
                                source_summary, predictors
                            )
                            
                        } else {
                            
                            rs_d3_empty_moments(predictors)
                        }
                        
                        tm <- rs_d3_moments(tx)
                        
                        sp <- tp <- NULL
                        
                        if (prediction_only) {
                            
                            tp <- predict(object, ids = tid)
                            
                            # D2 prediction-only information cannot produce
                            # predictions for another source population.
                            
                        } else if (!is.null(beta)) {
                            
                            tp <- rs_d2_linear(tx, beta)
                            
                            if (!is.null(sx)) {
                                sp <- rs_d2_linear(sx, beta)
                            }
                        }
                        
                        if (!is.null(fit)) {
                            
                            if (is.null(tp) ||
                                !is.matrix(fit$validation_predictions) ||
                                !"A" %in% colnames(fit$validation_predictions) ||
                                !rs_d2_near(
                                    tp[ta],
                                    fit$validation_predictions[, "A"],
                                    tolerance = 1e-8
                                )) {
                                rs_d3_stop(
                                    "Candidate A predictions disagree with the existing fit."
                                )
                            }
                            
                            if (!is.null(ty)) {
                                
                                observed <- which(!is.na(ty[ta]))
                                
                                if (length(observed)) {
                                    
                                    actual_loss <- (
                                        ty[ta][observed] - tp[ta][observed]
                                    )^2
                                    
                                    reference_loss <- fit$validation_losses[
                                        observed, "A"
                                    ]
                                    
                                    if (!rs_d2_near(
                                        actual_loss,
                                        reference_loss,
                                        tolerance = 1e-8
                                    )) {
                                        rs_d3_stop(
                                            "Supplied validation losses disagree with the fitted record."
                                        )
                                    }
                                }
                            }
                        }
                        
                        location <- rs_d3_location(
                            sm, tm, predictors
                        )
                        
                        sq <- rs_d3_quantiles(
                            sx, quantiles, predictors
                        )
                        
                        tq <- rs_d3_quantiles(
                            tx, quantiles, predictors
                        )
                        
                        distribution <- list(
                            probabilities = quantiles,
                            source = sq,
                            target = tq,
                            difference = tq - sq,
                            status = if (is.null(sx)) "partial" else "available",
                            reason = if (is.null(sx)) {
                                "Source empirical quantiles cannot be recovered from moments."
                            } else ""
                        )
                        
                        dependence <- rs_d3_dependence(
                            sm, tm, predictors
                        )
                        
                        ranges <- rs_d3_ranges(
                            sx, tx, tid, quantiles
                        )
                        
                        distance <- rs_d3_distance(
                            sm, sx, tx, tid
                        )
                        
                        prediction <- rs_d3_predictions(
                            sp, tp, sm, tm, beta, quantiles
                        )
                        
                        source_performance <- rs_d3_performance(
                            if (is.null(sy)) NULL else sy[sa],
                            if (is.null(sp)) NULL else sp[sa],
                            sid[sa],
                            source_role
                        )
                        
                        if (is.null(sx) && !is.null(statistics)) {
                            
                            aggregate <- rs_d3_aggregate_performance(
                                statistics, beta
                            )
                            
                            if (!is.null(aggregate)) {
                                source_performance <- aggregate
                            }
                        }
                        
                        target_performance <- rs_d3_performance(
                            if (is.null(ty)) NULL else ty[ta],
                            if (is.null(tp)) NULL else tp[ta],
                            tid[ta],
                            target_role
                        )
                        
                        performance <- list(
                            source = source_performance,
                            target = target_performance,
                            difference = target_performance$metrics -
                                source_performance$metrics,
                            comparison_role = if (
                                identical(source_role, "independent_assessment") &&
                                identical(target_role, "independent_assessment")
                            ) {
                                "Caller-declared independent assessments"
                            } else {
                                paste(
                                    "Descriptive comparison only;",
                                    "training, unspecified or selection-validation",
                                    "performance is not a matched independent",
                                    "generalization-risk comparison."
                                )
                            },
                            residual_orientation = "observed minus predicted"
                        )
                        
                        subgroups <- rs_d3_subgroups(
                            sx, tx, sy, ty, sp, tp, sid, tid,
                            source_groups, target_groups,
                            group_levels, min_group,
                            sa, ta, source_role, target_role
                        )
                        
                        regions <- rs_d3_regions(
                            sx, tx, sp, tp, ty,
                            ta, tid, min_group
                        )
                        
                        domain_result <- rs_d3_domain(
                            sx, tx, sid, tid,
                            domain, domain_exchangeable,
                            dependent
                        )
                        
                        if (is.null(plot_predictors)) {
                            
                            plot_predictors <- predictors[
                                seq_len(min(3L, length(predictors)))
                            ]
                        }
                        
                        rs_d2_ids(
                            plot_predictors,
                            length(plot_predictors),
                            "selected empirical plot predictors"
                        )
                        
                        if (!all(plot_predictors %in% predictors)) {
                            rs_d3_stop("Unknown empirical plot predictors.")
                        }
                        
                        plot_data <- list(
                            
                            predictors = stats::setNames(
                                
                                lapply(plot_predictors, function(name) {
                                    
                                    list(
                                        source = if (is.null(sx)) {
                                            NULL
                                        } else sort(sx[, name]),
                                        target = sort(tx[, name])
                                    )
                                }),
                                
                                plot_predictors
                            ),
                            
                            predictions = list(
                                source = if (is.null(sp)) NULL else sort(sp),
                                target = if (is.null(tp)) NULL else sort(tp)
                            )
                        )
                        
                        available_location <- any(is.finite(
                            location$mean_difference
                        ))
                        
                        available_dispersion <- any(is.finite(
                            location$sd_ratio
                        ))
                        
                        location_state <- if (!available_location) {
                            "unavailable"
                        } else if (any(
                            location$location_status != "available"
                        )) {
                            "partial"
                        } else "available"
                        
                        dispersion_state <- if (!available_dispersion) {
                            "unavailable"
                        } else if (any(!is.finite(location$sd_ratio))) {
                            "partial"
                        } else "available"
                        
                        if (any(location$location_status == "numerical_failure")) {
                            location_state <- "numerical_failure"
                        }
                        
                        if (any(location$dispersion_status == "numerical_failure")) {
                            dispersion_state <- "numerical_failure"
                        }
                        
                        dependence_state <- if (
                            is.null(sm$covariance)
                        ) {
                            "unavailable"
                        } else if (!dependence$comparable_pairs) {
                            "partial"
                        } else if (
                            dependence$comparable_pairs <
                            dependence$possible_pairs
                        ) {
                            "partial"
                        } else "available"
                        
                        availability <- data.frame(
                            diagnostic = c(
                                "location",
                                "dispersion",
                                "empirical_distribution",
                                "dependence",
                                "marginal_extrapolation",
                                "multivariate_distance",
                                "prediction_distribution",
                                "source_performance",
                                "target_performance",
                                "subgroups",
                                "residual_regions",
                                "domain_distinguishability"
                            ),
                            status = c(
                                location_state,
                                dispersion_state,
                                distribution$status,
                                dependence_state,
                                ranges$status,
                                distance$status,
                                prediction$status,
                                source_performance$status,
                                target_performance$status,
                                subgroups$status,
                                regions$status,
                                domain_result$status
                            ),
                            reason = c(
                                "See predictor-level location statuses.",
                                "See predictor-level dispersion statuses.",
                                distribution$reason,
                                if (dependence_state == "available") {
                                    ""
                                } else {
                                    "Some or all source/target correlations are undefined."
                                },
                                ranges$reason,
                                distance$reason,
                                prediction$reason,
                                source_performance$reason,
                                target_performance$reason,
                                if (is.null(subgroups$reason)) {
                                    "See subgroup-specific information requirements."
                                } else subgroups$reason,
                                if (is.null(regions$reason)) {
                                    "See assessment-region sample counts."
                                } else regions$reason,
                                domain_result$reason
                            ),
                            stringsAsFactors = FALSE
                        )
                        
                        result <- list(
                            schema = 1L,
                            predictors = predictors,
                            sample_sizes = c(
                                source = sm$n,
                                target = tm$n,
                                source_assessment = length(sa),
                                target_assessment = length(ta)
                            ),
                            information = list(
                                source_rows = !is.null(sx),
                                source_summary = !is.null(source_summary),
                                source_covariance = !is.null(sm$covariance),
                                target_rows = TRUE,
                                source_predictions = !is.null(sp),
                                target_predictions = !is.null(tp),
                                source_responses = !is.null(sy),
                                target_responses = !is.null(ty),
                                prediction_only = prediction_only,
                                fixed_retained_model = !is.null(beta) || prediction_only,
                                predictor_space = if (
                                    !is.null(object) &&
                                    !is.null(object$schema)
                                ) {
                                    "Fitted D2 design matrix, including model transformations"
                                } else "Named numeric design predictors"
                            ),
                            provenance = list(
                                source = source_provenance,
                                target = target_provenance,
                                model = model_provenance,
                                source_summary_origin = sm$origin
                            ),
                            partition = partition,
                            missingness = list(
                                source_predictor_missing = 0L,
                                target_predictor_missing = 0L,
                                source_outcomes_missing = if (is.null(sy)) {
                                    NA_integer_
                                } else sum(is.na(sy)),
                                target_outcomes_missing = if (is.null(ty)) {
                                    NA_integer_
                                } else sum(is.na(ty)),
                                excluded_source_assessment_ids = sid[
                                    setdiff(seq_along(sid), sa)
                                ],
                                excluded_target_assessment_ids = tid[
                                    setdiff(seq_along(tid), ta)
                                ]
                            ),
                            availability = availability,
                            source_moments = sm,
                            target_moments = tm,
                            location = location,
                            distribution = distribution,
                            dependence = dependence,
                            ranges = ranges,
                            distance = distance,
                            predictions = prediction,
                            performance = performance,
                            subgroups = subgroups,
                            regions = regions,
                            domain = domain_result,
                            plot_data = plot_data,
                            definitions = list(
                                mean_difference = "Target mean minus source mean.",
                                standardization = "Source sample SD, divisor n - 1.",
                                dispersion_ratio = "Target sample SD / source sample SD.",
                                quantiles = "Empirical R type-7 quantiles.",
                                correlation_difference = "Target correlation minus source correlation.",
                                marginal_extrapolation = "Strictly outside observed source range.",
                                distance = "Source-standardized squared Mahalanobis distance.",
                                residual = "Observed minus predicted.",
                                prediction_function = "One unchanged source prediction function or Candidate A.",
                                loss = "Descriptive mean absolute and squared residuals.",
                                population_scope = paste(
                                    "Predictor and prediction distributions use all supplied",
                                    "rows; residual measures use declared assessment rows only."
                                ),
                                missing_predictors = "Rejected; no implicit imputation or row deletion."
                            ),
                            limitations = c(
                                "Observed distribution differences do not identify causal mechanisms.",
                                "Marginal range inclusion does not establish joint support.",
                                "Moment summaries do not determine empirical distributions.",
                                "Covariance distances are descriptive and have no universal cutoff.",
                                "Prediction shift does not establish conditional-response change.",
                                "Residual comparisons do not identify conditional-response change.",
                                "Caller declarations do not prove assessment independence.",
                                "Selection-validation outcomes are not an independent final test.",
                                "Subgroup and regional diagnostics are exploratory.",
                                "No automatic hypothesis tests or IID uncertainty estimates.",
                                "No automatic recalibration, model selection or refitting."
                            )
                        )
                        
                        class(result) <- "ridge_shift_diagnostic"
                        
                        result
                    }
summary.ridge_shift_diagnostic <-
function(object, ...) {
                        
                        list(
                            sample_sizes = object$sample_sizes,
                            information = object$information,
                            provenance = object$provenance,
                            partition = object$partition,
                            availability = object$availability,
                            missingness = object$missingness,
                            predictors = object$location,
                            correlation_discrepancy =
                                object$dependence$rms_off_diagonal_difference,
                            marginal_outside_fraction =
                                object$ranges$outside_fraction,
                            distance_status = object$distance$status,
                            prediction_comparison =
                                object$predictions$comparison,
                            performance = list(
                                source = object$performance$source$metrics,
                                target = object$performance$target$metrics,
                                comparison_role =
                                    object$performance$comparison_role
                            ),
                            subgroups = object$subgroups$groups,
                            domain = object$domain,
                            definitions = object$definitions,
                            limitations = object$limitations
                        )
                    }
print.ridge_shift_diagnostic <-
function(x, ...) {
                        
                        cat("\nridgeShift distribution-shift diagnostics\n")
                        
                        cat(
                            "Source observations:", x$sample_sizes["source"],
                            "\nTarget observations:", x$sample_sizes["target"],
                            "\n"
                        )
                        
                        cat(
                            "Target assessment role:",
                            x$partition$target_role,
                            "\n\n"
                        )
                        
                        print(
                            x$availability,
                            row.names = FALSE
                        )
                        
                        cat("\nPredictor location and dispersion:\n")
                        
                        print(
                            x$location[, c(
                                "predictor",
                                "mean_difference",
                                "standardized_mean_difference",
                                "sd_ratio"
                            )],
                            row.names = FALSE,
                            digits = 5
                        )
                        
                        cat("\nTarget performance:\n")
                        print(x$performance$target$metrics)
                        
                        cat(
                            "\nInterpretation: descriptive diagnostics;",
                            "no automatic shift classification or refitting.\n"
                        )
                        
                        invisible(x)
                    }
plot.ridge_shift_diagnostic <-
function (x, type = c("location", "dispersion", "distribution", 
    "correlation", "extrapolation", "predictions", "performance"), 
    predictor = NULL, ...) 
{
    type <- match.arg(type)
    old <- graphics::par(no.readonly = TRUE)
    
on.exit({
  graphics::par(old)

  graphics::par(
    ps = old$ps,
    cex = old$cex,
    mex = old$mex
  )

  graphics::par(
    mar = old$mar,
    oma = old$oma,
    mgp = old$mgp,
    tcl = old$tcl
  )
}, add = TRUE)

    ink <- "#29384D"
    blue <- "#365D88"
    orange <- "#B57643"
    light <- "#FFFFFF"
    missing_color <- "#E2E5E9"
    device_size <- grDevices::dev.size("in")
    if (length(device_size) != 2L || any(!is.finite(device_size)) || 
        any(device_size <= 0)) {
        stop("A valid graphics device is required.", call. = FALSE)
    }
    graphics::par(mfrow = c(1L, 1L), oma = rep(0, 4L), family = "sans", 
        font = 1L, font.axis = 1L, font.lab = 1L, font.main = 2L, 
        ps = 10, cex = 1, mex = 1, las = 1, bty = "l", mgp = c(2, 
            0.55, 0), tcl = -0.23, xpd = FALSE, col = ink, col.axis = ink, 
        col.lab = ink, col.main = ink, fg = ink)
    geometry <- new.env(parent = emptyenv())
    geometry$titles <- list()
    geometry$legends <- list()
    geometry$panels <- list()
    geometry$layout <- "single"
    geometry$device_size <- device_size
    panel <- function(bottom = 0.55, left = 0.58, top = 0.48, 
        right = 0.16, square = FALSE) {
        fin <- graphics::par("fin")
        if (any(!is.finite(fin)) || any(fin <= 0)) {
            fin <- device_size
        }
        point_size <- if (fin[1L] < 3.5 || fin[2L] < 2.7) {
            9
        }
        else if (fin[1L] >= 7 && fin[2L] >= 4) {
            11
        }
        else {
            10
        }
        graphics::par(ps = point_size, cex = 1, mex = 1, cex.axis = 0.85, 
            cex.lab = 0.9, cex.main = 1, mgp = c(2, 0.48, 0), 
            tcl = -0.22, pty = if (square) 
                "s"
            else "m")
        horizontal_budget <- max(0.05, fin[1L] * 0.55)
        vertical_budget <- max(0.05, fin[2L] * 0.62)
        horizontal <- c(left, right)
        vertical <- c(bottom, top)
        if (sum(horizontal) > horizontal_budget) {
            horizontal <- horizontal * horizontal_budget/sum(horizontal)
        }
        if (sum(vertical) > vertical_budget) {
            vertical <- vertical * vertical_budget/sum(vertical)
        }
        graphics::par(mai = c(vertical[1L], horizontal[1L], vertical[2L], 
            horizontal[2L]))
        invisible(fin)
    }
    figure_center <- function() {
        graphics::grconvertX(mean(graphics::par("fig")[1:2]), 
            from = "ndc", to = "user")
    }
    fitted_cex <- function(label, max_width, desired = 1, font = 1L) {
        if (!length(label)) 
            return(desired)
        width <- max(graphics::strwidth(label, units = "inches", 
            cex = desired, font = font))
        if (!is.finite(width) || width <= 0) {
            return(desired)
        }
        max(0.35, min(desired, desired * max_width/width))
    }
    heading <- function(label, line = 0.8, desired = 1, font = 2L) {
        fin <- graphics::par("fin")
        available_width <- 0.92 * fin[1L]
        size <- fitted_cex(label, max_width = available_width, 
            desired = desired, font = font)
        graphics::mtext(label, side = 3, line = line, at = figure_center(), 
            adj = 0.5, cex = size, font = font, col = ink)
        geometry$titles[[length(geometry$titles) + 1L]] <- list(label = label, 
            width = graphics::strwidth(label, units = "inches", 
                cex = size, font = font), available_width = available_width, 
            cex = size)
        invisible(size)
    }
    x_label <- function(label, line = 2) {
        size <- fitted_cex(label, max_width = 0.92 * graphics::par("fin")[1L], 
            desired = 0.88)
        graphics::mtext(label, side = 1, line = line, at = figure_center(), 
            adj = 0.5, cex = size, col = ink)
    }
    y_label <- function(label, line = 2) {
        size <- fitted_cex(label, max_width = 0.86 * graphics::par("fin")[2L], 
            desired = 0.88)
        graphics::mtext(label, side = 2, line = line, las = 0, 
            cex = size, col = ink)
    }
    record_panel <- function(name) {
        geometry$panels[[name]] <- list(usr = graphics::par("usr"), 
            pin = graphics::par("pin"), fin = graphics::par("fin"), 
            mai = graphics::par("mai"), fig = graphics::par("fig"))
    }
    finish <- function(result) {
        attr(result, "rs_d3_graphics") <- list(device_size = geometry$device_size, 
            layout = geometry$layout, titles = geometry$titles, 
            legends = geometry$legends, panels = geometry$panels)
        invisible(result)
    }
    margin_legend <- function(labels, colors, line_types = NULL, 
        fills = FALSE) {
        usr <- graphics::par("usr")
        pin <- graphics::par("pin")
        fin <- graphics::par("fin")
        x_center <- figure_center()
        units_per_inch_x <- diff(usr[1:2])/pin[1L]
        units_per_inch_y <- diff(usr[3:4])/pin[2L]
        anchor_y <- usr[4L] + 0.045 * units_per_inch_y
        legend_arguments <- list(x = x_center, y = anchor_y, 
            legend = labels, xjust = 0.5, yjust = 0, horiz = TRUE, 
            bty = "n", xpd = NA, text.col = ink, x.intersp = 0.55, 
            y.intersp = 0.9, cex = 0.82)
        if (fills) {
            legend_arguments$fill <- colors
            legend_arguments$border <- NA
        }
        else {
            legend_arguments$col <- colors
            legend_arguments$lwd <- 1.8
            legend_arguments$lty <- line_types
            legend_arguments$seg.len <- 1.7
        }
        measure <- function(arguments) {
            arguments$plot <- FALSE
            do.call(graphics::legend, arguments)
        }
        dimensions <- measure(legend_arguments)
        available_width <- 0.92 * fin[1L]
        actual_width <- dimensions$rect$w/units_per_inch_x
        if (is.finite(actual_width) && actual_width > available_width) {
            legend_arguments$cex <- legend_arguments$cex * available_width/actual_width
        }
        dimensions <- measure(legend_arguments)
        do.call(graphics::legend, legend_arguments)
        geometry$legends[[length(geometry$legends) + 1L]] <- list(labels = labels, 
            colors = colors, line_types = line_types, rectangle = dimensions$rect, 
            data_upper = usr[4L], lower = dimensions$rect$top - 
                dimensions$rect$h, width = dimensions$rect$w/units_per_inch_x, 
            available_width = available_width)
        invisible(TRUE)
    }
    selected_names <- function() {
        if (!is.null(predictor)) {
            rs_d3_string(predictor, "plot predictor")
            if (!predictor %in% x$predictors) {
                rs_d3_stop("Unknown predictor.")
            }
            return(predictor)
        }
        x$predictors[seq_len(min(20L, length(x$predictors)))]
    }
    display_names <- function(names, width, desired = 0.85) {
        labels <- names
        if (!length(labels)) {
            return(list(labels = labels, cex = desired))
        }
        for (k in c(24L, 18L, 14L, 10L, 8L)) {
            size <- fitted_cex(labels, max_width = width, desired = desired)
            if (size >= 0.7) 
                break
            labels <- abbreviate(names, minlength = k, strict = TRUE, 
                use.classes = TRUE)
            labels <- unname(labels)
        }
        list(labels = labels, cex = fitted_cex(labels, max_width = width, 
            desired = desired))
    }
    finite_range <- function(values, include_zero = FALSE, padding = 0.05) {
        values <- values[is.finite(values)]
        if (include_zero) {
            values <- c(0, values)
        }
        if (!length(values)) {
            return(c(-1, 1))
        }
        lim <- range(values)
        span <- diff(lim)
        if (!is.finite(span)) {
            stop("Numerical plotting range exceeds supported limits.", 
                call. = FALSE)
        }
        if (span == 0) {
            delta <- max(1e-08, abs(lim[1L]) * 0.04, if (lim[1L] == 
                0) 0.5 else 0)
            return(lim + c(-delta, delta))
        }
        result <- lim + c(-padding * span, padding * span)
        if (all(is.finite(result))) {
            result
        }
        else lim
    }
    unavailable <- function(reason) {
        panel(bottom = 0.2, left = 0.2, top = 0.42, right = 0.2)
        graphics::plot.new()
        graphics::plot.window(xlim = c(0, 1), ylim = c(0, 1), 
            xaxs = "i", yaxs = "i")
        heading("Diagnostic unavailable")
        width <- graphics::par("pin")[1L]
        approximate_chars <- max(16L, floor(width * 11))
        message <- paste(strwrap(reason, width = approximate_chars), 
            collapse = "\n")
        graphics::text(0.5, 0.5, message, cex = 0.85, col = ink)
        record_panel("unavailable")
        finish(list(type = type, available = FALSE, reason = reason))
    }
    compare_ecdf <- function(a, b, title, label) {
        if (is.null(a) || is.null(b) || !length(a) || !length(b)) {
            return(unavailable("Both empirical prediction or predictor samples are required."))
        }
        panel(bottom = 0.58, left = 0.62, top = 0.77, right = 0.16)
        limits <- finite_range(c(a, b), padding = 0.025)
        graphics::plot(stats::ecdf(a), xlim = limits, ylim = c(0, 
            1), verticals = TRUE, do.points = FALSE, col = blue, 
            lwd = 1.8, lty = 1, main = "", xlab = "", ylab = "", 
            yaxs = "i")
        graphics::plot(stats::ecdf(b), add = TRUE, verticals = TRUE, 
            do.points = FALSE, col = orange, lwd = 1.8, lty = 2)
        heading(title, line = 2.5)
        margin_legend(c("Source", "Target"), c(blue, orange), 
            line_types = c(1, 2))
        x_label(label)
        y_label("Empirical cumulative probability", line = 2.1)
        record_panel("ecdf")
        finish(list(type = type, available = TRUE, source_n = length(a), 
            target_n = length(b)))
    }
    if (type %in% c("location", "dispersion")) {
        nm <- selected_names()
        tab <- x$location[match(nm, x$location$predictor), , 
            drop = FALSE]
        values <- if (type == "location") {
            tab$standardized_mean_difference
        }
        else {
            z <- tab$sd_ratio
            z[!is.finite(z) | z <= 0] <- NA_real_
            log2(z)
        }
        usable <- is.finite(values)
        if (!any(usable)) {
            return(unavailable("No finite diagnostic values on this plotting scale."))
        }
        nm_used <- tab$predictor[usable]
        z <- values[usable]
        maximum_left <- min(1.65, 0.34 * device_size[1L])
        panel(bottom = if (type == "location") 0.85 else 0.57, left = maximum_left, top = 0.65, 
            right = 0.18)
        labels <- display_names(nm_used, width = max(0.12, graphics::par("mai")[2L] - 
            0.17))
        n <- length(z)
        limits <- finite_range(z, include_zero = TRUE, padding = 0.08)
        mids <- graphics::barplot(rev(z), horiz = TRUE, col = rev(ifelse(z >= 
            0, blue, orange)), border = NA, axes = FALSE, axisnames = FALSE, 
            space = 0.3, xlim = limits, main = "", xlab = "", 
            ylab = "")
        graphics::axis(1, cex.axis = 0.82)
        graphics::axis(2, at = mids, labels = rev(labels$labels), 
            las = 1, tick = FALSE, cex.axis = min(labels$cex, 
                if (n > 12L) 0.7 else 0.85))
        graphics::abline(v = 0, col = ink, lwd = 0.8)
        heading(if (type == "location") {
            "Predictor location"
        }
        else {
            "Predictor dispersion"
        }, line = 1.9)
        heading(if (type == "location") {
            paste0(sum(!usable), " undefined; ", n, " shown")
        }
        else {
            paste0(sum(!usable), " undefined or zero ratios; ", 
                n, " shown")
        }, line = 0.55, desired = 0.76, font = 1L)
        if (type == "location") {
            plan <- rs_m2_bottom_plan("Mean difference / source SD", extra_axis_gap = .10)
            b <- rs_m2_bounds()
            floor_y <- graphics::par("fig")[3L] * grDevices::dev.size("in")[2L]
            rs_m2_geometry("location title clearance", floor_y + .06,
                b["bottom"] - .30 - plan$extra_axis_gap - plan$label_height)
            rs_m2_geometry("location bottom reserve", plan$margin, graphics::par("mai")[1L])
            rs_m2_draw_bottom(plan)
        } else {
            x_label("log2(target SD / source SD)")
        }
        record_panel(type)
        return(finish(list(type = type, available = TRUE, predictor = nm_used, 
            values = z, excluded = tab$predictor[!usable])))
    }
    if (type == "distribution") {
        if (is.null(predictor)) {
            predictor <- names(x$plot_data$predictors)[1L]
        }
        if (length(predictor) != 1L || is.na(predictor) || !predictor %in% 
            names(x$plot_data$predictors)) {
            return(unavailable("Select a predictor retained in plot_predictors."))
        }
        z <- x$plot_data$predictors[[predictor]]
        return(compare_ecdf(z$source, z$target, "Empirical predictor distributions", 
            predictor))
    }
    if (type == "correlation") {
        nm <- selected_names()
        D <- x$dependence$difference[nm, nm, drop = FALSE]
        p <- length(nm)
        if (!any(is.finite(D))) {
            return(unavailable("Comparable predictor correlations are unavailable."))
        }
        panel(bottom = min(1.05, 0.23 * device_size[2L]), left = min(1.35, 
            0.31 * device_size[1L]), top = 0.76, right = 0.14, 
            square = TRUE)
        limit <- max(abs(D), na.rm = TRUE)
        if (limit == 0) {
            limit <- 1
        }
        colors <- (grDevices::colorRampPalette(c(blue, light, 
            orange)))(101L)
        breaks <- seq(-limit, limit, length.out = 102L)
        reversed <- rev(seq_len(p))
        rendered_matrix <- t(D[reversed, , drop = FALSE])
        cell_colors <- matrix(missing_color, p, p, dimnames = dimnames(D))
        finite <- is.finite(D)
        cell_colors[finite] <- colors[findInterval(D[finite], 
            breaks, all.inside = TRUE)]
        contrast_color <- function(background) {
            rgb <- grDevices::col2rgb(background)[, 1L]/255
            linear <- ifelse(rgb <= 0.04045, rgb/12.92, ((rgb + 
                0.055)/1.055)^2.4)
            luminance <- sum(c(0.2126, 0.7152, 0.0722) * linear)
            white_contrast <- 1.05/(luminance + 0.05)
            black_contrast <- (luminance + 0.05)/0.05
            if (white_contrast > black_contrast) {
                "#FFFFFF"
            }
            else {
                "#000000"
            }
        }
        annotation_colors <- matrix(vapply(as.vector(cell_colors), 
            contrast_color, character(1L)), nrow = p, ncol = p, 
            dimnames = dimnames(D))
        graphics::plot.new()
        graphics::plot.window(xlim = c(0.5, p + 0.5), ylim = c(0.5, 
            p + 0.5), xaxs = "i", yaxs = "i")
        for (i in seq_len(p)) {
            y <- p + 1L - i
            for (j in seq_len(p)) {
                graphics::rect(j - 0.5, y - 0.5, j + 0.5, y + 
                  0.5, col = cell_colors[i, j], border = NA)
            }
        }
        xl <- display_names(nm, width = max(0.15, graphics::par("mai")[1L] - 
            0.18), desired = 0.78)
        yl <- display_names(nm, width = max(0.15, graphics::par("mai")[2L] - 
            0.16), desired = 0.78)
        graphics::axis(1, at = seq_len(p), labels = xl$labels, 
            las = 2, cex.axis = xl$cex, tick = FALSE)
        graphics::axis(2, at = seq_len(p), labels = rev(yl$labels), 
            las = 1, cex.axis = yl$cex, tick = FALSE)
        annotation_values <- matrix(NA_character_, p, p, dimnames = dimnames(D))
        if (p <= 8L) {
            width <- graphics::par("pin")[1L]/p
            height <- graphics::par("pin")[2L]/p
            for (i in seq_len(p)) {
                for (j in seq_len(p)) {
                  label <- if (is.finite(D[i, j])) {
                    sprintf("%.2f", D[i, j])
                  }
                  else {
                    "NA"
                  }
                  size <- fitted_cex(label, max_width = 0.82 * 
                    width, desired = 0.85)
                  text_height <- graphics::strheight(label, units = "inches", 
                    cex = size)
                  if (text_height > 0.75 * height) {
                    size <- size * 0.75 * height/text_height
                  }
                  graphics::text(j, p + 1L - i, label, cex = size, 
                    col = annotation_colors[i, j])
                  annotation_values[i, j] <- label
                }
            }
        }
        graphics::box(col = ink, lwd = 0.7)
        heading("Correlation differences", line = 2.5)
        heading("Target minus source", line = 1.35, desired = 0.77, 
            font = 1L)
        scale_text <- paste0("Blue ", formatC(-limit, digits = 2, 
            format = "f"), "  |  White 0  |  Brown +", formatC(limit, 
            digits = 2, format = "f"))
        heading(scale_text, line = 0.15, desired = 0.72, font = 1L)
        record_panel("correlation")
        result <- finish(list(type = type, available = TRUE, 
            matrix = D, rendered_matrix = rendered_matrix, x_labels = nm, 
            y_labels = rev(nm)))
        details <- attr(result, "rs_d3_graphics")
        details$cell_colors <- cell_colors
        details$annotation_colors <- annotation_colors
        details$annotation_values <- annotation_values
        details$color_limit <- limit
        details$color_palette <- colors
        attr(result, "rs_d3_graphics") <- details
        return(invisible(result))
    }
    if (type == "extrapolation") {
        if (x$ranges$status != "available") {
            return(unavailable(x$ranges$reason))
        }
        nm <- selected_names()
        tab <- x$ranges$predictors[match(nm, x$ranges$predictors$predictor), 
            , drop = FALSE]
        values <- 100 * rbind(below = tab$below_min_n/x$sample_sizes["target"], 
            above = tab$above_max_n/x$sample_sizes["target"])
        panel(bottom = 0.55, left = min(1.6, 0.34 * device_size[1L]), 
            top = 0.92, right = 0.18)
        labels <- display_names(nm, width = max(0.12, graphics::par("mai")[2L] - 
            0.17))
        mids <- graphics::barplot(values[, rev(seq_len(ncol(values))), 
            drop = FALSE], horiz = TRUE, col = c(blue, orange), 
            border = NA, axes = FALSE, axisnames = FALSE, space = 0.34, 
            xlim = c(0, 100), xaxs = "i", main = "", xlab = "", 
            ylab = "")
        graphics::axis(1, at = seq(0, 100, 20), cex.axis = 0.8)
        graphics::axis(2, at = mids, labels = rev(labels$labels), 
            tick = FALSE, las = 1, cex.axis = labels$cex)
        heading("Marginal extrapolation", line = 3.15)
        heading(sprintf("%.1f%% outside at least one source range", 
            100 * x$ranges$outside_fraction), line = 1.95, desired = 0.77, 
            font = 1L)
        margin_legend(labels = c("Below minimum", "Above maximum"), 
            colors = c(blue, orange), fills = TRUE)
        x_label("Target observations outside range (%)")
        record_panel("extrapolation")
        return(finish(list(type = type, available = TRUE, values = values, 
            predictors = nm)))
    }
    if (type == "predictions") {
        return(compare_ecdf(x$plot_data$predictions$source, x$plot_data$predictions$target, 
            "Fixed-model prediction distributions", "Source-model prediction"))
    }
    z <- x$performance$target$observations
    if (is.null(z) || !nrow(z)) {
        return(unavailable(x$performance$target$reason))
    }
    wide <- device_size[1L] >= 7 && device_size[1L]/device_size[2L] >= 
        1.3
    geometry$layout <- if (wide) {
        "side_by_side"
    }
    else {
        "vertical"
    }
    graphics::par(mfrow = if (wide) {
        c(1L, 2L)
    }
    else {
        c(2L, 1L)
    }, oma = rep(0, 4L))
    panel(bottom = 0.49, left = 0.55, top = 0.36, right = 0.16, 
        square = TRUE)
    limits <- finite_range(c(z$observed, z$predicted), padding = 0.06)
    point_color <- grDevices::adjustcolor(blue, alpha.f = 0.65)
    graphics::plot(z$predicted, z$observed, xlim = limits, ylim = limits, 
        xaxs = "i", yaxs = "i", pch = 16, cex = 0.65, col = point_color, 
        main = "", xlab = "", ylab = "")
    graphics::abline(a = 0, b = 1, col = ink, lty = 2, lwd = 0.9)
    heading("Observed vs. predicted", line = 0.45)
    x_label("Predicted", line = 1.75)
    y_label("Observed", line = 1.85)
    record_panel("observed_predicted")
    panel(bottom = 0.49, left = 0.62, top = 0.36, right = 0.16, 
        square = FALSE)
    residual_limits <- finite_range(z$residual, include_zero = TRUE, 
        padding = 0.06)
    graphics::plot(z$predicted, z$residual, xlim = finite_range(z$predicted, 
        padding = 0.05), ylim = residual_limits, xaxs = "i", 
        yaxs = "i", pch = 16, cex = 0.65, col = point_color, 
        main = "", xlab = "", ylab = "")
    graphics::abline(h = 0, col = ink, lty = 2, lwd = 0.9)
    heading("Assessment residuals", line = 0.45)
    x_label("Predicted", line = 1.75)
    y_label("Observed - predicted", line = 1.95)
    record_panel("residuals")
    finish(list(type = type, available = TRUE, assessment_ids = z$id, 
        residuals = z$residual))
}
rs_report <-
function(
        fit = NULL,
        profile = NULL,
        comparison = NULL,
        digits = 5L,
        display = interactive(),
        plots = interactive(),
        stability = NULL
                    ) {
                        
                        if (!inherits(fit, "ridge_shift_diagnostic")) {
                            
                            return(rs_d3_original_report(
                                fit, profile, comparison,
                                digits, display, plots, stability
                            ))
                        }
                        
                        existing <- NULL
                        
                        if (!is.null(profile) ||
                            !is.null(comparison) ||
                            !is.null(stability)) {
                            
                            existing <- rs_d3_original_report(
                                NULL, profile, comparison,
                                digits, display, plots, stability
                            )
                        }
                        
                        if (isTRUE(display)) print(fit)
                        
                        if (isTRUE(plots)) {
                            graphics::plot(fit)
                        }
                        
                        invisible(list(
                            existing = existing,
                            shift = summary(fit)
                        ))
                    }
rs_audit <-
function(
        fit = NULL,
        profile = NULL,
        comparison = NULL,
        seed = NULL,
        stability = NULL
                    ) {
                        
                        if (!inherits(fit, "ridge_shift_diagnostic")) {
                            
                            return(rs_d3_original_audit(
                                fit, profile, comparison,
                                seed, stability
                            ))
                        }
                        
                        if (!is.null(seed)) {
                            
                            rs_d3_scalar(seed, "audit seed")
                            
                            stopifnot(
                                seed >= 0,
                                seed == floor(seed),
                                seed <= .Machine$integer.max
                            )
                        }
                        
                        existing <- NULL
                        
                        if (!is.null(profile) ||
                            !is.null(comparison) ||
                            !is.null(stability)) {
                            
                            existing <- rs_d3_original_audit(
                                NULL, profile, comparison,
                                seed, stability
                            )
                        }
                        
                        structure(
                            list(
                                metadata = list(
                                    package = "ridgeShift",
                                    package_version = as.character(
                                        getNamespaceVersion("ridgeShift")
                                    ),
                                    diagnostic_schema = fit$schema,
                                    declared_seed = seed,
                                    seed_verified = FALSE
                                ),
                                existing = existing,
                                shift = summary(fit),
                                range_contributors = fit$ranges$contributors,
                                subgroup_assignment = list(
                                    source = fit$subgroups$source_assignment,
                                    target = fit$subgroups$target_assignment
                                ),
                                regional_diagnostics = fit$regions,
                                limitations = fit$limitations
                            ),
                            class = "ridge_shift_audit"
                        )
                    }
