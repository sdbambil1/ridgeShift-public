

# Sequential Gaussian model maintenance.
# Existing D1-D3 production files remain unchanged.

rs_d4_previous_stability <- rs_stability
rs_d4_previous_report <- rs_report
rs_d4_previous_audit <- rs_audit

rs_d4_stop <- function(...) {
    stop(..., call. = FALSE)
}

rs_d4_require <- function(ok, message) {
    if (!isTRUE(ok)) rs_d4_stop(message)
    invisible(TRUE)
}

rs_d4_scalar <- function(x, name, minimum = -Inf) {
    rs_d4_require(
        is.numeric(x) && length(x) == 1L &&
        is.finite(x) && x >= minimum,
        paste("Invalid", name)
    )
    invisible(TRUE)
}

rs_d4_flag <- function(x, name) {
    rs_d4_require(
        is.logical(x) && length(x) == 1L && !is.na(x),
        paste("Invalid", name)
    )
}

rs_d4_time <- function(x, dates, name) {

    rs_d4_require(
        if (dates) inherits(x, "Date") else
            is.numeric(x) && !inherits(x, "POSIXt") &&
            !inherits(x, "Date"),
        paste("Inconsistent time units:", name)
    )

    z <- as.numeric(x)

    rs_d4_require(
        !anyNA(z) && all(is.finite(z)),
        paste("Missing or invalid availability dates:", name)
    )

    z
}

rs_d4_metadata <- function(meta, n, dates, name) {

    fields <- c(
        "id", "observation",
        "predictor_available", "response_available"
    )

    rs_d4_require(
        is.data.frame(meta) &&
        nrow(meta) == n &&
        all(fields %in% names(meta)) &&
        !anyDuplicated(names(meta)),
        paste("Incomplete", name, "metadata.")
    )

    m <- meta[, fields, drop = FALSE]

    m$id <- as.character(m$id)

    rs_d4_require(
        !anyNA(m$id) && all(nzchar(m$id)) &&
        !anyDuplicated(m$id),
        paste("Duplicate or invalid", name, "observation identities.")
    )

    for (f in fields[-1L]) {
        m[[f]] <- rs_d4_time(m[[f]], dates, f)
    }

    rs_d4_require(
        !is.unsorted(m$observation),
        paste(name, "observations must be supplied in chronological order.")
    )

    rs_d4_require(
        all(m$predictor_available >= m$observation) &&
        all(m$response_available >= m$observation),
        paste("Invalid observation/availability ordering:", name)
    )

    rownames(m) <- NULL

    m
}

rs_d4_schedule <- function(schedule, dates, window, lookback, start) {

    required <- c(
        "period", "decision", "deployment",
        "assessment_start", "assessment_end",
        "assessment_date", "allocation"
    )

    if (window == "fixed") {
        required <- c(required, "window_start", "window_end")
    }

    rs_d4_require(
        is.data.frame(schedule) &&
        nrow(schedule) > 0L &&
        all(required %in% names(schedule)) &&
        !anyDuplicated(names(schedule)),
        "Invalid or incomplete maintenance schedule."
    )

    s <- schedule[, required, drop = FALSE]

    s$period <- as.character(s$period)

    rs_d4_require(
        !anyNA(s$period) && all(nzchar(s$period)) &&
        !anyDuplicated(s$period),
        "Ambiguous maintenance-period identities."
    )

    for (f in setdiff(required, c("period", "allocation"))) {
        s[[f]] <- rs_d4_time(s[[f]], dates, f)
    }

    rs_d4_require(
        is.numeric(s$allocation) &&
        all(is.finite(s$allocation)) &&
        all(s$allocation > 0 & s$allocation < 1),
        "Allocations must be strictly between zero and one."
    )

    rs_d4_require(
        all(diff(s$decision) > 0) &&
        all(s$deployment >= s$decision) &&
        all(s$assessment_start > s$decision) &&
        all(s$assessment_start >= s$deployment) &&
        all(s$assessment_end >= s$assessment_start) &&
        all(s$assessment_date >= s$assessment_end),
        "Invalid decision, deployment or assessment chronology."
    )

    if (nrow(s) > 1L) {

        rs_d4_require(
            all(head(s$deployment, -1L) <= tail(s$decision, -1L)),
            "A preceding deployment occurs after the next decision."
        )
    }

    if (window == "rolling") {

        rs_d4_scalar(lookback, "rolling lookback")

        rs_d4_require(
            lookback > 0 && is.null(start),
            "Rolling windows require a positive lookback only."
        )

        s$window_start <- s$decision - lookback
        s$window_end <- s$decision

    } else if (window == "expanding") {

        rs_d4_require(
            length(start) == 1L && is.null(lookback),
            "Expanding windows require one explicit start."
        )

        s$window_start <- rs_d4_time(start, dates, "expanding start")
        s$window_end <- s$decision

    } else {

        rs_d4_require(
            is.null(lookback) && is.null(start),
            "Fixed windows use the explicitly supplied window bounds."
        )
    }

    rs_d4_require(
        all(s$window_start <= s$window_end) &&
        all(s$window_end <= s$decision),
        "A maintenance window contains future observations."
    )

    rownames(s) <- NULL

    s
}

# Deterministic historical tuning plan.
# Every inner assessment origin has at least two strictly
# earlier training rows with mature labels and predictors.
# No random folds or automatic optimization of window lengths.

rs_d4_plan <- function(m, folds = 5L) {

    if (nrow(m) < 4L) return(NULL)

    ready <- pmax(
        m$predictor_available,
        m$response_available
    )

    origins <- sort(unique(
        m$observation[
            m$predictor_available <= m$observation
        ]
    ))

    origins <- origins[
        origins > sort(ready)[2L]
    ]

    if (length(origins) < 2L) return(NULL)

    if (length(origins) > folds) {

        take <- unique(as.integer(round(seq(
            1, length(origins), length.out = folds
        ))))

        origins <- origins[take]
    }

    splits <- lapply(origins, function(origin) {

        list(
            train = which(
                m$observation < origin &
                m$response_available < origin &
                m$predictor_available < origin
            ),
            assess = which(
                m$observation == origin &
                m$predictor_available <= origin
            )
        )
    })

    splits <- Filter(
        function(z) length(z$train) >= 2L && length(z$assess) >= 1L,
        splits
    )

    if (length(splits) < 2L) return(NULL)

    rs_q7_q4$make_plan(
        ids = m$id,
        splits = splits,
        method = "expanding",
        time = m$observation,
        decision_time = pmax(
            m$observation, m$predictor_available
        ),
        label_available = m$response_available,
        predictor_available = m$predictor_available,
        gap = 0,
        metadata = list(
            construction = "D4 historical information-availability plan",
            maximum_origins = folds,
            origins = origins,
            aggregation = "assessment-occurrence weighted MSE"
        )
    )
}

rs_d4_window <- function(m, s, window) {

    left <- if (window == "rolling") {

        m$observation > s$window_start

    } else {

        m$observation >= s$window_start
    }

    which(
        left & m$observation <= s$window_end
    )
}

rs_d4_rows <- function(x, m, i) {

    z <- x[i, , drop = FALSE]

    rownames(z) <- m$id[i]

    z
}

rs_d4_responses <- function(y, m, i) {

    z <- y[i]

    rs_d4_require(
        all(is.finite(z)),
        "A response declared available is missing or nonfinite."
    )

    stats::setNames(as.numeric(z), m$id[i])
}

rs_d4_metrics <- function(residual, ids = character()) {

    residual <- residual[is.finite(residual)]

    if (!length(residual)) {

        return(c(
            n = 0,
            mean_residual = NA_real_,
            MAE = NA_real_,
            MSE = NA_real_,
            RMSE = NA_real_
        ))
    }

    rs_d4_require(
        all(is.finite(residual^2)),
        "Nonfinite assessment squared error."
    )

    mse <- mean(residual^2)

    c(
        n = length(residual),
        mean_residual = mean(residual),
        MAE = mean(abs(residual)),
        MSE = mse,
        RMSE = sqrt(mse)
    )
}

rs_d4_state <- function(model, id, available, seen = character(),
                        offset = 0, parent = NA_character_,
                        candidate = "original", training_ids = character()) {

    list(
        model = model,
        id = id,
        available = available,
        seen = seen,
        offset = offset,
        parent = parent,
        candidate = candidate,
        training_ids = training_ids
    )
}

rs_d4_model_record <- function(state) {

    model <- state$model

    list(
        id = state$id,
        parent = state$parent,
        candidate = state$candidate,
        available = state$available,
        coefficients = model$beta,
        prediction_offset = state$offset,
        prediction_ids = if (
            identical(model$representation, "predictions")
        ) names(model$predictions) else character(),
        training_ids = state$training_ids,
        information_used_ids = state$seen,
        representation = model$representation,
        source_information = summary(model),
        transformation = if (!is.null(model$schema)) list(
            required_variables = model$schema$required_variables,
            terms = paste(deparse(model$schema$terms), collapse = " "),
            contrasts = model$schema$contrasts,
            xlevels = model$schema$xlevels
        ) else NULL
    )
}

rs_d4_prediction_model <- function(state, ids, at, prediction_available) {

    model <- state$model

    if (model$representation != "predictions") return(model)

    valid <- ids %in% names(model$predictions) &
        ids %in% names(prediction_available)

    if (any(valid)) {
        valid[valid] <- prediction_available[ids[valid]] <=
            rep_len(at, length(ids))[valid]
    }

    if (!all(valid)) return(NULL)

    model$predictions <- model$predictions[ids] + state$offset

    model
}

rs_d4_predict <- function(state, x, ids, at, prediction_available) {

    result <- rep(NA_real_, length(ids))

    if (is.null(state) || !length(ids)) return(result)

    model <- state$model

    if (model$representation == "predictions") {

        valid <- ids %in% names(model$predictions) &
            ids %in% names(prediction_available)

        if (any(valid)) {

            valid[valid] <- prediction_available[ids[valid]] <=
                rep_len(at, length(ids))[valid]
        }

        if (any(valid)) {
            result[valid] <- unname(
                model$predictions[ids[valid]] + state$offset
            )
        }

        return(result)
    }

    as.numeric(stats::predict(model, newdata = x))
}

rs_d4_candidate_model <- function(ref, fit, candidate, period_index,
                                   decision, meta, adaptation_ids,
                                   validation_ids) {

    if (is.na(candidate)) return(NULL)

    if (candidate == "A") return(ref)

    model <- ref$model

    used <- unique(c(
        ref$seen,
        adaptation_ids,
        validation_ids
    ))

    id <- sprintf("P%04d-%s", period_index, candidate)

    training_ids <- switch(
        EXPR = candidate,
        B = unique(c(ref$training_ids, adaptation_ids)),
        C = ref$training_ids,
        D = unique(c(ref$training_ids, adaptation_ids)),
        E = adaptation_ids
    )

    if (model$representation == "predictions" && candidate == "B") {

        return(rs_d4_state(
            model = model,
            id = id,
            available = decision,
            seen = used,
            offset = ref$offset + fit$d2$recalibration_offset,
            parent = ref$id,
            candidate = candidate,
            training_ids = training_ids
        ))
    }

    beta <- fit$coefficients[, candidate]

    rs_d4_require(
        all(is.finite(beta)),
        "Cannot construct a deployed model from unavailable coefficients."
    )

    updated <- rs_source_model(
        coefficients = stats::setNames(
            beta[-1L], model$predictors
        ),
        intercept = unname(beta[1L]),
        lambda = if (
            is.finite(fit$selected_penalties[candidate])
        ) unname(fit$selected_penalties[candidate]) else NULL,
        provenance = paste(
            "D4 derived model", id,
            "from reference", ref$id
        )
    )

    # Preserve the actual D2 design transformation.
    # Do not inherit source rows, sufficient statistics,
    # or coefficient paths for a newly fitted deployment.

    updated$schema <- model$schema

    updated$verification <- "derived_from_verified_D4_fit"

    updated$fitting$derived_candidate <- candidate

    rs_d4_state(
        model = updated,
        id = id,
        available = decision,
        seen = used,
        parent = ref$id,
        candidate = candidate,
        training_ids = training_ids
    )
}

rs_d4_empty_candidates <- function(model, reason,
                                     retention_available = NA) {

    caps <- model$capabilities

    eligibility <- c(
        A = retention_available,
        B = NA,
        C = if (isTRUE(caps[["retune"]])) NA else FALSE,
        D = if (isTRUE(caps[["pooled_cv"]])) NA else FALSE,
        E = NA
    )

    status <- ifelse(
        is.na(eligibility),
        "missing_eligibility_information",
        ifelse(
            eligibility,
            "available_not_fitted",
            "structurally_unavailable"
        )
    )

    data.frame(
        candidate = LETTERS[1:5],
        eligible = unname(eligibility),
        available = rep(FALSE, 5L),
        status = unname(status),
        reason = rep(reason, 5L),
        validation_mse = rep(NA_real_, 5L),
        penalty = rep(NA_real_, 5L),
        stringsAsFactors = FALSE
    )
}

rs_d4_decision_diagnostic <- function(
    original, ref, x, y, m, known, previous_known,
    cutoff, diagnostic, prediction_available, source_meta
) {

    if (diagnostic == "none") {

        return(list(
            status = "not_requested",
            summary = NULL,
            target_ids = character()
        ))
    }

    if (!length(known)) {

        return(list(
            status = "unavailable",
            reason = "No available target predictors.",
            summary = NULL,
            target_ids = character()
        ))
    }

    xx <- rs_d4_rows(x, m, known)

    yy <- rep(NA_real_, length(known))

    observed <- m$response_available[known] <= cutoff

    if (any(observed)) {
        yy[observed] <- rs_d4_responses(
            y, m, known[observed]
        )
    }

    names(yy) <- m$id[known]

    reference <- if (diagnostic == "original") original else ref

    model <- rs_d4_prediction_model(
        reference,
        m$id[known],
        cutoff,
        prediction_available
    )

    reference_ids <- NULL
    reference_x <- NULL

    if (diagnostic == "recent") {

        if (!length(previous_known)) {

            return(list(
                status = "unavailable",
                reason = "No preceding predictor window.",
                summary = NULL,
                target_ids = m$id[known]
            ))
        }

        reference_x <- rs_d4_rows(x, m, previous_known)
        reference_ids <- m$id[previous_known]

    } else if (!is.null(model) && !is.null(model$data)) {

        reference_ids <- source_meta$id
    }

    if (is.null(model)) {

        xx <- rs_d2_design(reference$model, xx)

        if (!is.null(reference_x)) {
            reference_x <- rs_d2_design(
                reference$model, reference_x
            )
        }
    }

    obj <- rs_shift(
        source_x = reference_x,
        target_x = xx,
        target_y = yy,
        source_model = model,
        source_ids = reference_ids,
        target_ids = m$id[known],
        source_role = if (
            diagnostic == "original" &&
            !is.null(model) &&
            (!is.null(model$data) || !is.null(model$sufficient))
        ) "training" else "unspecified",
        target_role = "unspecified",
        domain = FALSE
    )

    list(
        status = "computed",
        reference = diagnostic,
        model_id = reference$id,
        summary = summary(obj),
        target_ids = m$id[known],
        labeled_ids = m$id[known[observed]],
        reference_ids = reference_ids,
        overlapping_reference_ids = intersect(
            reference_ids, m$id[known]
        ),
        role = "decision_time_descriptive",
        prediction_information = if (
            is.null(model)
        ) "prediction information unavailable" else "available"
    )
}

rs_d4_assessment <- function(
    states, x, y, m, indices, s, prediction_available
) {

    strategies <- names(states)

    if (!length(indices)) {

        return(data.frame(
            period = character(),
            id = character(),
            strategy = character(),
            model_id = character(),
            observation = numeric(),
            prediction_date = numeric(),
            assessment_date = numeric(),
            observed = numeric(),
            predicted = numeric(),
            residual = numeric(),
            squared_error = numeric(),
            status = character(),
            stringsAsFactors = FALSE
        ))
    }

    ptime <- pmax(
        m$observation[indices],
        m$predictor_available[indices]
    )

    usable_x <- ptime <= s$assessment_date

    usable_y <- m$response_available[indices] <= s$assessment_date

    prospective <- m$response_available[indices] >= ptime

    observed <- rep(NA_real_, length(indices))

    if (any(usable_y)) {

        observed[usable_y] <- rs_d4_responses(
            y, m, indices[usable_y]
        )
    }

    cache <- new.env(parent = emptyenv())

    out <- lapply(strategies, function(strategy) {

        state <- states[[strategy]]

        predicted <- rep(NA_real_, length(indices))

        status <- rep("available", length(indices))

        if (is.null(state)) {

            status[] <- "not_deployed_or_unavailable"

        } else {

            valid <- usable_x & prospective &
                ptime >= state$available

            if (any(valid)) {

                key <- state$id

                if (exists(key, cache, inherits = FALSE)) {

                    predicted <- get(
                        key, cache, inherits = FALSE
                    )

                } else {

                    predicted[valid] <- rs_d4_predict(
                        state,
                        rs_d4_rows(x, m, indices[valid]),
                        m$id[indices[valid]],
                        ptime[valid],
                        prediction_available
                    )

                    assign(key, predicted, envir = cache)
                }
            }

            status[!usable_x] <- "pending_predictor"

            status[usable_x & !prospective] <-
                "outcome_precedes_prediction"

            status[usable_x & prospective &
                   ptime < state$available] <-
                "model_not_yet_available"

            status[valid & !is.finite(predicted)] <-
                "prediction_unavailable"

            status[valid & is.finite(predicted) & !usable_y] <-
                "pending_response"
        }

        residual <- rep(NA_real_, length(indices))

        scored <- status == "available"

        if (any(scored)) {
            residual[scored] <-
                observed[scored] - predicted[scored]
        }

        failure <- scored & (
            !is.finite(residual) | !is.finite(residual^2)
        )

        status[failure] <- "numerical_failure"
        residual[failure] <- NA_real_

        data.frame(
            period = s$period,
            id = m$id[indices],
            strategy = strategy,
            model_id = if (is.null(state)) NA_character_ else state$id,
            observation = m$observation[indices],
            prediction_date = ptime,
            assessment_date = s$assessment_date,
            observed = observed,
            predicted = predicted,
            residual = residual,
            squared_error = residual^2,
            status = status,
            stringsAsFactors = FALSE
        )
    })

    do.call(rbind, out)
}

rs_d4_performance <- function(assessment, periods, strategies) {

    result <- lapply(periods, function(period) {

        do.call(rbind, lapply(strategies, function(strategy) {

            z <- assessment[
                assessment$period == period &
                assessment$strategy == strategy,
                , drop = FALSE
            ]

            metrics <- rs_d4_metrics(z$residual)

            data.frame(
                period = period,
                strategy = strategy,
                designated_n = nrow(z),
                n = unname(metrics["n"]),
                mean_residual = unname(metrics["mean_residual"]),
                MAE = unname(metrics["MAE"]),
                MSE = unname(metrics["MSE"]),
                RMSE = unname(metrics["RMSE"]),
                stringsAsFactors = FALSE
            )
        }))
    })

    do.call(rbind, result)
}

rs_d4_cumulative <- function(assessment, performance, strategies) {

    result <- lapply(strategies, function(strategy) {

        z <- assessment[
            assessment$strategy == strategy &
            assessment$status == "available",
            , drop = FALSE
        ]

        p <- performance[
            performance$strategy == strategy &
            performance$n > 0L,
            , drop = FALSE
        ]

        occurrence <- rs_d4_metrics(z$residual)

        period <- if (!nrow(p)) {

            c(
                mean_residual = NA_real_,
                MAE = NA_real_,
                MSE = NA_real_,
                RMSE = NA_real_
            )

        } else {

            c(
                mean_residual = mean(p$mean_residual),
                MAE = mean(p$MAE),
                MSE = mean(p$MSE),
                RMSE = sqrt(mean(p$MSE))
            )
        }

        data.frame(
            strategy = strategy,
            aggregation = c(
                "observation_occurrence_weighted",
                "equal_nonempty_period"
            ),
            n = nrow(z),
            unique_observations = length(unique(z$id)),
            repeated_occurrences = nrow(z) -
                length(unique(z$id)),
            periods = nrow(p),
            mean_residual = c(
                unname(occurrence["mean_residual"]),
                unname(period["mean_residual"])
            ),
            MAE = c(
                unname(occurrence["MAE"]),
                unname(period["MAE"])
            ),
            MSE = c(
                unname(occurrence["MSE"]),
                unname(period["MSE"])
            ),
            RMSE = c(
                unname(occurrence["RMSE"]),
                unname(period["RMSE"])
            ),
            stringsAsFactors = FALSE
        )
    })

    do.call(rbind, result)
}

rs_d4_compare <- function(assessment, periods, references) {

    pairs <- list()

    period_results <- list()

    for (reference in references) {

        for (period in periods) {

            a <- assessment[
                assessment$period == period &
                assessment$strategy == "deployed" &
                assessment$status == "available",
                , drop = FALSE
            ]

            b <- assessment[
                assessment$period == period &
                assessment$strategy == reference &
                assessment$status == "available",
                , drop = FALSE
            ]

            ids <- intersect(a$id, b$id)

            ai <- match(ids, a$id)
            bi <- match(ids, b$id)

            stopifnot(
                identical(a$observed[ai], b$observed[bi])
            )

            d <- a$squared_error[ai] - b$squared_error[bi]

            rs_d4_require(
                all(is.finite(d)),
                "Nonfinite paired assessment difference."
            )

            key <- paste(reference, period, sep = "::")

            pairs[[key]] <- data.frame(
                period = rep(period, length(ids)),
                reference = rep(reference, length(ids)),
                id = ids,
                deployed_loss = a$squared_error[ai],
                reference_loss = b$squared_error[bi],
                difference = d,
                stringsAsFactors = FALSE
            )

            period_results[[key]] <- data.frame(
                period = period,
                reference = reference,
                common_n = length(ids),
                deployed_MSE = if (length(ids)) {
                    mean(a$squared_error[ai])
                } else NA_real_,
                reference_MSE = if (length(ids)) {
                    mean(b$squared_error[bi])
                } else NA_real_,
                difference = if (length(d)) mean(d) else NA_real_,
                stringsAsFactors = FALSE
            )
        }
    }

    p <- do.call(rbind, period_results)
    z <- do.call(rbind, pairs)

    cumulative <- do.call(rbind, lapply(references, function(ref) {

        q <- z[z$reference == ref, , drop = FALSE]

        r <- p[
            p$reference == ref & p$common_n > 0,
            , drop = FALSE
        ]

        data.frame(
            reference = ref,
            common_occurrences = nrow(q),
            unique_observations = length(unique(q$id)),
            repeated_occurrences = nrow(q) -
                length(unique(q$id)),
            nonempty_periods = nrow(r),
            occurrence_weighted_difference = if (nrow(q)) {
                mean(q$difference)
            } else NA_real_,
            equal_period_difference = if (nrow(r)) {
                mean(r$difference)
            } else NA_real_,
            inference = "unsupported_sequential_dependence",
            stringsAsFactors = FALSE
        )
    }))

    list(
        definition = "Deployed squared loss minus reference squared loss",
        alignment = "Common observation IDs within each period and reference pair",
        period = p,
        cumulative = cumulative,
        pairs = z,
        limitations = c(
            "Descriptive paired comparisons only.",
            "Repeated assessment occurrences are not independent.",
            "Previous, F, G and E comparisons are conditional on the realized maintenance history.",
            "They are not independently propagated alternative deployment policies."
        )
    )
}

# ============================================================
# Public sequential maintenance interface
# ============================================================

rs_maintain <- function(
    source_model,
    target_x,
    target_y,
    metadata,
    schedule,
    source_date,
    source_meta = NULL,
    window = c("fixed", "rolling", "expanding"),
    lookback = NULL,
    start = NULL,
    reference = c("original", "deployed"),
    rule = c("F", "G"),
    deployment = c("selected", "retain_previous"),
    insufficient = c("none", "carry"),
    lambda = 10^seq(-4, 2, length.out = 25L),
    cv_folds = 5L,
    diagnostic = c("none", "original", "recent"),
    prediction_available = NULL,
    uncertainty = NULL,
    seed = 2001L
) {

    initial_rng <- rs_q7_get_rng()

    on.exit(rs_q7_restore_rng(initial_rng), add = TRUE)

    window <- match.arg(window)
    reference <- match.arg(reference)
    rule <- match.arg(rule)
    deployment <- match.arg(deployment)
    insufficient <- match.arg(insufficient)
    diagnostic <- match.arg(diagnostic)

    rs_d4_require(
        inherits(source_model, "ridge_source_model"),
        "Supply a D2 source-model representation from rs_source_model()."
    )

    rs_d4_require(
        (is.matrix(target_x) || is.data.frame(target_x)) &&
        nrow(target_x) > 0L &&
        ncol(target_x) > 0L &&
        is.numeric(target_y) &&
        is.null(dim(target_y)) &&
        length(target_y) == nrow(target_x),
        "Invalid target predictor/response structure."
    )

    rs_d2_lambda(lambda)

    rs_d4_require(
        length(lambda) >= 2L,
        "Sequential historical tuning requires at least two penalties."
    )

    rs_d4_scalar(cv_folds, "cv_folds", 2)

    rs_d4_require(
        cv_folds == floor(cv_folds) &&
        cv_folds <= .Machine$integer.max,
        "cv_folds must be an integer."
    )

    rs_d4_scalar(seed, "seed", 0)

    rs_d4_require(
        seed == floor(seed) &&
        seed <= .Machine$integer.max,
        "Invalid seed."
    )

    dates <- inherits(source_date, "Date")

    sd <- rs_d4_time(source_date, dates, "source date")

    rs_d4_require(
        length(sd) == 1L,
        "Supply exactly one original model availability date."
    )

    m <- rs_d4_metadata(
        metadata, nrow(target_x), dates, "target"
    )

    s <- rs_d4_schedule(
        schedule, dates, window, lookback, start
    )

    rs_d4_require(
        sd <= s$decision[1L],
        "The original reference model is not available at the first decision."
    )

    rn <- rownames(target_x)

    if (!is.null(rn) &&
        !identical(rn, as.character(seq_len(nrow(target_x))))) {

        rs_d4_require(
            identical(rn, m$id),
            "Target row names disagree with observation metadata."
        )
    }

    if (!is.null(names(target_y))) {

        rs_d4_require(
            identical(names(target_y), m$id),
            "Target response names disagree with observation metadata."
        )
    }

    rs_d4_require(
        !is.null(source_model$predictors) &&
        length(source_model$predictors) > 0L,
        "Sequential maintenance requires named fitted predictors."
    )

    original_provenance <- summary(source_model)

    sm <- NULL

    if (!is.null(source_model$data)) {

        rs_d4_require(
            !is.null(source_meta),
            "Individual source rows require source availability metadata."
        )

        sm <- rs_d4_metadata(
            source_meta,
            nrow(source_model$data$x),
            dates,
            "source"
        )

        rs_d4_require(
            !length(intersect(sm$id, m$id)),
            "Source training identities overlap the target observations."
        )

        rs_d4_require(
            all(sm$observation <= sd) &&
            all(sm$predictor_available <= sd) &&
            all(sm$response_available <= sd),
            "Future source information enters the original reference model."
        )

        source_rn <- rownames(source_model$data$x)

        if (!is.null(source_rn) &&
            !identical(
                source_rn,
                as.character(seq_len(nrow(sm)))
            )) {

            rs_d4_require(
                identical(source_rn, sm$id),
                "Source row names disagree with source metadata."
            )
        }

    } else {

        rs_d4_require(
            is.null(source_meta),
            "Source row metadata require individual source observations."
        )
    }

    if (source_model$representation == "predictions") {

        ids <- names(source_model$predictions)

        rs_d4_require(
            !is.null(prediction_available) &&
            !is.null(names(prediction_available)) &&
            !anyDuplicated(names(prediction_available)) &&
            setequal(names(prediction_available), ids) &&
            all(ids %in% m$id),
            "Prediction-only sources require explicit availability dates for every supplied prediction ID."
        )

        pa <- rs_d4_time(
            prediction_available[ids],
            dates,
            "source prediction availability"
        )

        prediction_available <- stats::setNames(pa, ids)

        rs_d4_require(
            all(pa >= sd) &&
            all(pa >= m$predictor_available[match(ids, m$id)]),
            "Prediction availability precedes source-model or predictor availability."
        )

    } else {

        rs_d4_require(
            is.null(prediction_available),
            "Prediction availability is specific to prediction-only representations."
        )
    }

    # Raw-source models receive one original historical fit.
    # The same original coefficients are retained thereafter.

    source_plan <- NULL
    source_tuning <- NULL

    if (source_model$representation == "raw_data") {

        source_plan <- rs_d4_plan(sm, cv_folds)

        rs_d4_require(
            !is.null(source_plan),
            "Insufficient chronological source tuning information."
        )

        sx <- source_model$data$x
        sy <- source_model$data$y

        source_tuning <- rs_q7_q4$tune_plan(
            sx, sy, lambda, source_plan
        )

        b <- drop(rs_ridge_path(
            sx, sy, lambda[source_tuning$index]
        ))

        source_model <- rs_source_model(
            coefficients = stats::setNames(
                b[-1L], colnames(sx)
            ),
            intercept = b[1L],
            source_x = sx,
            source_y = sy,
            lambda = lambda[source_tuning$index],
            provenance = paste(
                original_provenance$provenance,
                "- D4 historical source fit"
            )
        )

        source_model$verification <- "D4_historical_source_fit"

        source_tuning <- list(
            index = source_tuning$index,
            mse = source_tuning$mse
        )
    }

    original <- rs_d4_state(
        source_model,
        id = "original",
        available = sd,
        seen = if (is.null(sm)) character() else sm$id,
        training_ids = if (is.null(sm)) character() else sm$id
    )

    previous <- original

    previous_known <- integer()

    periods <- vector("list", nrow(s))
    assessment_states <- vector("list", nrow(s))
    assessment_indices <- vector("list", nrow(s))

    models <- list(original = rs_d4_model_record(original))

    # All maintenance decisions are completed before any
    # retrospective assessment outcomes are evaluated.

    for (i in seq_len(nrow(s))) {

        si <- s[i, , drop = FALSE]

        cutoff <- si$decision

        ref <- if (reference == "original") original else previous

        in_window <- rs_d4_window(m, si, window)

        known <- in_window[
            m$predictor_available[in_window] <= cutoff
        ]

        labeled <- known[
            m$response_available[known] <= cutoff
        ]

        assess <- which(
            m$observation >= si$assessment_start &
            m$observation <= si$assessment_end
        )

        rs_d4_require(
            !length(intersect(known, assess)),
            "Assessment observations contaminate a maintenance decision."
        )

        # Check only information available by this decision.

        if (length(known)) {
            invisible(rs_d2_design(
                ref$model,
                rs_d4_rows(target_x, m, known)
            ))
        }

        if (length(labeled)) {
            invisible(rs_d4_responses(target_y, m, labeled))
        }

        state_model <- rs_d4_prediction_model(
            ref,
            m$id[labeled],
            cutoff,
            prediction_available
        )

        retention_available <- !is.null(state_model)

        fit <- NULL
        ai <- vi <- integer()
        target_plan <- pooled_plan <- NULL
        candidate_models <- list()

        warnings <- character()
        fitting_error <- NULL
        status <- "available"
        reason <- ""

        if (length(labeled)) {

            n_adapt <- rs_allocation_size(
                length(labeled), si$allocation
            )

            if (n_adapt > 0) {
                ai <- head(labeled, n_adapt)
            }

            if (n_adapt < length(labeled)) {
                vi <- labeled[seq.int(
                    n_adapt + 1L, length(labeled)
                )]
            }
        }

        if (length(ai) < 5L || length(vi) < 2L) {

            status <- "insufficient_labeled_information"

            reason <- paste(
                "Need at least five adaptation and two",
                "selection-validation observations."
            )

        } else if (!retention_available) {

            status <- "reference_predictions_unavailable"

            reason <- paste(
                "Valid retention is required by the existing",
                "D2 joint F/G updating workflow."
            )

        } else {

            origin <- min(m$observation[vi])

            valid_outer <-
                max(m$observation[ai]) < origin &&
                all(m$response_available[ai] < origin) &&
                all(m$predictor_available[ai] <= origin) &&
                all(m$predictor_available[vi] <=
                    m$observation[vi]) &&
                ref$available <= origin &&
                !length(intersect(ref$seen, m$id[vi]))

            if (!valid_outer) {

                status <- "chronological_partition_unavailable"

                reason <- paste(
                    "The prescribed split cannot support",
                    "chronological validation without using",
                    "future or previously consumed validation information.",
                    "No rows were reallocated."
                )

            } else {

                target_plan <- rs_d4_plan(
                    m[ai, , drop = FALSE], cv_folds
                )

                if (is.null(target_plan)) {

                    status <- "historical_tuning_unavailable"

                    reason <- paste(
                        "Fewer than two valid historical",
                        "target tuning origins."
                    )
                }
            }
        }

        candidate <- rs_d4_empty_candidates(
            ref$model, reason, retention_available
        )

        if (status == "reference_predictions_unavailable") {

            candidate$eligible[candidate$candidate %in% c("A", "B")] <-
                FALSE

            candidate$status[candidate$candidate %in% c("A", "B")] <-
                "structurally_unavailable"
        }

        if (status == "insufficient_labeled_information") {

            j <- candidate$candidate %in% c("B", "E")

            candidate$eligible[j] <- FALSE
            candidate$status[j] <- "insufficient_information"
        }

        if (status == "available") {

            model <- state_model

            current_sm <- NULL
            pooled_reason <- NULL

            if (!is.null(model$data)) {

                current_sm <- sm

                rs_d4_require(
                    !is.null(current_sm),
                    "Missing source provenance for pooled fitting."
                )

                pooled_meta <- rbind(
                    current_sm,
                    m[ai, , drop = FALSE]
                )

                pooled_plan <- rs_d4_plan(
                    pooled_meta, cv_folds
                )

                if (is.null(pooled_plan)) {

                    # Source rows support source-path retuning,
                    # but not a valid pooled chronological CV.
                    # Exclude D without inventing a pooled fit.

                    path <- rs_source_path(model, lambda)

                    model$data <- NULL
                    model$sufficient <- NULL
                    model$path <- path
                    model$path_lambda <- lambda
                    model$path_objective <- rs_d2_objective()

                    model$capabilities["pooled_cv"] <- FALSE
                    model$capabilities["retune"] <- TRUE
                    model$capabilities["fixed_penalty_pool"] <- FALSE

                    model$information$source_rows <-
                        "withheld_from_period_pooled_CV"

                    current_sm <- NULL

                    pooled_reason <- paste(
                        "No valid historical pooled tuning plan."
                    )
                }
            }

            # D2 external-source dispatch uses its explicit
            # validation-plan interface. D4 independently
            # enforces the chronological outer split and
            # embeds temporal metadata in both inner plans.
            #
            # The ordinary outer-mode label is required by D2
            # for source representations without individual rows.
            # It does not cause random folds or random partitioning.

            config <- rs_validation(
                target = list(plan = target_plan),
                pooled = if (is.null(pooled_plan)) {
                    NULL
                } else list(plan = pooled_plan),
                source_meta = if (is.null(current_sm)) {
                    list()
                } else list(ids = current_sm$id),
                target_meta = list(ids = m$id[labeled]),
                partition_mode = "ordinary",
                audit = "compact"
            )

            fit <- tryCatch(

                withCallingHandlers(

                    rs_update(
                        source_x = model,
                        target_x = rs_d4_rows(
                            target_x, m, labeled
                        ),
                        target_y = rs_d4_responses(
                            target_y, m, labeled
                        ),
                        allocation = si$allocation,
                        target_order = seq_along(labeled),
                        lambda = lambda,
                        validation = config
                    ),

                    warning = function(w) {

                        warnings <<- c(
                            warnings, conditionMessage(w)
                        )

                        invokeRestart("muffleWarning")
                    }
                ),

                error = function(e) {

                    fitting_error <<- list(
                        message = conditionMessage(e),
                        call = paste(
                            deparse(conditionCall(e)),
                            collapse = " "
                        )
                    )

                    NULL
                }
            )

            if (is.null(fit)) {

                status <- "fitting_failure"

                reason <- fitting_error$message

                candidate$status[] <- "missing_fit_information"
                candidate$reason[] <- reason

            } else {

                eligibility <- fit$d2$eligibility

                candidate <- data.frame(
                    candidate = eligibility$candidate,
                    eligible = eligibility$status !=
                        "structurally_unavailable",
                    available = eligibility$available,
                    status = eligibility$status,
                    reason = eligibility$reason,
                    validation_mse = unname(
                        fit$decisions$F$validation_mse
                    ),
                    penalty = unname(fit$selected_penalties),
                    stringsAsFactors = FALSE
                )

                if (!is.null(pooled_reason)) {
                    candidate$reason[candidate$candidate == "D"] <-
                        pooled_reason
                }

                stopifnot(
                    identical(
                        fit$d2$adaptation_ids,
                        m$id[ai]
                    ),
                    identical(
                        fit$d2$validation_ids,
                        m$id[vi]
                    )
                )

                chosen <- unique(c(
                    fit$decisions$F$selected,
                    fit$decisions$G$selected,
                    if (candidate$available[
                        candidate$candidate == "E"
                    ]) "E" else character()
                ))

                candidate_models <- stats::setNames(
                    lapply(chosen, function(q) {

                        rs_d4_candidate_model(
                            ref, fit, q, i,
                            cutoff, m,
                            m$id[ai], m$id[vi]
                        )
                    }),
                    chosen
                )

                for (state in candidate_models) {

                    if (!is.null(state) &&
                        !state$id %in% names(models)) {

                        models[[state$id]] <-
                            rs_d4_model_record(state)
                    }
                }
            }
        }

        selected_F <- if (is.null(fit)) {
            NA_character_
        } else fit$decisions$F$selected

        selected_G <- if (is.null(fit)) {
            NA_character_
        } else fit$decisions$G$selected

        selected <- if (rule == "F") selected_F else selected_G

        selected_state <- if (is.na(selected)) {
            NULL
        } else candidate_models[[selected]]

        deployed <- NULL

        deployment_action <- "none"

        if (!is.null(selected_state)) {

            if (deployment == "selected") {

                deployed <- selected_state

                deployed$seen <- unique(c(
                    deployed$seen, m$id[ai], m$id[vi]
                ))

                deployed$available <- si$deployment

                deployment_action <- "selected"

            } else {

                deployed <- previous

                deployment_action <- "retain_previous"
            }

        } else if (insufficient == "carry") {

            deployed <- previous

            deployment_action <- "carry_forward"
        }

        d1_summary <- if (is.null(fit)) NULL else {

            z <- rs_d4_previous_stability(fit)

            list(
                decisions = z$decisions,
                candidates = z$candidates,
                FG_agreement = z$FG_agreement
            )
        }

        diag <- rs_d4_decision_diagnostic(
            original, ref,
            target_x, target_y, m,
            known, previous_known,
            cutoff, diagnostic,
            prediction_available, sm
        )

        periods[[i]] <- list(
            period = si$period,
            decision = cutoff,
            deployment_date = si$deployment,
            assessment_date = si$assessment_date,
            reference_id = ref$id,
            reference_available = ref$available,
            previous_deployed_id = previous$id,
            reference_information_used_ids = ref$seen,
            status = status,
            reason = reason,
            window_ids = m$id[in_window],
            predictor_available_ids = m$id[known],
            labeled_ids = m$id[labeled],
            pending_predictor_ids = m$id[
                setdiff(in_window, known)
            ],
            pending_response_ids = m$id[
                setdiff(known, labeled)
            ],
            adaptation_ids = m$id[ai],
            validation_ids = m$id[vi],
            assessment_ids = m$id[assess],
            allocation = si$allocation,
            candidate = candidate,
            coefficients = if (is.null(fit)) {
                NULL
            } else fit$coefficients,
            decisions = if (is.null(fit)) {
                NULL
            } else fit$decisions,
            selected_F = selected_F,
            selected_G = selected_G,
            selected = selected,
            selected_model_id = if (is.null(selected_state)) {
                NA_character_
            } else selected_state$id,
            deployed_model_id = if (is.null(deployed)) {
                NA_character_
            } else deployed$id,
            deployment_action = deployment_action,
            deployment_information_used_ids = if (
                is.null(deployed)
            ) character() else deployed$seen,
            target_plan = target_plan,
            pooled_plan = pooled_plan,
            tuning = if (is.null(fit)) NULL else list(
                retuning_mse = fit$tuning$retuning_mse,
                target = list(
                    index = fit$tuning$target$index,
                    mse = fit$tuning$target$mse
                ),
                pooled = if (is.null(fit$tuning$pooled)) {
                    NULL
                } else list(
                    index = fit$tuning$pooled$index,
                    mse = fit$tuning$pooled$mse
                )
            ),
            stability = d1_summary,
            diagnostic = diag,
            warnings = warnings,
            fitting_error = fitting_error
        )

        assessment_states[[i]] <- list(
            deployed = deployed,
            original = original,
            previous = previous,
            F = if (is.na(selected_F)) NULL else {
                candidate_models[[selected_F]]
            },
            G = if (is.na(selected_G)) NULL else {
                candidate_models[[selected_G]]
            },
            E = candidate_models[["E"]]
        )

        assessment_indices[[i]] <- assess

        if (!is.null(deployed)) {
            previous <- deployed
        }

        previous_known <- known
    }

    names(periods) <- s$period

    # Independent assessment pass. These outcomes are not
    # available to the preceding maintenance-decision loop.

    assessment <- do.call(rbind, lapply(
        seq_len(nrow(s)),
        function(i) {

            rs_d4_assessment(
                assessment_states[[i]],
                target_x,
                target_y,
                m,
                assessment_indices[[i]],
                s[i, , drop = FALSE],
                prediction_available
            )
        }
    ))

    rownames(assessment) <- NULL

    strategies <- c(
        "deployed", "original", "previous", "F", "G", "E"
    )

    performance <- rs_d4_performance(
        assessment, s$period, strategies
    )

    cumulative <- rs_d4_cumulative(
        assessment, performance, strategies
    )

    comparisons <- rs_d4_compare(
        assessment,
        s$period,
        setdiff(strategies, "deployed")
    )

    # Retrospective D3 residual summaries are separate
    # from decision-time distribution-shift diagnostics.

    retrospective <- lapply(s$period, function(period) {

        z <- assessment[
            assessment$period == period &
            assessment$strategy == "deployed",
            , drop = FALSE
        ]

        if (!nrow(z)) {
            return(list(
                status = "unavailable",
                reason = "No designated assessment observations."
            ))
        }

        keep <- z$status == "available"

        out <- rs_d3_performance(
            z$observed[keep],
            z$predicted[keep],
            z$id[keep],
            "independent_assessment"
        )

        out$observations <- NULL

        out
    })

    names(retrospective) <- s$period

    schedule_summary <- do.call(rbind, lapply(
        periods,
        function(p) {

            data.frame(
                period = p$period,
                decision = p$decision,
                deployment_date = p$deployment_date,
                assessment_date = p$assessment_date,
                reference_id = p$reference_id,
                status = p$status,
                reason = p$reason,
                predictor_n = length(
                    p$predictor_available_ids
                ),
                labeled_n = length(p$labeled_ids),
                adaptation_n = length(p$adaptation_ids),
                validation_n = length(p$validation_ids),
                assessment_n = length(p$assessment_ids),
                pending_response_n = length(
                    p$pending_response_ids
                ),
                selected_F = p$selected_F,
                selected_G = p$selected_G,
                selected = p$selected,
                selected_model_id = p$selected_model_id,
                deployed_model_id = p$deployed_model_id,
                deployment_action = p$deployment_action,
                stringsAsFactors = FALSE
            )
        }
    ))

    rownames(schedule_summary) <- NULL

    designated <- unlist(
        lapply(periods, function(p) p$assessment_ids),
        use.names = FALSE
    )

    repeats <- table(designated)

    repeats <- repeats[repeats > 1L]

    result <- structure(
        list(
            schema = 1L,
            source = original_provenance,
            original_model = summary(original$model),
            original_model_id = "original",
            source_date = sd,
            source_date_verification = "caller_declared",
            source_metadata = sm,
            source_plan = source_plan,
            source_tuning = source_tuning,
            metadata = m,
            schedule = s,
            schedule_summary = schedule_summary,
            configuration = list(
                window = window,
                lookback = lookback,
                start = start,
                reference = reference,
                rule = rule,
                deployment = deployment,
                insufficient = insufficient,
                lambda = lambda,
                cv_folds = cv_folds,
                diagnostic = diagnostic,
                time_units = if (dates) "Date days" else "numeric",
                decision_boundary = "inclusive",
                inner_training_boundary = "strictly earlier",
                assessment_design = "fixed model-vintage follow-up",
                declared_seed = as.integer(seed)
            ),
            prediction_available = prediction_available,
            periods = periods,
            models = models,
            assessment = assessment,
            performance = performance,
            cumulative = cumulative,
            comparisons = comparisons,
            retrospective_diagnostics = retrospective,
            repeated_assessment_ids = repeats,
            uncertainty = list(
                status = "unsupported_sequential_dependence",
                request = uncertainty,
                reason = paste(
                    "No generally valid sequential variance estimator",
                    "is established for overlapping training, validation,",
                    "assessment and dependent model histories."
                )
            ),
            rng = list(
                declared_seed = as.integer(seed),
                seed_used = FALSE,
                construction = "deterministic chronological plans",
                random_folds = FALSE,
                state_preserved = TRUE
            ),
            limitations = c(
                "Externally supplied training dates and provenance are declarations.",
                "Availability is checked against supplied metadata, not an external data system.",
                "New fitted deployments retain coefficients and their design transformation, not inherited source rows or paths.",
                "The D2 joint workflow requires valid retention and successful target-only tuning.",
                "Missing selections are not retention decisions.",
                "A carry-forward deployment is an explicit operational action.",
                "A deferred or absent deployment leaves the last actual deployment available as the next reference.",
                "Assessment follows the fixed model vintage, even when subsequent deployments occur.",
                "Overlapping assessment occurrences remain descriptive and may repeat observation IDs.",
                "F/G/E comparisons are conditional on the realized history, not separately propagated policies.",
                "Policy G remains a paired predictive selection heuristic.",
                "Sequential population risk and inferential confidence intervals are not established.",
                "No automatic retraining triggers or window optimization."
            )
        ),
        class = "ridge_maintenance"
    )

    result$stability <- rs_stability(result)

    result
}

# ============================================================
# Sequential descriptive stability
# ============================================================

rs_d4_stability <- function(
    object, rule, near_tie, materiality, relative_materiality
) {

    rs_d4_require(
        is.character(rule) && length(rule) > 0L &&
        !anyNA(rule) && !anyDuplicated(rule) &&
        all(rule %in% c("F", "G")),
        "Specify F, G or both."
    )

    near_tie <- rs_d1_threshold(near_tie, "near_tie")
    materiality <- rs_d1_threshold(materiality, "materiality")

    relative_materiality <- rs_d1_threshold(
        relative_materiality, "relative_materiality"
    )

    q <- object$schedule_summary

    frequencies <- do.call(rbind, lapply(rule, function(r) {

        selected <- q[[paste0("selected_", r)]]

        observed <- !is.na(selected)

        counts <- table(factor(
            selected[observed],
            levels = LETTERS[1:5]
        ))

        data.frame(
            rule = r,
            candidate = LETTERS[1:5],
            count = as.integer(counts),
            denominator = sum(observed),
            missing = sum(!observed),
            frequency = if (any(observed)) {
                as.numeric(counts) / sum(observed)
            } else rep(NA_real_, 5L),
            stringsAsFactors = FALSE
        )
    }))

    transitions <- stats::setNames(
        lapply(rule, function(r) {

            selected <- q[[paste0("selected_", r)]]

            from <- head(selected, -1L)
            to <- tail(selected, -1L)

            valid <- !is.na(from) & !is.na(to)

            z <- rs_d1_transition(from[valid], to[valid])

            z$missing_adjacent_pairs <- sum(!valid)

            z
        }),
        rule
    )

    materiality_table <- lapply(object$periods, function(p) {

        mse <- stats::setNames(
            p$candidate$validation_mse,
            p$candidate$candidate
        )

        if (all(is.na(mse))) return(NULL)

        z <- rs_d1_candidates(
            mse, near_tie, materiality, relative_materiality
        )

        data.frame(
            period = p$period,
            z,
            stringsAsFactors = FALSE
        )
    })

    valid <- !vapply(materiality_table, is.null, logical(1L))

    materiality_table <- if (any(valid)) {

        do.call(rbind, materiality_table[valid])

    } else data.frame()

    availability <- do.call(rbind, lapply(
        object$periods, function(p) {

            data.frame(
                period = p$period,
                p$candidate,
                stringsAsFactors = FALSE
            )
        }
    ))

    list(
        type = "temporal_descriptive_stability",
        frequencies = frequencies,
        transitions = transitions,
        FG_agreement = data.frame(
            period = q$period,
            agreement = vapply(
                seq_len(nrow(q)),
                function(i) rs_d1_agreement(
                    q$selected_F[i],
                    q$selected_G[i]
                ),
                character(1L)
            )
        ),
        materiality = materiality_table,
        candidate_availability = availability,
        deployment_transitions = data.frame(
            from_period = head(q$period, -1L),
            to_period = tail(q$period, -1L),
            from_model = head(q$deployed_model_id, -1L),
            to_model = tail(q$deployed_model_id, -1L),
            stringsAsFactors = FALSE
        ),
        thresholds = list(
            near_tie = near_tie,
            materiality = materiality,
            relative_materiality = relative_materiality
        ),
        limitations = c(
            "Periods are not independent simulation replications.",
            "Transitions use adjacent periods only.",
            "Missing selections are excluded from denominators.",
            "Validation materiality does not establish significance."
        )
    )
}

rs_stability <- function(
    object, rule = c("F", "G"),
    near_tie = NULL, materiality = NULL,
    relative_materiality = NULL, comparisons = NULL
) {

    if (!inherits(object, "ridge_maintenance")) {

        return(rs_d4_previous_stability(
            object, rule, near_tie,
            materiality, relative_materiality, comparisons
        ))
    }

    rs_d4_require(
        is.null(comparisons),
        "Independent replication comparisons are unsupported for sequential maintenance."
    )

    rs_d4_stability(
        object, rule, near_tie,
        materiality, relative_materiality
    )
}

summary.ridge_maintenance <- function(object, ...) {

    list(
        configuration = object$configuration,
        source = object$source,
        schedule = object$schedule_summary,
        performance = object$performance,
        cumulative = object$cumulative,
        reference_comparisons = list(
            period = object$comparisons$period,
            cumulative = object$comparisons$cumulative
        ),
        stability = object$stability,
        repeated_assessment_ids = object$repeated_assessment_ids,
        decision_diagnostics = lapply(
            object$periods,
            function(p) p$diagnostic
        ),
        retrospective_diagnostics =
            object$retrospective_diagnostics,
        uncertainty = object$uncertainty,
        limitations = object$limitations
    )
}

print.ridge_maintenance <- function(x, ...) {

    cat("ridgeShift sequential model maintenance\n")
    cat("Periods:", nrow(x$schedule), "\n")
    cat("Reference:", x$configuration$reference, "\n")
    cat("Window:", x$configuration$window, "\n")
    cat("Selection rule:", x$configuration$rule, "\n")

    print(
        x$schedule_summary[, c(
            "period", "labeled_n", "adaptation_n",
            "validation_n", "selected",
            "deployed_model_id", "status"
        )],
        row.names = FALSE
    )

    cat("\nIndependent assessment performance:\n")

    print(
        x$performance[
            x$performance$strategy == "deployed",
            c("period", "n", "MAE", "MSE", "RMSE")
        ],
        row.names = FALSE
    )

    cat(
        "\nSequential inference:",
        x$uncertainty$status, "\n"
    )

    invisible(x)
}

# ============================================================
# Reporting and auditing
# ============================================================

rs_report <- function(
    fit = NULL, profile = NULL, comparison = NULL,
    digits = 5L, display = interactive(),
    plots = interactive(), stability = NULL
) {

    if (!inherits(fit, "ridge_maintenance")) {

        return(rs_d4_previous_report(
            fit, profile, comparison,
            digits, display, plots, stability
        ))
    }

    existing <- NULL

    if (!is.null(profile) || !is.null(comparison)) {

        existing <- rs_d4_previous_report(
            NULL, profile, comparison,
            digits, display, plots, NULL
        )
    }

    if (isTRUE(display)) print(fit)

    if (isTRUE(plots)) graphics::plot(fit)

    invisible(list(
        existing = existing,
        maintenance = summary(fit),
        stability = if (is.null(stability)) {
            fit$stability
        } else stability
    ))
}

rs_audit <- function(
    fit = NULL, profile = NULL,
    comparison = NULL, seed = NULL, stability = NULL
) {

    if (!inherits(fit, "ridge_maintenance")) {

        return(rs_d4_previous_audit(
            fit, profile, comparison, seed, stability
        ))
    }

    if (!is.null(seed)) {

        rs_d4_scalar(seed, "audit seed", 0)

        rs_d4_require(
            seed == floor(seed) &&
            seed <= .Machine$integer.max,
            "Invalid audit seed."
        )
    }

    existing <- NULL

    if (!is.null(profile) || !is.null(comparison)) {

        existing <- rs_d4_previous_audit(
            NULL, profile, comparison, seed, NULL
        )
    }

    structure(
        list(
            metadata = list(
                package = "ridgeShift",
                package_version = as.character(
                    getNamespaceVersion("ridgeShift")
                ),
                schema = fit$schema,
                declared_seed = seed,
                seed_verified = FALSE,
                provenance_verification =
                    "availability checked against caller declarations"
            ),
            existing = existing,
            configuration = fit$configuration,
            source = fit$source,
            source_metadata = fit$source_metadata,
            source_plan = fit$source_plan,
            source_tuning = fit$source_tuning,
            target_metadata = fit$metadata,
            prediction_available = fit$prediction_available,
            schedule = fit$schedule,
            decisions = fit$periods,
            models = fit$models,
            assessment = fit$assessment,
            cumulative = fit$cumulative,
            comparisons = fit$comparisons,
            stability = if (is.null(stability)) {
                fit$stability
            } else stability,
            retrospective_diagnostics =
                fit$retrospective_diagnostics,
            rng = fit$rng,
            uncertainty = fit$uncertainty,
            limitations = fit$limitations
        ),
        class = "ridge_maintenance_audit"
    )
}

# ============================================================
# Responsive sequential maintenance graphics
# ============================================================

plot.ridge_maintenance <- function(
    x,
    type = c(
        "timeline", "selection", "performance",
        "cumulative", "availability", "shift", "materiality"
    ),
    ...
) {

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

    size <- grDevices::dev.size("in")

    rs_d4_require(
        length(size) == 2L &&
        all(is.finite(size)) &&
        all(size > 0),
        "A valid graphics device is required."
    )

    ink <- "#29384D"
    blue <- "#365D88"
    orange <- "#B57643"
    grey <- "#909AA6"
    pale <- "#E4E8ED"

    graphics::par(
        mfrow = c(1L, 1L),
        oma = rep(0, 4),
        family = "sans",
        ps = if (min(size) < 3.8) 9 else 10,
        cex = 1,
        mex = 1,
        las = 1,
        bty = "l",
        col = ink,
        fg = ink,
        col.axis = ink,
        col.lab = ink,
        mgp = c(2, .48, 0),
        tcl = -.22
    )

    margin <- c(
        .68,
        min(.85, size[1L] * .25),
        .72,
        .16
    )

    margin[c(1, 3)] <- margin[c(1, 3)] *
        min(1, size[2L] * .55 / sum(margin[c(1, 3)]))

    margin[c(2, 4)] <- margin[c(2, 4)] *
        min(1, size[1L] * .50 / sum(margin[c(2, 4)]))

    graphics::par(
        mai = margin,
        cex.axis = .82,
        cex.lab = .88,
        xpd = FALSE
    )

    q <- x$schedule_summary
    n <- nrow(q)
    index <- seq_len(n)

    title_records <- list()

    heading <- function(label, line = 1.8,
                        cex = 1, font = 2L) {

        maximum <- .94 * graphics::par("fin")[1L]

        width <- graphics::strwidth(
            label, units = "inches",
            cex = cex, font = font
        )

        if (is.finite(width) && width > maximum) {
            cex <- cex * maximum / width
        }

        at <- graphics::grconvertX(
            mean(graphics::par("fig")[1:2]),
            from = "ndc",
            to = "user"
        )

        graphics::mtext(
            label, side = 3, line = line,
            at = at, adj = .5,
            cex = cex, font = font, col = ink
        )

        title_records[[length(title_records) + 1L]] <<-
            list(
                label = label,
                width = graphics::strwidth(
                    label, units = "inches",
                    cex = cex, font = font
                ),
                available = maximum
            )
    }

    finish <- function(data, available = TRUE) {

        invisible(list(
            type = type,
            available = available,
            data = data,
            geometry = list(
                device = size,
                pin = graphics::par("pin"),
                usr = graphics::par("usr"),
                titles = title_records
            )
        ))
    }

    unavailable <- function(reason) {

        graphics::plot.new()

        graphics::plot.window(
            xlim = c(0, 1), ylim = c(0, 1)
        )

        heading("Diagnostic unavailable")

        label <- paste(
            strwrap(
                reason,
                width = max(
                    12L,
                    floor(graphics::par("pin")[1L] * 10)
                )
            ),
            collapse = "\n"
        )

        graphics::text(.5, .5, label, cex = .82)

        finish(reason, FALSE)
    }

    ticks <- function() {

        k <- min(
            n,
            max(2L, floor(graphics::par("pin")[1L] / .6))
        )

        unique(as.integer(round(
            seq(1, n, length.out = k)
        )))
    }

    period_axis <- function() {

        k <- ticks()

        graphics::axis(
            1, at = k,
            labels = k,
            cex.axis = .8
        )

        graphics::mtext(
            "Maintenance period",
            side = 1, line = 1.8, cex = .88
        )
    }

    limits <- function(z, zero = FALSE) {

        z <- z[is.finite(z)]

        if (zero) z <- c(z, 0)

        if (!length(z)) return(c(-1, 1))

        r <- range(z)

        if (diff(r) == 0) {

            delta <- max(abs(r[1L]) * .05, .05)

            return(r + c(-delta, delta))
        }

        r + c(-.06, .06) * diff(r)
    }

    base_period <- function(y, ylab, zero = FALSE) {

        graphics::plot(
            index, y,
            type = "n",
            xaxt = "n",
            xlim = c(.5, n + .5),
            ylim = limits(y, zero),
            xlab = "",
            ylab = "",
            main = ""
        )

        period_axis()

        graphics::mtext(
            ylab, side = 2, line = 2,
            las = 0, cex = .84
        )

        if (zero) {
            graphics::abline(
                h = 0,
                lty = 2,
                lwd = .8,
                col = grey
            )
        }
    }

    # Keep NA gaps. No interpolation across missing periods.

    series <- function(y, col = blue, pch = 16, lty = 1) {

        graphics::lines(
            index, y, col = col, lwd = 1.4, lty = lty
        )

        graphics::points(
            index, y, col = col, pch = pch, cex = .75
        )
    }

    if (type == "timeline") {

        s <- x$schedule

        graphics::plot(
            NA_real_, NA_real_,
            type = "n",
            xlim = limits(c(
                s$window_start,
                s$assessment_end,
                s$deployment
            )),
            ylim = c(.5, n + .5),
            xlab = "", ylab = "",
            xaxt = "n", yaxt = "n"
        )

        interval <- function(ids, i, offset, color) {

            if (!length(ids)) return(invisible(NULL))

            v <- x$metadata$observation[
                match(ids, x$metadata$id)
            ]

            graphics::segments(
                min(v), i + offset,
                max(v), i + offset,
                col = color, lwd = 2.4
            )

            graphics::points(
                v, rep(i + offset, length(v)),
                col = color, pch = 16, cex = .32
            )
        }

        for (i in index) {

            p <- x$periods[[i]]

            interval(p$adaptation_ids, i, -.20, blue)
            interval(p$validation_ids, i, 0, orange)
            interval(p$assessment_ids, i, .20, grey)

            graphics::points(
                p$decision, i,
                pch = 4, col = ink, cex = .8
            )
        }

        ax <- pretty(graphics::par("usr")[1:2], n = 4)

        labs <- if (
            x$configuration$time_units == "Date days"
        ) format(as.Date(ax, origin = "1970-01-01"), "%Y-%m-%d") else {
            format(ax, trim = TRUE)
        }

        if (x$configuration$time_units == "Date days") {
            usr <- graphics::par("usr")[1:2]
            all_ax <- sort(unique(round(ax)))
            all_ax <- all_ax[all_ax >= usr[1L] & all_ax <= usr[2L]]
            min_ticks <- if (diff(usr) > 365) 2L else 1L
            if (!length(all_ax) && min_ticks == 1L) all_ax <- round(mean(usr))
            stopifnot(length(all_ax) >= min_ticks)
            fig <- graphics::par("fig") * rep(grDevices::dev.size("in"), each = 2L)
            found <- FALSE
            for (k in seq.int(length(all_ax), min_ticks)) {
                ix <- if (k == 1L) ceiling(length(all_ax)/2) else
                    unique(round(seq(1, length(all_ax), length.out = k)))
                ax <- all_ax[ix]
                labs <- format(as.Date(ax, origin = "1970-01-01"), "%Y-%m-%d")
                cex <- tryCatch(rs_m2_axis_cex(ax, labs, cex = .8, minimum = .6),
                                error = function(e) NA_real_)
                if (!is.finite(cex)) next
                pos <- graphics::grconvertX(ax, "user", "inches")
                w <- graphics::strwidth(labs, units = "inches", cex = cex)
                if (!all(pos - w/2 >= fig[1L] + .04 & pos + w/2 <= fig[2L] - .04)) next
                found <- TRUE
                break
            }
            if (!found) stop("Enlarge the Plots pane for readable dates.", call. = FALSE)
            graphics::axis(1, at = ax, labels = labs, cex.axis = cex)
        } else graphics::axis(1, at = ax, labels = labs, cex.axis = .8)
        graphics::axis(2, at = ticks(), labels = ticks(), las = 1)

        graphics::mtext(
            "Observation time", side = 1, line = 1.8, cex = .88
        )

        graphics::mtext(
            "Period", side = 2, line = 2, las = 0, cex = .85
        )

        heading("Maintenance timeline")

        heading(
            "Blue: adapt | Brown: validate | Gray: assess | x: decision",
            line = .35, cex = .74, font = 1L
        )

        return(finish(lapply(
            x$periods,
            function(p) p[c(
                "adaptation_ids",
                "validation_ids",
                "assessment_ids",
                "decision"
            )]
        )))
    }

    if (type == "selection") {

        selected <- match(q$selected, LETTERS[1:5])

        deployed <- ifelse(
            q$deployment_action == "selected",
            selected,
            ifelse(
                q$deployment_action %in% c(
                    "retain_previous", "carry_forward"
                ),
                6, NA_real_
            )
        )

        graphics::plot(
            index, selected,
            type = "n",
            xaxt = "n", yaxt = "n",
            xlim = c(.5, n + .5),
            ylim = c(.5, 6.5),
            xlab = "", ylab = ""
        )

        period_axis()

        graphics::axis(
            2, at = 1:6,
            labels = c(LETTERS[1:5], "Prior"),
            las = 1
        )

        graphics::points(
            index - .07, selected,
            pch = 16, col = blue
        )

        graphics::points(
            index + .07, deployed,
            pch = 1, col = orange, lwd = 1.5
        )

        heading("Selection and deployment")

        heading(
            "Filled: selected | Open: deployed | Prior: carry or retain",
            line = .35, cex = .74, font = 1L
        )

        return(finish(q[, c(
            "period", "selected",
            "deployment_action", "deployed_model_id"
        )]))
    }

    if (type == "performance") {

        z <- x$performance[
            x$performance$strategy == "deployed",
            , drop = FALSE
        ]

        if (!any(is.finite(z$MSE))) {
            return(unavailable("No scored deployed-model assessment."))
        }

        base_period(z$MSE, "Assessment MSE", TRUE)
        series(z$MSE)

        heading("Independent assessment")

        heading(
            "Deployed model; missing periods remain gaps",
            line = .35, cex = .75, font = 1L
        )

        return(finish(z))
    }

    if (type == "cumulative") {

        z <- x$comparisons$period[
            x$comparisons$period$reference == "original",
            , drop = FALSE
        ]

        numerator <- cumsum(ifelse(
            z$common_n > 0,
            z$difference * z$common_n,
            0
        ))

        denominator <- cumsum(z$common_n)

        value <- rep(NA_real_, n)

        valid <- z$common_n > 0 & denominator > 0

        value[valid] <- numerator[valid] / denominator[valid]

        if (!any(valid)) {
            return(unavailable("No common assessment with original retention."))
        }

        base_period(value, "Cumulative MSE difference", TRUE)
        series(value)

        heading("Cumulative comparison")

        heading(
            "Deployed minus original; common scored occurrences",
            line = .35, cex = .75, font = 1L
        )

        return(finish(data.frame(
            period = z$period,
            common_n = z$common_n,
            cumulative_common_n = denominator,
            difference = value
        )))
    }

    if (type == "availability") {

        z <- do.call(cbind, lapply(
            x$periods,
            function(p) {

                ifelse(
                    p$candidate$available,
                    2,
                    ifelse(
                        is.na(p$candidate$eligible),
                        0,
                        1
                    )
                )
            }
        ))

        graphics::plot.new()

        graphics::plot.window(
            xlim = c(.5, n + .5),
            ylim = c(.5, 5.5),
            xaxs = "i", yaxs = "i"
        )

        palette <- c(pale, grey, blue)

        for (i in index) {

            for (j in 1:5) {

                yy <- 6L - j

                graphics::rect(
                    i - .5, yy - .5,
                    i + .5, yy + .5,
                    col = palette[z[j, i] + 1L],
                    border = "white"
                )
            }
        }

        period_axis()

        graphics::axis(
            2, at = 1:5,
            labels = rev(LETTERS[1:5]),
            las = 1, tick = FALSE
        )

        graphics::box(col = ink)

        heading("Candidate availability")

        heading(
            "Blue: scored | Gray: not scored | Light: eligibility unknown",
            line = .35, cex = .73, font = 1L
        )

        return(finish(list(
            matrix = z,
            candidates = LETTERS[1:5],
            periods = q$period
        )))
    }

    if (type == "shift") {

        z <- vapply(
            x$periods,
            function(p) {

                if (is.null(p$diagnostic$summary)) {
                    return(NA_real_)
                }

                v <- p$diagnostic$summary$
                    predictors$standardized_mean_difference

                v <- v[is.finite(v)]

                if (length(v)) max(abs(v)) else NA_real_
            },
            numeric(1L)
        )

        if (!any(is.finite(z))) {
            return(unavailable("Comparable predictor shift information unavailable."))
        }

        base_period(z, "Maximum absolute SMD", TRUE)

        series(z)

        heading("Decision-time predictor shift")

        heading(
            "Descriptive; no automatic updating threshold",
            line = .35, cex = .75, font = 1L
        )

        return(finish(data.frame(
            period = q$period,
            max_absolute_SMD = unname(z)
        )))
    }

    z <- vapply(x$periods, function(p) {

        if (is.na(p$selected)) return(NA_real_)

        mse <- stats::setNames(
            p$candidate$validation_mse,
            p$candidate$candidate
        )

        unname(mse["A"] - mse[p$selected])

    }, numeric(1L))

    if (!any(is.finite(z))) {
        return(unavailable("No selected candidate with comparable validation loss."))
    }

    base_period(z, "Retention minus selected MSE", TRUE)

    series(z)

    heading("Selection materiality")

    heading(
        "Validation improvement; not independent assessment risk",
        line = .35, cex = .74, font = 1L
    )

    finish(data.frame(
        period = q$period,
        improvement = unname(z)
    ))
}


