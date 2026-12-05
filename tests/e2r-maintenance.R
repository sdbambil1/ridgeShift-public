# E2R focused deterministic regression tests.
# No historical simulations or graphical devices.
library(ridgeShift)

near <-
function(actual, expected, tolerance = 1e-8) {
                
                stopifnot(
                    length(actual) == length(expected),
                    isTRUE(all.equal(
                        unname(as.numeric(actual)),
                        unname(as.numeric(expected)),
                        tolerance = tolerance
                    ))
                )
                
                invisible(TRUE)
            }
rejected <-
function(expr, pattern) {
                
                e <- tryCatch(force(expr), error = identity)
                
                stopifnot(
                    inherits(e, "error"),
                    grepl(
                        pattern,
                        conditionMessage(e),
                        ignore.case = TRUE
                    )
                )
                
                conditionMessage(e)
            }
make_fixtures <-
function() {
                
                set.seed(2001)
                
                k <- seq_len(80L)
                L <- c(.03, .1, .3)
                
                sx <- cbind(
                    x1 = sin(k * .43),
                    x2 = cos(k * .31)
                )
                
                tx <- cbind(
                    x1 = sin(k * .37) + .4,
                    x2 = cos(k * .21) - .2
                )
                
                rownames(sx) <- paste0("Historical-", k)
                rownames(tx) <- paste0("Current-", k)
                
                sy <- stats::setNames(
                    rep(c(0, 1, 1, 0, 1, 0, 0, 1),
                        length.out = length(k)),
                    rownames(sx)
                )
                
                ty <- stats::setNames(
                    rep(c(0, 1, 0, 1, 1, 0),
                        length.out = length(k)),
                    rownames(tx)
                )
                
                beta <- c(x1 = .7, x2 = -.4)
                
                raw <- rs_source_model(
                    source_x = sx,
                    source_y = sy,
                    family = "binomial"
                )
                
                external <- rs_source_model(
                    coefficients = beta,
                    intercept = -.6,
                    family = "binomial"
                )
                
                d <- data.frame(y = unname(sy), sx)
                
                native_glm <- stats::glm(
                    y ~ x1 + x2,
                    data = d,
                    family = stats::binomial()
                )
                
                stopifnot(
                    requireNamespace("glmnet", quietly = TRUE)
                )
                
                native_glmnet <- glmnet::glmnet(
                    sx, unname(sy),
                    family = "binomial",
                    alpha = 0,
                    lambda = rev(L),
                    standardize = FALSE,
                    intercept = TRUE
                )
                
                sources <- list(
                    raw = raw,
                    external = external,
                    native_glm = rs_source_model(model = native_glm),
                    glmnet = rs_source_model(
                        model = native_glmnet,
                        lambda = .1,
                        verification_data = sx
                    ),
                    declared_path = rs_source_model(
                        coefficients = beta,
                        intercept = -.6,
                        family = "binomial",
                        path = rs_source_path(raw, L),
                        path_lambda = L,
                        path_objective =
                            "ridgeShift_mean_bernoulli_nll_half_l2_unpenalized_intercept"
                    )
                )
                
                eta <- stats::setNames(
                    -.6 + drop(tx %*% beta),
                    rownames(tx)
                )
                
                sources$finite_predictions <- rs_source_model(
                    predictions = eta,
                    predictors = colnames(tx),
                    family = "binomial",
                    prediction_type = "link"
                )
                
                boundary <- stats::plogis(eta)
                boundary[1L] <- ty[1L]
                
                sources$boundary_predictions <- rs_source_model(
                    predictions = boundary,
                    predictors = colnames(tx),
                    family = "binomial",
                    prediction_type = "response"
                )
                
                run <- function(source, response = ty,
                                uncertainty = NULL) {
                    
                    rs_update(
                        source,
                        target_x = tx,
                        target_y = response,
                        allocation = .5,
                        target_order = seq_along(response),
                        lambda = L,
                        uncertainty = uncertainty
                    )
                }
                
                fits <- lapply(sources, run)
                
                single <- ty
                single[1:40] <- 0
                
                fits$single_class <- run(raw, single)
                
                fits$uncertainty <- run(
                    raw,
                    uncertainty = rs_uncertainty(method = "iid")
                )
                
                list(
                    sx = sx,
                    tx = tx,
                    sy = sy,
                    ty = ty,
                    L = L,
                    sources = sources,
                    fits = fits,
                    native_glm = native_glm,
                    native_glmnet = native_glmnet
                )
            }
statistical_signature <-
function(fit) {
                
                eligibility <- fit$eligibility
                
                eligibility$penalty <- NULL
                eligibility$penalty_origin <- NULL
                
                tuning <- fit$tuning
                
                if (!is.null(tuning$source$model)) {
                    tuning$source$model$capabilities <- NULL
                }
                
                list(
                    source_coefficients = fit$source_model$beta,
                    coefficients = fit$coefficients,
                    validation_link = fit$validation_link,
                    validation_probability = fit$validation_probability,
                    validation_outcomes = fit$validation_outcomes,
                    validation_losses = fit$validation_losses,
                    adaptation = fit$adaptation,
                    validation = fit$validation,
                    adaptation_ids = fit$adaptation_ids,
                    validation_ids = fit$validation_ids,
                    eligibility = eligibility,
                    offset_recalibration = fit$offset_recalibration,
                    tuning = tuning,
                    CDE_penalties = fit$selected_penalties[c("C", "D", "E")],
                    decisions = fit$decisions,
                    uncertainty = fit$uncertainty
                )
            }
identity_test <-
function(sx, sy, tx, ty, fit) {
                
                stopifnot(
                    identical(names(sy), rownames(sx)),
                    identical(names(ty), rownames(tx)),
                    !anyDuplicated(rownames(sx)),
                    !anyDuplicated(rownames(tx))
                )
                
                original_error <- rejected(
                    rs_shift(
                        sx, tx,
                        source_y = sy,
                        target_y = ty,
                        fit = fit,
                        source_role = "training"
                    ),
                    "source responses names do not match observation IDs"
                )
                
                correct <- function(
        response = sy,
        ids = rownames(sx),
        target_role = "unspecified"
                ) {
                    
                    rs_shift(
                        sx, tx,
                        source_y = response,
                        target_y = ty,
                        fit = fit,
                        source_ids = ids,
                        target_ids = rownames(tx),
                        source_role = "training",
                        target_role = target_role
                    )
                }
                
                z <- correct()
                
                ai <- fit$adaptation
                vi <- fit$validation
                
                b <- fit$coefficients[, "A"]
                
                sp <- drop(cbind(1, sx) %*% b)
                
                tp <- drop(
                    cbind(1, tx[vi, , drop = FALSE]) %*% b
                )
                
                so <- z$performance$source$observations
                to <- z$performance$target$observations
                
                stopifnot(
                    inherits(z, "ridge_shift_diagnostic"),
                    identical(
                        z$partition$source_assessment_ids,
                        rownames(sx)
                    ),
                    identical(
                        z$partition$target_assessment_ids,
                        rownames(tx)[vi]
                    ),
                    identical(
                        z$partition$target_adaptation_ids,
                        rownames(tx)[ai]
                    ),
                    identical(so$id, rownames(sx)),
                    identical(to$id, rownames(tx)[vi]),
                    nrow(so) == nrow(sx),
                    nrow(to) == length(vi)
                )
                
                near(so$observed, sy)
                near(to$observed, ty[vi])
                
                near(so$predicted, sp)
                near(to$predicted, tp)
                
                near(
                    z$performance$source$metrics["MSE"],
                    mean((sy - sp)^2)
                )
                
                near(
                    z$performance$target$metrics["MSE"],
                    mean((ty[vi] - tp)^2)
                )
                
                near(z$location$source_mean, colMeans(sx))
                near(z$location$target_mean, colMeans(tx))
                
                near(
                    z$location$mean_difference,
                    colMeans(tx) - colMeans(sx)
                )
                
                near(
                    z$location$source_sd,
                    apply(sx, 2L, stats::sd)
                )
                
                near(
                    z$location$target_sd,
                    apply(tx, 2L, stats::sd)
                )
                
                wrong <- sy
                names(wrong) <- rev(names(wrong))
                
                rejected(
                    correct(response = wrong),
                    "names do not match"
                )
                
                duplicated_ids <- rownames(sx)
                duplicated_ids[2L] <- duplicated_ids[1L]
                
                rejected(
                    correct(ids = duplicated_ids),
                    "duplicated|duplicate"
                )
                
                rejected(
                    correct(target_role = "independent_assessment"),
                    "not an independent"
                )
                
                list(
                    original_rejection = original_error,
                    corrected_partition = z$partition,
                    source_n = nrow(so),
                    validation_n = nrow(to),
                    source_MSE = unname(
                        z$performance$source$metrics["MSE"]
                    ),
                    validation_MSE = unname(
                        z$performance$target$metrics["MSE"]
                    ),
                    aligned_observations = "PASS",
                    independent_moment_and_loss_checks = "PASS",
                    mismatched_id_rejection = "PASS",
                    duplicated_id_rejection = "PASS",
                    assessment_role_restriction = "PASS"
                )
            }
chronology_test <-
function() {
                
                k <- seq_len(30L)
                
                day <- as.Date("2025-01-06") + 7 * (k - 1L)
                ids <- paste0("Week-", k)
                
                x <- cbind(
                    x1 = sin(k * .37) + .4,
                    x2 = cos(k * .21) - .2
                )
                
                rownames(x) <- ids
                
                by <- stats::setNames(
                    rep(c(0, 1, 0, 1, 1, 0),
                        length.out = length(k)),
                    ids
                )
                
                gy <- stats::setNames(
                    1.5 + .8 * x[, 1L] -
                        .35 * x[, 2L] +
                        .25 * sin(k * .91),
                    ids
                )
                
                by[25L] <- gy[25L] <- NA_real_
                
                meta <- data.frame(
                    id = ids,
                    observation = day,
                    predictor_available = day,
                    response_available = day + 2
                )
                
                schedule <- data.frame(
                    period = "P1",
                    decision = day[25L],
                    deployment = day[25L] + 1,
                    assessment_start = day[26L],
                    assessment_end = day[30L],
                    assessment_date = day[30L] + 8,
                    allocation = .5,
                    window_start = day[1L],
                    window_end = day[25L]
                )
                
                source_date <- day[1L] - 14
                
                bs <- rs_source_model(
                    coefficients = c(x1 = .7, x2 = -.4),
                    intercept = -.6,
                    family = "binomial"
                )
                
                gs <- rs_source_model(
                    coefficients = c(x1 = .7, x2 = -.4),
                    intercept = .9
                )
                
                request <- rs_uncertainty(method = "iid")
                
                run <- function(source, y, metadata = meta) {
                    
                    rs_maintain(
                        source,
                        target_x = x,
                        target_y = y,
                        metadata = metadata,
                        schedule = schedule,
                        source_date = source_date,
                        window = "fixed",
                        reference = "original",
                        rule = "F",
                        deployment = "selected",
                        insufficient = "carry",
                        lambda = c(.03, .1, .3),
                        cv_folds = 5L,
                        diagnostic = "none",
                        uncertainty = request,
                        seed = 2001L
                    )
                }
                
                binary <- run(bs, by)
                gaussian <- run(gs, gy)
                
                verify <- function(z, family, y) {
                    
                    p <- z$periods[[1L]]
                    
                    if (!identical(p$status, "available")) {
                        
                        print(z$schedule_summary)
                        
                        stop(
                            paste(
                                family,
                                "chronological feasibility not established:",
                                p$status,
                                "No statistical design change is authorized."
                            ),
                            call. = FALSE
                        )
                    }
                    
                    stopifnot(
                        identical(p$labeled_ids, ids[1:24]),
                        identical(p$adaptation_ids, ids[1:12]),
                        identical(p$validation_ids, ids[13:24]),
                        identical(p$assessment_ids, ids[26:30]),
                        identical(p$pending_response_ids, ids[25L]),
                        identical(p$deployment_action, "selected"),
                        p$selected %in% LETTERS[1:5]
                    )
                    
                    ai <- match(p$adaptation_ids, meta$id)
                    vi <- match(p$validation_ids, meta$id)
                    hi <- match(p$assessment_ids, meta$id)
                    
                    origin <- min(meta$observation[vi])
                    
                    stopifnot(
                        all(meta$observation[ai] < origin),
                        all(meta$response_available[ai] < origin),
                        all(meta$predictor_available[ai] <= origin),
                        all(meta$predictor_available[vi] <=
                                meta$observation[vi]),
                        all(meta$response_available[vi] <=
                                schedule$decision),
                        source_date <= origin,
                        !length(intersect(c(ai, vi), hi)),
                        all(meta$observation[hi] >= schedule$deployment),
                        all(meta$response_available[hi] <=
                                schedule$assessment_date)
                    )
                    
                    plan <- p$target_plan
                    
                    stopifnot(
                        !is.null(plan),
                        identical(plan$ids, p$adaptation_ids),
                        length(plan$splits) >= 2L
                    )
                    
                    inner <- lapply(
                        seq_along(plan$splits),
                        function(i) {
                            
                            sp <- plan$splits[[i]]
                            
                            tr <- match(plan$ids[sp$train], meta$id)
                            va <- match(plan$ids[sp$assess], meta$id)
                            
                            cutoff <- min(meta$observation[va])
                            
                            stopifnot(
                                !anyNA(tr), !anyNA(va),
                                all(tr %in% ai),
                                all(va %in% ai),
                                !length(intersect(tr, va)),
                                all(meta$observation[tr] < cutoff),
                                all(meta$response_available[tr] < cutoff),
                                all(meta$predictor_available[tr] < cutoff),
                                all(meta$predictor_available[va] <=
                                        meta$observation[va])
                            )
                            
                            data.frame(
                                fold = i,
                                training_n = length(tr),
                                validation_n = length(va),
                                validation_origin = as.character(cutoff),
                                latest_training_response = as.character(
                                    max(meta$response_available[tr])
                                ),
                                status = "PASS"
                            )
                        }
                    )
                    
                    if (family == "binomial") {
                        
                        tab <- p$fit$eligibility
                        decisions <- p$fit$decisions
                        used <- p$deployed_information
                        
                        for (candidate in tab$candidate[tab$available]) {
                            
                            eta <- p$fit$validation_link[, candidate]
                            
                            expected <- -mean(ifelse(
                                y[vi] == 1,
                                stats::plogis(eta, log.p = TRUE),
                                stats::plogis(
                                    eta, lower.tail = FALSE, log.p = TRUE
                                )
                            ))
                            
                            near(
                                expected,
                                decisions$F$validation_loss[candidate]
                            )
                        }
                        
                    } else {
                        
                        tab <- p$candidate
                        decisions <- p$decisions
                        used <- p$deployment_information_used_ids
                        
                        for (candidate in tab$candidate[tab$available]) {
                            
                            b <- p$coefficients[, candidate]
                            
                            expected <- drop(
                                cbind(1, x[vi, , drop = FALSE]) %*% b
                            )
                            
                            near(
                                mean((y[vi] - expected)^2),
                                decisions$F$validation_mse[candidate]
                            )
                        }
                    }
                    
                    stopifnot(
                        any(tab$available & tab$candidate != "A"),
                        tab$available[
                            match(p$selected, tab$candidate)
                        ],
                        identical(p$selected, decisions$F$selected),
                        !length(intersect(used, p$assessment_ids))
                    )
                    
                    a <- z$assessment[
                        z$assessment$strategy == "deployed",
                        , drop = FALSE
                    ]
                    
                    if ("status" %in% names(a)) {
                        a <- a[
                            a$status == "available",
                            , drop = FALSE
                        ]
                    }
                    
                    stopifnot(
                        nrow(a) == length(hi),
                        setequal(a$id, ids[hi]),
                        !anyDuplicated(a$id)
                    )
                    
                    j <- match(a$id, meta$id)
                    
                    if (family == "binomial") {
                        
                        model <- p$fit$candidate_models[[p$selected]]
                        
                        expected <- predict(
                            model,
                            newdata = x[j, , drop = FALSE],
                            type = "response"
                        )
                        
                        near(a$probability, expected)
                        near(a$outcome, y[j])
                        near(a$brier, (y[j] - expected)^2)
                        
                    } else {
                        
                        expected <- drop(
                            cbind(1, x[j, , drop = FALSE]) %*%
                                p$coefficients[, p$selected]
                        )
                        
                        near(a$observed, y[j])
                        near(a$predicted, expected)
                        near(a$squared_error, (y[j] - expected)^2)
                    }
                    
                    stopifnot(
                        identical(
                            z$uncertainty$status,
                            "unsupported_sequential_dependence"
                        ),
                        identical(z$uncertainty$request, request)
                    )
                    
                    report <- rs_report(
                        fit = z,
                        display = FALSE,
                        plots = FALSE
                    )
                    
                    audit <- rs_audit(fit = z, seed = 2001L)
                    
                    stopifnot(
                        is.list(report),
                        is.list(audit)
                    )
                    
                    cat("\n", family, " feasible maintenance:\n", sep = "")
                    print(z$schedule_summary)
                    print(tab)
                    print(z$performance)
                    
                    list(
                        summary = data.frame(
                            family = family,
                            decision = as.character(schedule$decision),
                            deployment = as.character(schedule$deployment),
                            validation_origin = as.character(origin),
                            adaptation_n = length(ai),
                            validation_n = length(vi),
                            independent_assessment_n = nrow(a),
                            selected_F = p$selected_F,
                            selected_G = p$selected_G,
                            deployed_candidate = p$selected,
                            deployed_model_id = p$deployed_model_id,
                            nonretention_deployed = p$selected != "A",
                            status = "PASS"
                        ),
                        candidates = tab,
                        partition = list(
                            adaptation = p$adaptation_ids,
                            validation = p$validation_ids,
                            assessment = p$assessment_ids
                        ),
                        inner_validation = do.call(rbind, inner),
                        independent_assessment = a,
                        report = report,
                        audit = audit
                    )
                }
                
                binary_verified <- verify(binary, "binomial", by)
                
                gaussian_verified <- verify(
                    gaussian, "gaussian", gy
                )
                
                # Infeasible negative control: eight-day label delay
                # exceeds the seven-day observation cadence.
                
                bad <- meta
                bad$response_available <- day + 8
                
                pending <- which(
                    bad$observation <= schedule$decision &
                        bad$response_available > schedule$decision
                )
                
                pending_y <- by
                pending_y[pending] <- NA_real_
                
                carry <- run(bs, pending_y, bad)
                p <- carry$periods[[1L]]
                
                stopifnot(
                    identical(
                        p$status,
                        "chronological_partition_unavailable"
                    ),
                    identical(p$deployment_action, "carry_forward"),
                    identical(p$deployed_model_id, "original"),
                    is.null(p$fit),
                    is.na(p$selected),
                    setequal(p$pending_response_ids, ids[pending]),
                    !length(intersect(p$labeled_ids, ids[pending])),
                    !length(intersect(
                        p$labeled_ids,
                        p$assessment_ids
                    ))
                )
                
                ca <- carry$assessment[
                    carry$assessment$strategy == "deployed",
                    , drop = FALSE
                ]
                
                stopifnot(
                    setequal(ca$id, ids[26:30]),
                    !anyDuplicated(ca$id)
                )
                
                near(
                    ca$probability,
                    predict(
                        bs,
                        newdata = x[match(ca$id, ids), , drop = FALSE],
                        type = "response"
                    )
                )
                
                # Change one outcome unavailable at the decision.
                # The corresponding decision and statistical fit must
                # remain exactly invariant.
                
                altered <- by
                altered[25L] <- 1
                
                alternate <- run(bs, altered)
                
                stopifnot(
                    identical(
                        binary$periods[[1L]]$labeled_ids,
                        alternate$periods[[1L]]$labeled_ids
                    ),
                    identical(
                        binary$periods[[1L]]$selected,
                        alternate$periods[[1L]]$selected
                    ),
                    identical(
                        statistical_signature(binary$periods[[1L]]$fit),
                        statistical_signature(alternate$periods[[1L]]$fit)
                    )
                )
                
                print(carry$schedule_summary)
                
                list(
                    metadata = meta,
                    schedule = schedule,
                    binary = binary_verified,
                    gaussian = gaussian_verified,
                    infeasible_metadata = bad,
                    carry_forward = list(
                        status = p$status,
                        action = p$deployment_action,
                        selected = p$selected,
                        model_id = p$deployed_model_id,
                        pending_ids = p$pending_response_ids,
                        assessment = ca
                    ),
                    pending_outcome_invariance = "PASS"
                )
            }
focused_tests <-
function(z, reference = NULL) {
                
                fits <- z$fits
                raw <- fits$raw
                single <- fits$single_class
                
                stopifnot(
                    identical(
                        z$sources$raw$representation,
                        "raw_data"
                    ),
                    !isTRUE(
                        z$sources$raw$capabilities["recalibrate"]
                    ),
                    identical(
                        raw$source_model$representation,
                        "fitted_source_data"
                    ),
                    isTRUE(raw$source_model$capabilities["recalibrate"]),
                    isTRUE(raw$source$capabilities["recalibrate"]),
                    raw$eligibility$available[2L],
                    identical(raw$offset_recalibration$status, "converged"),
                    isTRUE(single$source$capabilities["recalibrate"]),
                    !single$eligibility$available[2L],
                    identical(single$eligibility$status[2L], "single_class"),
                    identical(single$offset_recalibration$status, "single_class")
                )
                
                for (nm in c(
                    "external", "native_glm", "glmnet",
                    "declared_path", "finite_predictions"
                )) {
                    
                    f <- fits[[nm]]
                    
                    stopifnot(
                        isTRUE(f$source$capabilities["recalibrate"]),
                        f$eligibility$available[2L],
                        identical(f$offset_recalibration$status, "converged")
                    )
                }
                
                boundary <- fits$boundary_predictions
                
                stopifnot(
                    !isTRUE(boundary$source$capabilities["recalibrate"]),
                    boundary$eligibility$available[1L],
                    !boundary$eligibility$available[2L],
                    grepl(
                        "Finite source link predictions",
                        boundary$eligibility$reason[2L],
                        fixed = TRUE
                    )
                )
                
                # Verify that an unavailable source fit does not acquire
                # the corrected fitted-source capability prematurely.
                
                zero_source <- rs_source_model(
                    source_x = z$sx,
                    source_y = stats::setNames(
                        rep(0, nrow(z$sx)), rownames(z$sx)
                    ),
                    family = "binomial"
                )
                
                zero_fit <- rs_update(
                    zero_source,
                    target_x = z$tx,
                    target_y = z$ty,
                    lambda = z$L,
                    target_order = seq_along(z$ty)
                )
                
                stopifnot(
                    is.null(zero_fit$source_model$beta),
                    !isTRUE(zero_fit$source$capabilities["recalibrate"]),
                    !zero_fit$eligibility$available[1L],
                    !zero_fit$eligibility$available[2L]
                )
                
                # Independent known-penalty verification from the
                # existing source tuning selection.
                
                expected_penalty <- z$L[
                    raw$tuning$source$tuning$index
                ]
                
                stopifnot(
                    length(expected_penalty) == 1L,
                    is.finite(expected_penalty),
                    identical(
                        raw$source_model$fitting$selected_lambda,
                        expected_penalty
                    ),
                    all(raw$selected_penalties[c("A", "B")] ==
                            expected_penalty),
                    all(raw$eligibility$penalty[1:2] ==
                            expected_penalty),
                    all(raw$eligibility$penalty_origin[1:2] ==
                            "inherited_source")
                )
                
                near(
                    raw$coefficients[, "A"],
                    raw$source_model$beta,
                    tolerance = 1e-12
                )
                
                near(
                    raw$coefficients[-1L, "B"],
                    raw$coefficients[-1L, "A"],
                    tolerance = 1e-12
                )
                
                near(
                    raw$coefficients[1L, "B"] -
                        raw$coefficients[1L, "A"],
                    raw$offset_recalibration$delta,
                    tolerance = 1e-12
                )
                
                inherited <- raw$candidate_models$B$fitting$
                    inherited_slope_penalty
                
                stopifnot(
                    identical(inherited$value, expected_penalty),
                    isTRUE(inherited$objective_equivalence),
                    identical(
                        inherited$objective,
                        raw$source_model$fitting$objective
                    ),
                    is.na(raw$candidate_models$B$fitting$selected_lambda),
                    identical(
                        raw$candidate_models$B$fitting$objective,
                        "target_offset_intercept_score"
                    )
                )
                
                for (nm in c(
                    "external",
                    "native_glm",
                    "declared_path",
                    "finite_predictions"
                )) {
                    
                    f <- fits[[nm]]
                    
                    stopifnot(
                        all(is.na(f$selected_penalties[c("A", "B")])),
                        all(f$eligibility$penalty_origin[1:2] ==
                                "unknown_source_penalty")
                    )
                }
                
                g <- fits$glmnet
                
                stopifnot(
                    all(g$selected_penalties[c("A", "B")] == .1),
                    all(g$eligibility$penalty_origin[1:2] ==
                            "inherited_external_glmnet"),
                    !isTRUE(
                        g$source_model$fitting$objective_equivalence
                    ),
                    identical(
                        g$candidate_models$B$fitting$
                            inherited_slope_penalty$objective,
                        "external_glmnet_binomial_ridge"
                    ),
                    !isTRUE(
                        g$candidate_models$B$fitting$
                            inherited_slope_penalty$objective_equivalence
                    )
                )
                
                for (f in c(fits, list(zero_fit))) {
                    
                    unavailable <- !f$eligibility$available
                    
                    stopifnot(
                        all(is.na(f$eligibility$penalty[unavailable])),
                        all(
                            f$eligibility$penalty_origin[unavailable] ==
                                "not_applicable_unavailable"
                        )
                    )
                    
                    tuned <- f$eligibility$available &
                        f$eligibility$candidate %in% c("C", "D", "E")
                    
                    stopifnot(
                        all(is.finite(f$eligibility$penalty[tuned])),
                        all(
                            f$eligibility$penalty_origin[tuned] ==
                                "newly_selected"
                        )
                    )
                    
                    s <- summary(f)
                    
                    report <- rs_report(
                        fit = f,
                        display = FALSE,
                        plots = FALSE
                    )
                    
                    audit <- rs_audit(fit = f, seed = 2001L)
                    
                    stopifnot(
                        identical(s$candidates, f$eligibility),
                        identical(report$fit$candidates, f$eligibility),
                        identical(
                            report$fit$source$capabilities,
                            f$source$capabilities
                        ),
                        identical(
                            audit$objects$fit$eligibility,
                            f$eligibility
                        ),
                        identical(
                            audit$objects$fit$source_model$capabilities,
                            f$source_model$capabilities
                        )
                    )
                }
                
                # Known slope provenance remains available when a
                # recalibrated coefficient model is supplied subsequently.
                
                nx <- z$tx
                ny <- z$ty
                
                rownames(nx) <- paste0(
                    "Subsequent-", seq_len(nrow(nx))
                )
                
                names(ny) <- rownames(nx)
                
                next_fit <- rs_update(
                    raw$candidate_models$B,
                    target_x = nx,
                    target_y = ny,
                    target_order = seq_len(nrow(nx)),
                    lambda = z$L
                )
                
                stopifnot(
                    all(next_fit$selected_penalties[c("A", "B")] ==
                            expected_penalty),
                    identical(
                        next_fit$candidate_models$B$fitting$
                            inherited_slope_penalty,
                        inherited
                    )
                )
                
                # Native prediction interoperability.
                
                p_glm <- stats::predict(
                    z$native_glm,
                    newdata = as.data.frame(z$tx),
                    type = "response"
                )
                
                q_glm <- predict(
                    z$sources$native_glm,
                    newdata = z$tx,
                    type = "response"
                )
                
                p_glmnet <- stats::predict(
                    z$native_glmnet,
                    newx = z$tx,
                    s = .1,
                    type = "link"
                )
                
                q_glmnet <- predict(
                    z$sources$glmnet,
                    newdata = z$tx,
                    type = "link"
                )
                
                d <- data.frame(
                    z$sx,
                    y = 1 +
                        .9 * z$sx[, 1L] -
                        .3 * z$sx[, 2L] +
                        sin(seq_len(nrow(z$sx)) * .7) / 5
                )
                
                lm_model <- stats::lm(y ~ x1 + x2, data = d)
                
                lm_source <- rs_source_model(model = lm_model)
                
                p_lm <- stats::predict(
                    lm_model,
                    newdata = as.data.frame(z$tx)
                )
                
                q_lm <- predict(lm_source, newdata = z$tx)
                
                near(p_lm, q_lm)
                near(p_glm, q_glm)
                near(p_glmnet, q_glmnet)
                
                discrepancies <- c(
                    lm = max(abs(as.numeric(p_lm) - as.numeric(q_lm))),
                    glm = max(abs(as.numeric(p_glm) - as.numeric(q_glm))),
                    glmnet = max(abs(
                        as.numeric(p_glmnet) - as.numeric(q_glmnet)
                    ))
                )
                
                bd <- data.frame(z$sx, y = unname(z$sy))
                
                probit <- stats::glm(
                    y ~ x1 + x2,
                    data = bd,
                    family = stats::binomial(link = "probit")
                )
                
                weighted_lm <- stats::lm(
                    y ~ x1 + x2,
                    data = d,
                    weights = rep(c(1, 2), length.out = nrow(d))
                )
                
                offset_lm <- stats::lm(
                    y ~ x1 + x2,
                    data = d,
                    offset = d$x1
                )
                
                offset_glm <- stats::glm(
                    y ~ x1 + x2,
                    data = bd,
                    offset = bd$x1,
                    family = stats::binomial()
                )
                
                weighted_glm <- stats::glm(
                    y ~ x1 + x2,
                    data = bd,
                    weights = rep(1, nrow(bd)),
                    family = stats::binomial()
                )
                
                messages <- c(
                    probit = rejected(
                        rs_source_model(model = probit),
                        "link must be logit"
                    ),
                    weighted_lm = rejected(
                        rs_source_model(model = weighted_lm),
                        "observation weights"
                    ),
                    offset_lm = rejected(
                        rs_source_model(model = offset_lm),
                        "offsets"
                    ),
                    offset_glm = rejected(
                        rs_source_model(model = offset_glm),
                        "offsets"
                    ),
                    weighted_glm = rejected(
                        rs_source_model(model = weighted_glm),
                        "observation weights"
                    )
                )
                
                risk <- rs_target_risk(
                    raw,
                    target_parameters = list()
                )
                
                uncertainty <- fits$uncertainty$uncertainty
                
                stopifnot(
                    identical(risk$status, "unsupported"),
                    grepl("Bernoulli", risk$reason, fixed = TRUE),
                    identical(uncertainty$status, "unsupported"),
                    identical(
                        uncertainty$request,
                        rs_uncertainty(method = "iid")
                    )
                )
                
                comparisons <- NULL
                
                if (!is.null(reference)) {
                    
                    stopifnot(
                        identical(names(reference), names(fits))
                    )
                    
                    comparisons <- do.call(
                        rbind,
                        lapply(names(fits), function(nm) {
                            
                            actual <- statistical_signature(fits[[nm]])
                            expected <- reference[[nm]]
                            
                            comparison <- all.equal(
                                actual,
                                expected,
                                tolerance = 1e-12,
                                check.attributes = TRUE
                            )
                            
                            if (!isTRUE(comparison)) {
                                
                                print(comparison)
                                
                                stop(
                                    paste(
                                        "Unauthorized statistical difference:",
                                        nm
                                    ),
                                    call. = FALSE
                                )
                            }
                            
                            a <- actual$validation_probability
                            b <- expected$validation_probability
                            
                            valid <- is.finite(a) & is.finite(b)
                            
                            data.frame(
                                representation = nm,
                                coefficients = "UNCHANGED",
                                predictions = "UNCHANGED",
                                validation_losses = "UNCHANGED",
                                tuning = "UNCHANGED",
                                eligibility = "UNCHANGED",
                                FG_decisions = "UNCHANGED",
                                maximum_probability_discrepancy =
                                    if (any(valid)) {
                                        max(abs(a[valid] - b[valid]))
                                    } else NA_real_,
                                status = "PASS"
                            )
                        })
                    )
                }
                
                # Independent equivalent fixture. Its custom identities
                # deliberately differ from the default S1/T1 conventions.
                
                sy <- stats::setNames(
                    1 + z$sx[, 1L] - .4 * z$sx[, 2L],
                    rownames(z$sx)
                )
                
                ty <- stats::setNames(
                    1.5 + .8 * z$tx[, 1L] - .3 * z$tx[, 2L],
                    rownames(z$tx)
                )
                
                set.seed(2001)
                
                gaussian <- rs_update(
                    z$sx, sy, z$tx, ty,
                    target_order = seq_along(ty),
                    lambda = z$L
                )
                
                identities <- identity_test(
                    z$sx, sy, z$tx, ty, gaussian
                )
                
                chronological <- chronology_test()
                
                # Verify compatibility of the added reporting field with
                # the existing binary stability interface.
                
                profile <- rs_sensitivity(
                    z$sources$raw,
                    target_x = z$tx,
                    target_y = z$ty,
                    allocations = c(.4, .5),
                    target_order = seq_along(z$ty),
                    lambda = z$L
                )
                
                stability <- rs_stability(profile)
                
                stopifnot(
                    inherits(stability, "ridge_logistic_stability"),
                    "penalty_origin" %in%
                        names(stability$candidate_availability)
                )
                
                list(
                    metadata_penalties = do.call(
                        rbind,
                        lapply(names(fits), function(nm) {
                            
                            f <- fits[[nm]]
                            
                            data.frame(
                                representation = nm,
                                recalibrate = unname(
                                    f$source$capabilities["recalibrate"]
                                ),
                                f$eligibility
                            )
                        })
                    ),
                    comparisons = comparisons,
                    native_discrepancies = discrepancies,
                    adapter_messages = messages,
                    inherited_penalty = inherited,
                    identity_equivalent = identities,
                    chronological = chronological,
                    unsupported_risk = risk,
                    unsupported_uncertainty = uncertainty
                )
            }

if (!identical(Sys.getenv("RIDGESHIFT_E2R_COLLECT"), "1")) {
    invisible(focused_tests(make_fixtures()))
}
