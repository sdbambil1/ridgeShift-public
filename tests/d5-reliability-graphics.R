

local({

    library(ridgeShift)

    stopifnot(requireNamespace("ragg", quietly = TRUE))

    ns <- asNamespace("ridgeShift")

    assess <- get(
        "rs_d5_assess",
        envir = ns,
        inherits = FALSE
    )

    k <- seq_len(80L)

    source <- rs_source_model(
        coefficients = c(x1 = 1, x2 = 0),
        intercept = 0,
        family = "binomial"
    )

    sx <- cbind(
        x1 = sin(k / 3),
        x2 = cos(k / 5)
    )

    tx <- cbind(
        x1 = cos(k / 4),
        x2 = sin(k / 6)
    )

    y <- rep(
        c(0, 1, 1, 0),
        length.out = length(k)
    )

    template <- rs_shift(
        source_x = sx,
        target_x = tx,
        target_y = y,
        source_model = source,
        source_ids = paste0("S", k),
        target_ids = paste0("T", k),
        target_role = "independent_assessment"
    )

    synthetic_case <- function(probability, outcome) {

        object <- template

        object$target_assessment <- assess(
            outcome,
            stats::qlogis(probability),
            paste0("G", seq_along(outcome))
        )

        object
    }

    # Adjacent bins with almost identical plotted
    # probabilities and identical observed proportions.

    adjacent <- synthetic_case(
        c(rep(.499999, 30), rep(.500001, 50)),
        rep(c(0, 1), 40)
    )

    # All ten occupied probability bins.

    all_bins <- synthetic_case(
        rep(seq(.05, .95, by = .1), each = 8),
        rep(c(0, 1), 40)
    )

    # Single occupied bin.

    single_bin <- synthetic_case(
        rep(.55, 80),
        rep(c(0, 1), 40)
    )

    # Exact interval endpoints, including zero and one.

    endpoints <- synthetic_case(
        c(
            rep(0, 20),
            rep(.1, 20),
            rep(.9, 20),
            rep(1, 20)
        ),
        rep(c(0, 1), 40)
    )

    # No independent outcome assessment.

    unavailable <- template
    unavailable$target_assessment <- NULL

    cases <- list(
        adjacent_bins = adjacent,
        all_ten_bins = all_bins,
        single_bin = single_bin,
        boundary_bins = endpoints,
        missing_assessment = unavailable
    )

    # The actual originally reviewed demonstration is
    # included when executing the local refinement.

    original_fixture <- Sys.getenv(
        "RIDGESHIFT_D5_ORIGINAL_GRAPHICS"
    )

    if (nzchar(original_fixture)) {

        original_cases <- readRDS(original_fixture)

        stopifnot(
            "calibration" %in% names(original_cases)
        )

        cases <- c(
            list(
                original_demonstration =
                    original_cases$calibration$object
            ),
            cases
        )
    }

    sizes <- list(
        narrow = c(3.7, 5),
        ordinary = c(6, 4.5),
        wide = c(10, 5.5),
        compact = c(3.2, 3)
    )

    check_case <- function(object, dimensions) {

        capture <- ragg::agg_capture(
            width = dimensions[1L],
            height = dimensions[2L],
            units = "in",
            res = 120,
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
            cex = .92,
            mex = .95,
            las = 0
        )

        fields <- c(
            "mar", "mai", "mfrow", "oma",
            "cex", "mex", "las", "ps",
            "cex.axis", "cex.lab",
            "mgp", "tcl", "xpd",
            "family", "pty"
        )

        before <- graphics::par(fields)

        snapshot <- unserialize(
            serialize(object, NULL)
        )

        report_before <- rs_report(
            object,
            display = FALSE,
            plots = FALSE
        )

        audit_before <- rs_audit(
            object,
            seed = 2001
        )

        warnings <- character()

        result <- withCallingHandlers(

            graphics::plot(
                object,
                type = "calibration"
            ),

            warning = function(w) {

                warnings <<- c(
                    warnings,
                    conditionMessage(w)
                )

                invokeRestart("muffleWarning")
            }
        )

        after <- graphics::par(fields)

        stopifnot(
            !length(warnings),
            identical(object, snapshot),
            grDevices::dev.cur() == device,
            isTRUE(all.equal(
                before, after,
                tolerance = 1e-10
            )),
            identical(
                report_before,
                rs_report(
                    object,
                    display = FALSE,
                    plots = FALSE
                )
            ),
            identical(
                audit_before,
                rs_audit(object, seed = 2001)
            ),
            all(result$geometry$pin > 0),
            all(is.finite(result$geometry$usr)),
            length(unique(as.vector(capture()))) > 1L
        )

        for (heading in result$geometry$titles) {

            stopifnot(
                heading["width"] <=
                    heading["available"] + 1e-8
            )
        }

        if (is.null(object$target_assessment)) {

            stopifnot(
                identical(result$available, FALSE),
                is.null(result$bin_counts),
                is.null(result$bin_count_layout)
            )

            return(list(
                available = FALSE,
                occupied_bins = 0L,
                observations = 0L,
                count_rows = 0L,
                minimum_label_cex = NA_real_,
                width_clearance = NA_real_,
                vertical_clearance = NA_real_
            ))
        }

        original <- object$target_assessment$reliability

        expected <- original[
            original$n > 0, , drop = FALSE
        ]

        # Preserve the entire numerical plot result.

        stopifnot(
            isTRUE(result$available),
            identical(result$data, expected)
        )

        counts <- result$bin_counts

        stopifnot(
            identical(counts$bin, expected$bin),
            identical(counts$lower, expected$lower),
            identical(counts$upper, expected$upper),
            identical(counts$n, expected$n),
            sum(counts$n) ==
                nrow(object$target_assessment$observations)
        )

        # Independently reconstruct every interval label.

        expected_labels <- vapply(
            seq_len(nrow(expected)),
            function(i) {

                sprintf(
                    "[%.1f, %.1f%s: n=%s",
                    expected$lower[i],
                    expected$upper[i],
                    if (expected$upper[i] == 1) "]" else ")",
                    format(
                        expected$n[i],
                        scientific = FALSE,
                        trim = TRUE
                    )
                )
            },
            character(1L)
        )

        stopifnot(
            identical(
                counts$label,
                expected_labels
            )
        )

        geometry <- result$bin_count_layout

        displayed_labels <- unlist(
            strsplit(
                geometry$text,
                "    |    ",
                fixed = TRUE
            ),
            use.names = FALSE
        )

        stopifnot(
            identical(
                displayed_labels,
                expected_labels
            ),
            !anyDuplicated(displayed_labels),
            all(
                geometry$width_inches <=
                    geometry$available_width_inches + 1e-8
            ),
            all(geometry$cex > 0),
            all(geometry$height_inches > 0)
        )

        # Verify vertical separation of the actual
        # measured text rows.

        row_centers <- geometry$line *
            geometry$line_inches

        lower <- row_centers -
            geometry$height_inches / 2

        upper <- row_centers +
            geometry$height_inches / 2

        stopifnot(
            all(lower > 0),
            all(
                upper <=
                    geometry$bottom_margin_inches + 1e-8
            )
        )

        vertical_clearance <- if (nrow(geometry) > 1L) {

            min(
                tail(lower, -1L) -
                    head(upper, -1L)
            )

        } else {

            NA_real_
        }

        if (!is.na(vertical_clearance)) {

            stopifnot(vertical_clearance > 0)
        }

        list(
            available = TRUE,
            occupied_bins = nrow(expected),
            observations = sum(expected$n),
            count_rows = nrow(geometry),
            minimum_label_cex = min(geometry$cex),
            width_clearance = min(
                geometry$available_width_inches -
                    geometry$width_inches
            ),
            vertical_clearance = vertical_clearance
        )
    }

    results <- list()

    for (configuration in names(sizes)) {

        for (case in names(cases)) {

            result <- check_case(
                cases[[case]],
                sizes[[configuration]]
            )

            results[[length(results) + 1L]] <-
                data.frame(
                    configuration = configuration,
                    case = case,
                    as.data.frame(result),
                    status = "PASS",
                    stringsAsFactors = FALSE
                )

            cat(
                "D5_RELIABILITY_PASS",
                configuration,
                case, "\n"
            )
        }
    }

    results <- do.call(rbind, results)

    stopifnot(
        nrow(results) == length(sizes) * length(cases),
        all(results$status == "PASS")
    )

    destination <- Sys.getenv(
        "RIDGESHIFT_D5_REFINEMENT_EVIDENCE"
    )

    if (nzchar(destination)) {

        write.csv(
            results,
            file.path(
                destination,
                "targeted-graphical-results.csv"
            ),
            row.names = FALSE
        )

        saveRDS(
            cases,
            file.path(
                destination,
                "reliability-regression-fixtures.rds"
            )
        )
    }

    cat("D5_RELIABILITY_REFINEMENT_COMPLETE\n")
})




# ridgeShift 0.4.1 graphical maintenance regression.
local({

    library(ridgeShift)

    stopifnot(
        requireNamespace("ragg", quietly = TRUE)
    )

    dimensions <- list(
        narrow = c(3.7, 5),
        compact = c(5, 3.5),
        ordinary = c(6, 4.5),
        wide = c(9, 5.5)
    )

    gaussian <- structure(
        list(
            decisions = data.frame(
                allocation = rep(c(.50, .75), 2L),
                rule = rep(c("F", "G"), each = 2L),
                selected = rep("E", 4L)
            )
        ),
        class = "ridge_sensitivity"
    )

    binary <- function(values) {

        structure(
            list(
                allocations = c(.50, .75),
                loss = "log_loss",
                fits = lapply(values, function(value) {

                    list(
                        decisions = list(
                            F = list(
                                selected = "A",
                                validation_loss = c(A = value)
                            )
                        )
                    )
                })
            ),
            class = "ridge_logistic_profile"
        )
    }

    improvement <- function(values) {

        structure(
            list(
                candidates = data.frame(
                    candidate = LETTERS[1:5],
                    absolute_improvement = values
                ),
                thresholds = list(
                    absolute = NULL
                )
            ),
            class = "ridge_stability"
        )
    }

    cases <- list(
        gaussian_positive = improvement(
            c(0, 4.9, .73, 4.7, 12.3)
        ),
        gaussian_signed = improvement(
            c(0, -9.2, 1.1, 1.67, 2.86)
        ),
        gaussian_allocation = gaussian,
        binary_near_constant = binary(
            c(.6730055, .6729866)
        ),
        binary_constant = binary(
            c(.6730117, .6730117)
        )
    )

    draw_case <- function(name, object, size) {

        capture <- ragg::agg_capture(
            width = size[1L],
            height = size[2L],
            units = "in",
            res = 120,
            background = "white"
        )

        device <- grDevices::dev.cur()

        on.exit({

            if (device %in% grDevices::dev.list()) {
                grDevices::dev.off(device)
            }

        }, add = TRUE)

        # Reproduce the graphical state associated with
        # the original clipping and orientation failures.

        graphics::par(
            mar = c(3, 2.4, 2, 1),
            mgp = c(2, .6, 0),
            las = 1,
            family = "serif",
            xaxs = "i",
            yaxs = "i"
        )

        fields <- c(
            "mar",
            "mgp",
            "las",
            "cex.axis",
            "cex.lab",
            "xaxs",
            "yaxs",
            "family"
        )

        before <- graphics::par(fields)

        original <- serialize(object, NULL)

        warnings <- character()

        result <- withCallingHandlers({

            if (inherits(object, "ridge_stability")) {

                # Test a local copy of the production
                # method on an in-memory graphics device.
                #
                # Only the RStudio device guard is adapted.
                # The actual production layout and drawing
                # calculations are exercised.
                #
                # No namespace binding is modified.

                method <- getS3method(
                    "plot", "ridge_stability"
                )

                test_env <- new.env(
                    parent = environment(method)
                )

                test_env$test_device <- function() {

                    stats::setNames(
                        as.integer(grDevices::dev.cur()),
                        "RStudioGD"
                    )
                }

                x_title_observations <- 0L

                test_env$rs_m2_inch_text <- function(
                    x, y, labels, cex = 1, ...
                ) {

                    stopifnot(
                        identical(labels, "Updating strategy")
                    )

                    bounds <- graphics::par("fig")
                    size <- grDevices::dev.size("in")

                    w <- graphics::strwidth(
                        labels, units = "inches", cex = cex
                    )

                    h <- graphics::strheight(
                        labels, units = "inches", cex = cex
                    )

                    left <- bounds[1L] * size[1L]
                    right <- bounds[2L] * size[1L]
                    bottom <- bounds[3L] * size[2L]

                    plot_bottom <- graphics::grconvertY(
                        graphics::par("usr")[3L],
                        "user", "inches"
                    )

                    line <- graphics::par("csi") *
                        graphics::par("mex")

                    tick_height <- max(
                        graphics::strheight(
                            object$candidates$candidate,
                            units = "inches",
                            cex = graphics::par("cex.axis")
                        )
                    )

                    tick_region <- (
                        abs(graphics::par("mgp")[2L]) + 1.6
                    ) * line + tick_height

                    stopifnot(
                        is.finite(x),
                        is.finite(y),
                        is.finite(w),
                        is.finite(h),
                        w > 0,
                        h > 0,
                        cex >= .60,
                        x - w / 2 >= left + .04 - 1e-7,
                        x + w / 2 <= right - .04 + 1e-7,
                        y - h / 2 >= bottom + .08 - 1e-7,
                        y + h / 2 + .06 <=
                            plot_bottom - tick_region + 1e-7
                    )

                    x_title_observations <<-
                        x_title_observations + 1L

                    original_draw <- get(
                        "rs_m2_inch_text",
                        envir = asNamespace("ridgeShift"),
                        inherits = FALSE
                    )

                    original_draw(
                        x, y, labels, cex = cex, ...
                    )
                }

                test_env$inspect_barplot <- function(...) {

                    args <- list(...)

                    stopifnot(
                        isTRUE(all.equal(
                            as.numeric(args[[1L]]),
                            object$candidates$
                                absolute_improvement,
                            tolerance = 0
                        ))
                    )

                    answer <- graphics::barplot(...)

                    margin <- graphics::par("mai")[2L]

                    line <- graphics::par("csi") *
                        graphics::par("mex")

                    mgp <- graphics::par("mgp")

                    height <- graphics::strheight(
                        "Validation MSE improvement",
                        units = "inches",
                        cex = graphics::par("cex.lab")
                    )

                    tick_width <- max(
                        graphics::strwidth(
                            format(graphics::axTicks(2)),
                            units = "inches",
                            cex = graphics::par("cex.axis")
                        )
                    )

                    stopifnot(
                        margin >
                            mgp[1L] * line + height / 2,
                        mgp[1L] * line >
                            tick_width +
                            mgp[2L] * line +
                            height / 2
                    )

                    answer
                }

                code <- paste(
                    deparse(
                        body(method),
                        width.cutoff = 500L
                    ),
                    collapse = "\n"
                )

                code <- gsub(
                    'Sys.getenv("RSTUDIO")',
                    '"1"',
                    code,
                    fixed = TRUE
                )

                code <- gsub(
                    "grDevices::dev.cur()",
                    "test_device()",
                    code,
                    fixed = TRUE
                )

                code <- gsub(
                    "graphics::barplot",
                    "inspect_barplot",
                    code,
                    fixed = TRUE
                )

                body(method) <- parse(
                    text = code,
                    keep.source = FALSE
                )[[1L]]

                environment(method) <- test_env

                answer <- method(object)
                stopifnot(x_title_observations == 1L)
                answer

            } else {

                graphics::plot(object)
            }

        }, warning = function(w) {

            warnings <<- c(
                warnings,
                conditionMessage(w)
            )

            invokeRestart("muffleWarning")
        })

        stopifnot(
            !length(warnings),
            identical(
                original,
                serialize(object, NULL)
            ),
            grDevices::dev.cur() == device,
            isTRUE(all.equal(
                before,
                graphics::par(fields),
                tolerance = 1e-10
            )),
            length(unique(as.vector(capture()))) > 1L
        )

        if (inherits(
            object,
            "ridge_logistic_profile"
        )) {

            usr <- result$geometry$usr

            expected <- vapply(
                object$fits,
                function(f) {

                    unname(
                        f$decisions$F$
                            validation_loss["A"]
                    )
                },
                numeric(1L)
            )

            stopifnot(
                identical(
                    as.numeric(result$data),
                    expected
                ),
                usr[1L] < min(object$allocations),
                usr[2L] > max(object$allocations),
                usr[3L] < min(expected),
                usr[4L] > max(expected),
                diff(usr[3:4]) >= .005
            )
        }

        cat(
            "PASS:", name,
            "|", paste(size, collapse = " x "),
            "inches\n"
        )

        invisible(TRUE)
    }

    completed <- 0L

    for (name in names(cases)) {

        for (size in dimensions) {

            draw_case(
                name,
                cases[[name]],
                size
            )

            completed <- completed + 1L
        }
    }

    stopifnot(completed == 20L)

    cat(
        "GRAPHICS_041_REGRESSION_COMPLETE:",
        completed,
        "/20\n",
        sep = ""
    )
})

