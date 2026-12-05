graphical_test <-
function (mode = c("refined", "baseline"), reference = NULL, 
    output = NULL) 
{
    mode <- match.arg(mode)
    stopifnot(requireNamespace("ragg", quietly = TRUE))
    library(ridgeShift)
    types <- c("location", "dispersion", "distribution", "correlation", 
        "extrapolation", "predictions", "performance")
    n <- 40L
    s <- cbind(x1 = seq_len(n)/10, x2 = sin(seq_len(n)/3))
    t <- s
    t[, "x1"] <- t[, "x1"] + 0.75
    sy <- 1 + s[, 1L] - 0.4 * s[, 2L]
    ty <- 1.5 + t[, 1L] - 0.4 * t[, 2L]
    model <- rs_source_model(coefficients = c(x1 = 1, x2 = -0.4), 
        intercept = 1)
    full <- rs_shift(s, t, source_y = sy, target_y = ty, source_model = model, 
        source_role = "training", target_role = "independent_assessment")
    limited <- rs_shift(target_x = t, source_summary = list(n = n, 
        mean = colMeans(s)))
    k <- seq_len(80L)
    ds <- cbind(income = 40 + k/2, balance = 15 + 6 * sin(k/6), 
        activity = 8 + 2 * cos(k/4))
    dt <- ds
    dt[, "income"] <- dt[, "income"] + 8
    dt[, "balance"] <- 17 + 9 * cos(k/5)
    dt[, "activity"] <- dt[, "activity"] * 1.15
    beta <- c(income = 0.04, balance = 0.15, activity = -0.12)
    dm <- rs_source_model(coefficients = beta, intercept = 0.8, 
        provenance = "Deterministic D3 graphical fixture")
    dy_source <- 0.8 + drop(ds %*% beta) + 0.25 * sin(k)
    dy_target <- 1.15 + drop(dt %*% beta) + 0.4 * cos(k/2)
    demonstration <- rs_shift(ds, dt, source_y = dy_source, target_y = dy_target, 
        source_model = dm, source_role = "training", target_role = "independent_assessment", 
        plot_predictors = colnames(ds))
    constant <- cbind(equal = rep(1, 20), different = rep(2, 
        20), variable = seq_len(20))
    constant_target <- constant
    constant_target[, "different"] <- 3
    undefined <- rs_shift(constant, constant_target)
    cases <- c(lapply(types, function(type) {
        list(object = full, type = type, available = TRUE, fixture = "established")
    }), list(list(object = limited, type = "extrapolation", available = FALSE, 
        fixture = "established"), list(object = limited, type = "performance", 
        available = FALSE, fixture = "established")))
    names(cases) <- c(types, "unavailable-extrapolation", "unavailable-performance")
    demonstration_cases <- lapply(types, function(type) {
        list(object = demonstration, type = type, available = TRUE, 
            fixture = "demonstration")
    })
    names(demonstration_cases) <- paste0("demonstration-", types)
    extra_cases <- list(`undefined-correlations` = list(object = undefined, 
        type = "correlation", available = TRUE, fixture = "boundary"), 
        `unavailable-distribution` = list(object = limited, type = "distribution", 
            available = FALSE, fixture = "boundary"), `unavailable-predictions` = list(object = limited, 
            type = "predictions", available = FALSE, fixture = "boundary"))
    close <- function(a, b, tolerance = 1e-10) {
        stopifnot(length(a) == length(b), all(is.finite(a)), 
            all(is.finite(b)), all(abs(a - b) <= tolerance * 
                pmax(1, abs(a), abs(b))))
    }
    remove_graphical_metadata <- function(x) {
        attr(x, "rs_d3_graphics") <- NULL
        x
    }
    render <- function(case, dimensions) {
        capture <- ragg::agg_capture(width = dimensions[1L], 
            height = dimensions[2L], units = "in", res = 120, 
            pointsize = 12, background = "white")
        device <- grDevices::dev.cur()
        on.exit({
            if (device %in% grDevices::dev.list()) {
                grDevices::dev.off(device)
            }
        }, add = TRUE)
        if (mode == 'baseline' && Sys.getenv('D3_BASELINE_STATE_STRESS') != '1') {
  graphics::par(mar = c(4, 5, 3, 2), las = 0)
} else {


graphics::par(
  mfrow = c(1L, 1L),
  mar = c(3.1, 3.7, 2.5, 1.1),
  las = 0,
  cex = .92,
  mex = .95,
  cex.axis = .88,
  cex.lab = .93,
  pty = "m",
  xaxs = "r",
  yaxs = "r",
  xpd = FALSE
)


}
        
state_fields <- c(
  "mar", "mai", "mfrow", "oma",
  "las", "cex", "mex", "cex.axis",
  "cex.lab", "cex.main",
  "pty", "xaxs", "yaxs",
  "xpd", "mgp", "tcl",
  "font", "family", "ps"
)

        if (mode == "baseline") {
            state_fields <- c("mar", "mfrow", "las", "cex", "cex.axis", 
                "cex.lab")
        }
        before <- graphics::par(state_fields)
        snapshot <- serialize(case$object, NULL)
        warnings <- character()
        result <- withCallingHandlers(graphics::plot(case$object, 
            type = case$type), warning = function(w) {
            warnings <<- c(warnings, conditionMessage(w))
            invokeRestart("muffleWarning")
        })
        after <- graphics::par(state_fields)
        stopifnot(length(warnings) == 0L, 
{
  state_equal <- if (
    mode == "baseline" &&
    Sys.getenv("D3_BASELINE_STATE_STRESS") != "1"
  ) {
    identical(before, after)
  } else {
    isTRUE(all.equal(
      before, after, tolerance = 1e-10
    ))
  }

  if (!state_equal) {

    differing <- names(before)[vapply(
      names(before),
      function(field) {
        !isTRUE(all.equal(
          before[[field]],
          after[[field]],
          tolerance = 1e-10
        ))
      },
      logical(1L)
    )]

    cat(
      "GRAPHICAL_STATE_MISMATCH",
      mode,
      case$type,
      "\n"
    )

    for (field in differing) {

      cat("PARAMETER:", field, "\n")

      cat("BEFORE:")
      dput(before[[field]])

      cat("AFTER:")
      dput(after[[field]])
    }

    stop(
      "Graphical state restoration failed: ",
      paste(differing, collapse = ", "),
      call. = FALSE
    )
  }

  TRUE
}
, identical(result$available, 
            case$available), 
{
  saved_object <- unserialize(snapshot)
  current_serialization <- serialize(case$object, NULL)

  if (!identical(case$object, saved_object)) {

    cat(
      "DIAGNOSTIC_VALUE_CHANGE",
      mode, case$type, "\n"
    )

    print(all.equal(
      case$object,
      saved_object,
      tolerance = 0,
      check.attributes = TRUE
    ))

    stop(
      "Actual diagnostic object changed during plotting.",
      call. = FALSE
    )
  }

  if (!identical(current_serialization, snapshot)) {

    cat(
      "REPRESENTATION_ONLY_CHANGE",
      mode, case$type,
      "- exact diagnostic values retained\n"
    )
  }

  TRUE
}
, grDevices::dev.cur() == device)
        raster <- capture()
        stopifnot(length(raster) > 0L, length(unique(as.vector(raster))) > 
            1L)
        rm(raster)
        if (mode == "refined") {
            g <- attr(result, "rs_d3_graphics")
            stopifnot(is.list(g), length(g$titles) > 0L, length(g$panels) > 
                0L)
            for (title in g$titles) {
                stopifnot(is.finite(title$width), is.finite(title$available_width), 
                  title$width <= title$available_width + 1e-08)
            }
            for (panel in g$panels) {
                stopifnot(all(is.finite(panel$pin)), all(panel$pin > 
                  0), all(panel$mai >= 0), all(is.finite(panel$usr)))
            }
            for (legend in g$legends) {
                stopifnot(legend$lower > legend$data_upper, legend$width <= 
                  legend$available_width + 1e-08)
            }
            if (result$available && case$type %in% c("distribution", 
                "predictions")) {
                stopifnot(length(g$legends) == 1L, identical(g$legends[[1L]]$labels, 
                  c("Source", "Target")), identical(g$legends[[1L]]$colors, 
                  c("#365D88", "#B57643")), identical(g$legends[[1L]]$line_types, 
                  c(1, 2)))
            }
            if (result$available && case$type == "extrapolation") {
                stopifnot(length(g$legends) == 1L, identical(g$legends[[1L]]$labels, 
                  c("Below minimum", "Above maximum")))
                expected <- 100 * rbind(below = case$object$ranges$predictors$below_min_n/case$object$sample_sizes["target"], 
                  above = case$object$ranges$predictors$above_max_n/case$object$sample_sizes["target"])
                close(result$values, expected)
            }
            if (result$available && case$type == "correlation") {
                D <- result$matrix
                p <- nrow(D)
                stopifnot(identical(result$rendered_matrix, t(D[rev(seq_len(p)), 
                  , drop = FALSE])), identical(result$x_labels, 
                  colnames(D)), identical(result$y_labels, rev(rownames(D))), 
                  identical(g$color_palette[51L], "#FFFFFF"))
                if (p <= 8L) {
                  expected <- matrix("NA", p, p, dimnames = dimnames(D))
                  finite <- is.finite(D)
                  expected[finite] <- sprintf("%.2f", D[finite])
                  stopifnot(identical(g$annotation_values, expected))
                }
                relative_luminance <- function(color) {
                  rgb <- grDevices::col2rgb(color)[, 1L]/255
                  rgb <- ifelse(rgb <= 0.04045, rgb/12.92, ((rgb + 
                    0.055)/1.055)^2.4)
                  sum(c(0.2126, 0.7152, 0.0722) * rgb)
                }
                for (i in seq_len(p)) {
                  for (j in seq_len(p)) {
                    background <- relative_luminance(g$cell_colors[i, 
                      j])
                    foreground <- relative_luminance(g$annotation_colors[i, 
                      j])
                    contrast <- (max(background, foreground) + 
                      0.05)/(min(background, foreground) + 0.05)
                    stopifnot(contrast >= 4.5)
                  }
                }
                if (any(!finite)) {
                  stopifnot(all(g$cell_colors[!finite] == "#E2E5E9"))
                }
            }
            if (result$available && case$type == "performance") {
                z <- case$object$performance$target$observations
                close(result$residuals, z$observed - z$predicted)
                stopifnot(identical(result$assessment_ids, z$id))
                expected_layout <- if (dimensions[1L] >= 7 && 
                  dimensions[1L]/dimensions[2L] >= 1.3) {
                  "side_by_side"
                }
                else {
                  "vertical"
                }
                stopifnot(identical(g$layout, expected_layout))
                observed_panel <- g$panels$observed_predicted
                usr <- observed_panel$usr
                close(usr[1:2], usr[3:4])
                close(observed_panel$pin[1L]/diff(usr[1:2]), 
                  observed_panel$pin[2L]/diff(usr[3:4]))
                actual_range <- range(c(z$observed, z$predicted))
                stopifnot(usr[1L] <= actual_range[1L], usr[2L] >= 
                  actual_range[2L])
                if (diff(actual_range) > 0) {
                  stopifnot(diff(usr[1:2]) <= 1.121 * diff(actual_range))
                }
                residual_panel <- g$panels$residuals
                stopifnot(residual_panel$usr[3L] <= 0, residual_panel$usr[4L] >= 
                  0, residual_panel$usr[3L] <= min(z$residual), 
                  residual_panel$usr[4L] >= max(z$residual))
            }
        }
        remove_graphical_metadata(result)
    }
    reference_cases <- c(cases, demonstration_cases)
    if (mode == "baseline") {
        records <- lapply(reference_cases, render, dimensions = c(10, 
            7.1))
        result <- list(full = full, limited = limited, demonstration = demonstration, 
            undefined = undefined, plot_records = records)
        stopifnot(!is.null(output))
        saveRDS(result, output)
        cat("D3_BASELINE_GRAPHICAL_REFERENCE_COMPLETE\n")
        return(invisible(result))
    }
    if (!is.null(reference)) {
        stopifnot(identical(full, reference$full), identical(limited, 
            reference$limited), identical(demonstration, reference$demonstration), 
            identical(undefined, reference$undefined))
        cat("D3_DIAGNOSTIC_DATA_IDENTICAL\n")
    }
    sizes <- list(narrow = c(3.7, 5), ordinary = c(6, 4.5), wide = c(10, 
        5.5), compact = c(3.2, 3))
    all_cases <- c(reference_cases, extra_cases)
    verification <- list()
    for (size_name in names(sizes)) {
        dimensions <- sizes[[size_name]]
        for (case_name in names(all_cases)) {
            result <- render(all_cases[[case_name]], dimensions)
            if (!is.null(reference) && case_name %in% names(reference$plot_records)) {
                expected <- reference$plot_records[[case_name]]
                stopifnot(identical(result, expected))
            }
            verification[[length(verification) + 1L]] <- data.frame(device = size_name, 
                width_inches = dimensions[1L], height_inches = dimensions[2L], 
                case = case_name, fixture = all_cases[[case_name]]$fixture, 
                expected_available = all_cases[[case_name]]$available, 
                status = "PASS", stringsAsFactors = FALSE)
            cat("GRAPHICS_PASS", size_name, case_name, "\n")
        }
    }
    verification <- do.call(rbind, verification)
    established <- verification[verification$fixture == "established", 
        , drop = FALSE]
    stopifnot(nrow(established) == 9L * length(sizes), all(established$status == 
        "PASS"), all(verification$status == "PASS"))
    if (!is.null(output)) {
        utils::write.csv(verification, output, row.names = FALSE)
    }
    cat("Established graphical cases:", length(cases), "\n")
    cat("Device configurations:", length(sizes), "\n")
    cat("Successful graphical executions:", nrow(verification), 
        "\n")
    cat("D3_TARGETED_GRAPHICS_COMPLETE\n")
    invisible(verification)
}

if (Sys.getenv('RIDGESHIFT_D3_GRAPHICS_MODE') != 'definition-only') {
  graphical_test('refined')
}
