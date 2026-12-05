
# Internal responsive layout utilities.
# Statistical calculations are not performed here.

rs_m2_space_error <- function(detail) {

  stop(
    paste0(
      "Enlarge the RStudio Plots pane: ",
      detail, "."
    ),
    call. = FALSE
  )
}

rs_m2_geometry <- function(
  component, required, available
) {

  valid <- is.finite(required) &&
    is.finite(available) &&
    required <= available + 1e-7

  if (!valid) {
    rs_m2_space_error(component)
  }

  invisible(TRUE)
}

rs_m2_dimensions <- function() {

  # fin is the usable figure, rather than necessarily
  # the whole graphics device.

  d <- graphics::par("fin")

  if (any(!is.finite(d)) ||
      d[1] < 2.8 || d[2] < 2.7) {

    rs_m2_space_error(
      "insufficient figure dimensions"
    )
  }

  d
}

rs_m2_width <- function(
  text, cex = 1, font = 1
) {

  graphics::strwidth(
    as.character(text),
    units = "inches",
    cex = cex,
    font = font
  )
}

rs_m2_height <- function(
  text, cex = 1, font = 1
) {

  graphics::strheight(
    as.character(text),
    units = "inches",
    cex = cex,
    font = font
  )
}

rs_m2_fit_text <- function(
  text, cex, width,
  font = 1,
  minimum = 0.60
) {

  if (!length(text)) return(cex)

  if (!is.finite(width) || width <= 0) {
    rs_m2_space_error("insufficient text width")
  }

  measured <- max(
    rs_m2_width(text, cex, font),
    0
  )

  if (measured > 0) {

    cex <- cex * min(
      1, width / measured
    )
  }

  if (!is.finite(cex) || cex < minimum) {

    rs_m2_space_error(
      "statistical labels cannot remain readable"
    )
  }

  rs_m2_geometry(
    "measured text width",
    max(rs_m2_width(text, cex, font), 0),
    width
  )

  cex
}

rs_m2_wrap <- function(text, width, cex, font = 1) {

  text <- as.character(text)

  wrap_one <- function(s) {

    if (rs_m2_width(s, cex, font) <= width) {
      return(s)
    }

    words <- strsplit(
      s, "[[:space:]]+"
    )[[1]]

    lines <- character()
    current <- ""

    for (word in words) {

      proposed <- trimws(
        paste(current, word)
      )

      if (rs_m2_width(proposed, cex, font) <= width) {

        current <- proposed

      } else {

        if (nzchar(current)) {
          lines <- c(lines, current)
        }

        current <- word

        # Break an unusually long unbroken label without
        # dropping any characters.

        while (rs_m2_width(
          current, cex, font
        ) > width) {

          chars <- strsplit(current, "")[[1]]

          if (length(chars) <= 1L) {
            rs_m2_space_error("long statistical label")
          }

          widths <- vapply(
            seq_along(chars),
            function(k) {
              rs_m2_width(
                paste(chars[seq_len(k)], collapse = ""),
                cex, font
              )
            },
            numeric(1)
          )

          possible <- which(widths <= width)

          if (!length(possible)) {
            rs_m2_space_error("long statistical label")
          }

          k <- max(possible)

          lines <- c(
            lines,
            paste(chars[seq_len(k)], collapse = "")
          )

          current <- paste(
            chars[-seq_len(k)],
            collapse = ""
          )
        }
      }
    }

    paste(
      c(lines, current),
      collapse = "\n"
    )
  }

  vapply(
    text, wrap_one,
    character(1),
    USE.NAMES = FALSE
  )
}

rs_m2_line_height <- function(
  text, cex, font = 1
) {

  max(
    rs_m2_height(text, cex, font),
    graphics::par("csi") * cex * 0.70
  )
}

rs_m2_plot_space <- function() {

  p <- graphics::par("pin")

  rs_m2_geometry(
    "horizontal plotting space", 1.10, p[1]
  )

  rs_m2_geometry(
    "vertical plotting space", 0.85, p[2]
  )

  p
}

rs_m2_inch_text <- function(
  x, y, labels,
  cex = 1, font = 1,
  adj = c(0.5, 0.5),
  ...
) {

  # x and y are physical inches relative to the device.
  # Text measurement and rendering use identical cex/font.

  graphics::text(
    graphics::grconvertX(
      x, from = "inches", to = "user"
    ),
    graphics::grconvertY(
      y, from = "inches", to = "user"
    ),
    labels = labels,
    cex = cex,
    font = font,
    adj = adj,
    xpd = NA,
    ...
  )
}

rs_m2_bounds <- function() {

  usr <- graphics::par("usr")

  c(
    left = graphics::grconvertX(
      usr[1], "user", "inches"
    ),
    right = graphics::grconvertX(
      usr[2], "user", "inches"
    ),
    bottom = graphics::grconvertY(
      usr[3], "user", "inches"
    ),
    top = graphics::grconvertY(
      usr[4], "user", "inches"
    )
  )
}

rs_m2_header_plan <- function(
  title, subtitle = character(),
  scenario = character(),
  extra = character()
) {

  width <- rs_m2_dimensions()[1] - 0.24

  labels <- c(
    title, subtitle, scenario, extra
  )

  fonts <- c(
    2, rep(1, length(labels) - 1L)
  )

  nominal <- c(
    1.05,
    rep(0.76, length(subtitle)),
    rep(0.74, length(scenario)),
    rep(0.73, length(extra))
  )

  texts <- character()
  sizes <- numeric()
  text_fonts <- numeric()

  for (i in seq_along(labels)) {

    if (!nzchar(labels[i])) next

    wrapped <- rs_m2_wrap(
      labels[i],
      width = width,
      cex = nominal[i],
      font = fonts[i]
    )

    lines <- strsplit(
      wrapped, "\n", fixed = TRUE
    )[[1]]

    texts <- c(texts, lines)

    sizes <- c(
      sizes, rep(nominal[i], length(lines))
    )

    text_fonts <- c(
      text_fonts, rep(fonts[i], length(lines))
    )
  }

  heights <- vapply(
    seq_along(texts),
    function(i) {

      rs_m2_line_height(
        texts[i], sizes[i], text_fonts[i]
      )
    },
    numeric(1)
  )

  gaps <- rep(0.065, length(texts))

  list(
    labels = texts,
    cex = sizes,
    font = text_fonts,
    heights = heights,
    gaps = gaps,
    margin = sum(heights + gaps) + 0.14
  )
}

rs_m2_draw_header <- function(plan) {

  b <- rs_m2_bounds()

  fig <- graphics::par("fig")
  dev <- grDevices::dev.size("in")

  figure_left <- fig[1] * dev[1]
  figure_right <- fig[2] * dev[1]
  figure_top <- fig[4] * dev[2]

  midpoint <- mean(
    c(figure_left, figure_right)
  )

  top <- b["top"] + plan$margin - 0.07

  rs_m2_geometry(
    "header boundary",
    top,
    figure_top
  )

  for (i in seq_along(plan$labels)) {

    height <- plan$heights[i]

    rs_m2_geometry(
      "header text width",
      rs_m2_width(
        plan$labels[i],
        plan$cex[i],
        plan$font[i]
      ),
      figure_right - figure_left - 0.20
    )

    rs_m2_inch_text(
      midpoint,
      top - height / 2,
      plan$labels[i],
      cex = plan$cex[i],
      font = plan$font[i]
    )

    top <- top - height - plan$gaps[i]
  }

  rs_m2_geometry(
    "header-to-plot separation",
    b["top"],
    top
  )

  invisible(NULL)
}

rs_m2_axis_cex <- function(
  at, labels, cex = 0.82,
  side = 1,
  minimum = 0.60
) {

  if (length(at) > 1L) {

    ord <- order(at)

    at <- at[ord]
    labels <- labels[ord]

    inches <- if (side == 1) {

      graphics::grconvertX(
        at, "user", "inches"
      )

    } else {

      graphics::grconvertY(
        at, "user", "inches"
      )
    }

    extents <- if (side == 1) {

      rs_m2_width(labels, cex)

    } else {

      rs_m2_height(labels, cex)
    }

    required <- (
      utils::head(extents, -1L) +
        utils::tail(extents, -1L)
    ) / 2

    available <- abs(diff(inches)) - 0.045

    if (any(available <= 0)) {

      rs_m2_space_error(
        "axis labels are too densely spaced"
      )
    }

    cex <- cex * min(
      1,
      available / pmax(
        required, .Machine$double.eps
      )
    )

    if (cex < minimum) {

      rs_m2_space_error(
        "axis labels are too densely spaced"
      )
    }

    extents <- if (side == 1) {
      rs_m2_width(labels, cex)
    } else {
      rs_m2_height(labels, cex)
    }

    required <- (
      utils::head(extents, -1L) +
        utils::tail(extents, -1L)
    ) / 2

    rs_m2_geometry(
      "adjacent axis-label spacing",
      max(required / available),
      1
    )
  }

  cex
}

rs_m2_numeric_axis <- function(cex = 0.82, grouped = FALSE) {

  limits <- graphics::par("usr")[1:2]

  # Reduce unnecessary tick density before shrinking text.

  alternatives <- c(
    list(graphics::axTicks(1)),
    lapply(5:2, function(n) {

      z <- pretty(limits, n = n)

      z[z >= limits[1] & z <= limits[2]]
    })
  )

  for (at in alternatives) {

    at <- sort(unique(at))

    if (length(at) < 2L) next

    labels <- if (grouped) {
      rs_m2_format_axis(at)
    } else {
      gsub(",", "", rs_m2_format_axis(at), fixed = TRUE)
    }

    fitted <- tryCatch(
      rs_m2_axis_cex(
        at, labels, cex, side = 1
      ),
      error = function(e) NA_real_
    )

    if (is.finite(fitted)) {

      graphics::axis(
        1,
        at = at,
        labels = labels,
        las = 1,
        cex.axis = fitted,
        gap.axis = -1
      )

      return(invisible(at))
    }
  }

  rs_m2_space_error("numerical-axis labels")
}

rs_m2_bottom_plan <- function(
  xlab, footer = character(),
  extra_axis_gap = 0
) {

  width <- rs_m2_dimensions()[1] - 0.24

  label_cex <- rs_m2_fit_text(
    xlab, 0.84, width,
    minimum = 0.60
  )

  footer_cex <- if (length(footer)) {

    rs_m2_fit_text(
      footer, 0.70, width,
      minimum = 0.60
    )

  } else 0.70

  label_height <- rs_m2_line_height(
    xlab, label_cex
  )

  footer_height <- if (length(footer)) {

    rs_m2_line_height(footer, footer_cex)

  } else 0

  list(
    xlab = xlab,
    footer = footer,
    label_cex = label_cex,
    footer_cex = footer_cex,
    label_height = label_height,
    footer_height = footer_height,
    extra_axis_gap = extra_axis_gap,
    margin = 0.33 + extra_axis_gap +
      label_height +
      footer_height +
      if (length(footer)) 0.18 else 0.10
  )
}

rs_m2_draw_bottom <- function(plan) {

  b <- rs_m2_bounds()

  fig <- graphics::par("fig")
  dev <- grDevices::dev.size("in")

  x <- mean(c(
    fig[1] * dev[1],
    fig[2] * dev[1]
  ))

  bottom <- fig[3] * dev[2]

  label_y <- b["bottom"] -
    0.30 - plan$extra_axis_gap -
    plan$label_height / 2

  rs_m2_inch_text(
    x, label_y,
    plan$xlab,
    cex = plan$label_cex
  )

  if (length(plan$footer)) {

    footer_y <- label_y -
      plan$label_height / 2 -
      0.07 -
      plan$footer_height / 2

    rs_m2_geometry(
      "footer lower boundary",
      bottom + 0.035,
      footer_y - plan$footer_height / 2
    )

    rs_m2_inch_text(
      x, footer_y,
      plan$footer,
      cex = plan$footer_cex
    )
  }

  invisible(NULL)
}

# --------------------------------------------------------------
# Candidate performance rendering.
# --------------------------------------------------------------

rs_m2_draw_candidates <- function(scores, ids, cols, f, g, ...) {
    rs_m2_dimensions()
    old <- graphics::par(c("mar", "mai", "cex", "csi", "mex", "family", "mgp", "las", "cex.axis", "xpd"))
    on.exit(rs_m2_restore_state(old), add = TRUE)
    graphics::par(family = "serif", mgp = c(2, 0.65, 0), las = 1)
    size <- rs_m2_dimensions()
    dots <- list(...)
    title <- if (is.null(dots$main)) {
        "Candidate model performance"
    }
    else dots$main
    xlab <- if (is.null(dots$xlab)) {
        "Validation mean squared error"
    }
    else dots$xlab
    header <- rs_m2_header_plan(title, subtitle = paste0("F: ", f, "    G: ", g))
    bottom <- rs_m2_bottom_plan(xlab, extra_axis_gap = 0.12)
    label_cex <- 0.85
    candidate_labels <- rs_m2_wrap(ids, width = min(1.2, size[1] * 0.28), cex = label_cex)
    left <- max(0.48, max(rs_m2_width(candidate_labels, label_cex)) + 0.2)
    right <- 0.18
    graphics::par(mai = c(bottom$margin, left, header$margin, right))
    pin <- rs_m2_plot_space()
    maximum <- max(scores)
    if (maximum <= 0) 
        maximum <- 1
    annotations <- sprintf("%.4f", rev(scores))
    annotation_cex <- 0.78
    annotation_cex <- rs_m2_fit_text(annotations, annotation_cex, pin[1] * 0.48, minimum = 0.6)
    annotation_width <- max(rs_m2_width(annotations, annotation_cex))
    reserve <- annotation_width + 0.14
    rs_m2_geometry("candidate annotation reserve", reserve, pin[1] * 0.55)
    upper <- maximum * 1.025/(1 - reserve/pin[1])
    dots$main <- NULL
    dots$xlab <- NULL
    defaults <- list(height = rev(scores), names.arg = rev(candidate_labels), horiz = TRUE, xlim = c(0, 
        upper), col = rev(cols), border = NA, las = 1, xlab = "", main = "", cex.names = label_cex, axes = FALSE, 
        axisnames = TRUE, xaxs = "i")
    show_axis <- if (is.null(dots$axes)) {
        TRUE
    }
    else isTRUE(dots$axes)
    args <- utils::modifyList(defaults, dots)
    args$axes <- FALSE
    positions <- do.call(graphics::barplot, args)
    annotation_x <- rev(scores) + 0.025 * maximum
    annotation_end <- graphics::grconvertX(annotation_x, from = "user", to = "inches") + rs_m2_width(annotations, 
        annotation_cex)
    b <- rs_m2_bounds()
    rs_m2_geometry("candidate annotation right boundary", max(annotation_end), b["right"])
    graphics::text(annotation_x, positions, labels = annotations, adj = 0, cex = annotation_cex)
    if (show_axis) {
        rs_m2_numeric_axis(0.82, grouped = TRUE)
    }
    graphics::box(bty = "l", col = "#9099A3")
    rs_m2_draw_header(header)
    rs_m2_draw_bottom(bottom)
    invisible(NULL)
}

# --------------------------------------------------------------
# Allocation sensitivity rendering.
# --------------------------------------------------------------

rs_m2_draw_sensitivity <- function(shares, yf, yg, ids, xr, padding, navy, orange, ...) {
    rs_m2_dimensions()
    old <- graphics::par(c("mar", "mai", "cex", "csi", "mex", "family", "mgp", "las", "cex.axis", "xpd"))
    on.exit(rs_m2_restore_state(old), add = TRUE)
    graphics::par(family = "serif", mgp = c(2, 0.65, 0))
    size <- rs_m2_dimensions()
    dots <- list(...)
    title <- if (is.null(dots$main)) {
        "Allocation sensitivity"
    }
    else dots$main
    xlab <- if (is.null(dots$xlab)) {
        "Adaptation share (%)"
    }
    else dots$xlab
    ylab <- if (is.null(dots$ylab)) {
        "Selected strategy"
    }
    else dots$ylab
    header <- rs_m2_header_plan(title)
    bottom <- rs_m2_bottom_plan(xlab, extra_axis_gap = 0.12)
    legend_labels <- c("Minimum MSE (F)", "Conservative (G)")
    legend_cex <- 0.76
    legend_width <- sum(rs_m2_width(legend_labels, legend_cex)) + 0.85
    horizontal <- legend_width <= size[1] - 0.35
    legend_height <- if (horizontal) {
        0.31
    }
    else {
        0.51
    }
    header$margin <- header$margin + legend_height + 0.08
    ylabel <- rs_m2_left_label_plan(ids, ylab, bottom$margin, header$margin,
        axis_cex = 0.83, label_cex = 0.82)
    graphics::par(mai = c(bottom$margin, ylabel$margin, header$margin, 0.2))
    pin <- rs_m2_plot_space()
    dots$main <- NULL
    dots$xlab <- NULL
    dots$ylab <- NULL
    defaults <- list(x = shares, y = yf, type = "n", xlim = xr + c(-padding, padding), ylim = c(0.5, 
        5.5), xaxt = "n", yaxt = "n", xlab = "", ylab = "", main = "", bty = "l")
    do.call(graphics::plot.default, utils::modifyList(defaults, dots))
    axis_labels <- sprintf("%.0f", shares)
    axis_cex <- rs_m2_axis_cex(shares, axis_labels, cex = 0.83, side = 1)
    graphics::axis(1, at = shares, labels = axis_labels, cex.axis = axis_cex, gap.axis = -1)
    graphics::axis(2, at = seq_along(ids), labels = ids, las = 1, gap.axis = -1, cex.axis = 0.83)
    rs_m2_draw_left_label(ylabel)
    graphics::abline(h = seq_along(ids), col = "#E3E8ED", lty = 3)
    graphics::points(shares, yf + 0.1, pch = 16, col = navy, cex = 1.25)
    graphics::points(shares, yg - 0.1, pch = 17, col = orange, cex = 1.15)
    b <- rs_m2_bounds()
    fig <- graphics::par("fig")
    dev <- grDevices::dev.size("in")
    midpoint <- mean(c(fig[1], fig[2])) * dev[1]
    legend_args <- list(x = graphics::grconvertX(midpoint, "inches", "user"), y = graphics::grconvertY(b["top"] + 
        legend_height + 0.035, "inches", "user"), legend = legend_labels, pch = c(16, 17), col = c(navy, 
        orange), bty = "n", cex = legend_cex, horiz = horizontal, xjust = 0.5, yjust = 1, xpd = NA)
    measured <- do.call(graphics::legend, c(legend_args, list(plot = FALSE)))
    rect <- measured$rect
    legend_bottom <- graphics::grconvertY(rect$top - rect$h, "user", "inches")
    legend_left <- graphics::grconvertX(rect$left, "user", "inches")
    legend_right <- graphics::grconvertX(rect$left + rect$w, "user", "inches")
    rs_m2_geometry("legend separation from observations", b["top"] + 0.025, legend_bottom)
    rs_m2_geometry("legend left boundary", fig[1] * dev[1] + 0.02, legend_left)
    rs_m2_geometry("legend right boundary", legend_right, fig[2] * dev[1] - 0.02)
    do.call(graphics::legend, legend_args)
    rs_m2_draw_header(header)
    rs_m2_draw_bottom(bottom)
    invisible(NULL)
}

# --------------------------------------------------------------
# Paired risk comparison rendering.
#
# Original point estimates, confidence limits, grouping,
# symbols, cap height and reference lines are preserved.
# --------------------------------------------------------------

rs_m2_draw_comparison <- function(tab, labels, rule_label, positions, subtitle, by_scenario, navy, orange, 
    ...) {
    rs_m2_dimensions()
    old <- graphics::par(c("mar", "mai", "cex", "csi", "mex", "family", "mgp", "las", "cex.axis", "xpd"))
    on.exit(rs_m2_restore_state(old), add = TRUE)
    graphics::par(family = "serif", mgp = c(1.9, 0.55, 0), cex.axis = 0.85)
    size <- rs_m2_dimensions()
    dots <- list(...)
    title <- if (is.null(dots$main)) {
        "Paired risk comparison"
    }
    else dots$main
    xlab <- if (is.null(dots$xlab)) {
        "Selected target-risk difference"
    }
    else dots$xlab
    scenario <- if (by_scenario) {
        paste("Scenario:", as.character(tab$scenario[1L]))
    }
    else character()
    subtitle_lines <- strsplit(subtitle, " | ", fixed = TRUE)[[1]]
    header <- rs_m2_header_plan(title, subtitle = subtitle_lines, scenario = scenario)
    bottom <- rs_m2_bottom_plan(xlab, footer = "F: Minimum MSE    G: Conservative")
    base_cex <- 0.83
    label_width <- min(2.65, size[1] * 0.4) - 0.2
    label_width <- max(0.75, label_width)
    displayed_labels <- rs_m2_wrap(labels, width = label_width, cex = base_cex)
    left <- max(0.85, max(rs_m2_width(displayed_labels, base_cex)) + 0.23)
    graphics::par(mai = c(bottom$margin, left, header$margin, 0.22))
    pin <- rs_m2_plot_space()
    n <- nrow(tab)
    label_heights <- rs_m2_height(displayed_labels, base_cex)
    row_height <- pin[2]/(n * 1.08)
    label_cex <- base_cex * min(1, (row_height - 0.045)/max(label_heights))
    if (!is.finite(label_cex) || label_cex < 0.6) {
        rs_m2_space_error("comparison rows cannot accommodate their labels")
    }
    rs_m2_geometry("comparison row label height", max(rs_m2_height(displayed_labels, label_cex)) + 0.045, 
        row_height)
    interval_lower <- tab$simultaneous_lower
    interval_upper <- tab$simultaneous_upper
    point_estimate <- tab$selected_risk_difference
    x_range <- range(c(0, interval_lower, interval_upper, point_estimate))
    span <- diff(x_range)
    if (span <= 0) 
        span <- 0.01
    limits <- x_range + c(-0.1, 0.1) * span
    colors <- ifelse(rule_label == "F", navy, orange)
    symbols <- ifelse(rule_label == "F", 16, 17)
    dots$main <- NULL
    dots$xlab <- NULL
    defaults <- list(x = point_estimate, y = positions, type = "n", xlim = limits, ylim = c(0.5, n + 
        0.5), axes = FALSE, xlab = "", ylab = "", main = "")
    do.call(graphics::plot.default, utils::modifyList(defaults, dots))
    rs_m2_numeric_axis(0.82)
    rs_m2_geometry("comparison category-label width", max(rs_m2_width(displayed_labels, label_cex)) + 
        0.17, graphics::par("mai")[2])
    graphics::axis(2, at = positions, labels = displayed_labels, las = 1, tick = FALSE, cex.axis = label_cex, 
        gap.axis = -1)
    usr <- graphics::par("usr")
    rs_m2_geometry("confidence interval right boundary", max(c(0, interval_upper, point_estimate)), usr[2])
    rs_m2_geometry("confidence interval left boundary", usr[1], min(c(0, interval_lower, point_estimate)))
    graphics::box(bty = "l", col = "#9099A3")
    graphics::abline(v = 0, lty = 2, col = "#858D96")
    graphics::segments(interval_lower, positions, interval_upper, positions, col = colors, lwd = 2.3)
    cap_height <- 0.07
    graphics::segments(interval_lower, positions - cap_height, interval_lower, positions + cap_height, 
        col = colors, lwd = 2)
    graphics::segments(interval_upper, positions - cap_height, interval_upper, positions + cap_height, 
        col = colors, lwd = 2)
    graphics::points(point_estimate, positions, pch = symbols, col = colors, cex = 1.18)
    rs_m2_draw_header(header)
    rs_m2_draw_bottom(bottom)
    invisible(NULL)
}



rs_m2_restore_state <- function(old) {
    problems <- character()
    eq <- function(x, y) {
        isTRUE(all.equal(x, y, tolerance = 1e-12))
    }
    restore <- function(name, value) {
        tryCatch({
            if (!eq(graphics::par(name), value)) {
                graphics::par(stats::setNames(list(value), name))
            }
        }, error = function(e) {
            problems <<- c(problems, paste(name, conditionMessage(e)))
        })
    }
    for (name in c("cex", "mex")) {
        restore(name, old[[name]])
    }
    ordinary <- setdiff(names(old), c("mar", "mai", "cex", "csi", "mex"))
    for (name in ordinary) {
        restore(name, old[[name]])
    }
    restore("mar", old$mar)
    tryCatch({
        current <- graphics::par(names(old))
        explicit <- setdiff(names(old), c("mai", "csi"))
        incorrect <- explicit[!vapply(explicit, function(name) {
            eq(current[[name]], old[[name]])
        }, logical(1))]
        if (length(incorrect)) {
            problems <- c(problems, paste("Explicit settings not restored:", paste(incorrect, collapse = ", ")))
        }
        expected_mai <- if (eq(current$csi, old$csi)) {
            old$mai
        }
        else {
            old$mar * current$csi * old$mex
        }
        if (!eq(current$mai, expected_mai)) {
            problems <- c(problems, "Physical-margin restoration mismatch.")
        }
    }, error = function(e) {
        problems <<- c(problems, conditionMessage(e))
    })
    if (length(problems)) {
        message("ridgeShift graphical cleanup issue: ", paste(problems, collapse = "; "))
    }
    invisible(!length(problems))
}




rs_m2_format_axis <- function(at) {

  stopifnot(
    is.numeric(at),
    all(is.finite(at))
  )

  # Group ordinary large values with commas.
  # Retain a sensible scientific representation for
  # extremely small or extremely large magnitudes.

  nonzero <- abs(at[at != 0])

  if (!length(nonzero)) {
    return(rep("0", length(at)))
  }

  magnitude <- max(nonzero)

  spacing <- if (length(unique(at)) > 1L) {

    min(diff(sort(unique(at))))

  } else {

    magnitude
  }

  if (magnitude >= 1e12 ||
      (magnitude < 1e-5 && magnitude > 0)) {

    for (digits in 4:15) {

      labels <- format(
        at,
        scientific = TRUE,
        trim = TRUE,
        digits = digits
      )

      labels[at == 0] <- "0"

      if (!anyDuplicated(labels)) {
        return(labels)
      }
    }
  }

  decimals <- if (spacing >= 1) {

    0L

  } else {

    min(
      15L,
      max(0L, ceiling(-log10(spacing)) + 1L)
    )
  }

  # Increase decimal precision if necessary to preserve
  # distinct tick labels.

  for (d in seq.int(decimals, 15L)) {

    labels <- formatC(
      at,
      format = "f",
      digits = d,
      big.mark = ","
    )

    if (d > 0L) {

      labels <- sub(
        "0+$", "", labels
      )

      labels <- sub(
        "\\.$", "", labels
      )
    }

    labels[at == 0] <- "0"

    if (!anyDuplicated(labels)) {

      return(labels)
    }
  }

  format(
    at,
    scientific = TRUE,
    trim = TRUE,
    digits = 16
  )
}

# Measured vertical-axis label layout in physical device coordinates.
rs_m2_left_label_plan <- function(ticks, label, bottom, top,
                                  axis_cex = .82, label_cex = .82) {
    size <- rs_m2_dimensions()
    cex <- rs_m2_fit_text(label, label_cex, size[2L] - bottom - top - .10,
                          minimum = .60)
    height <- max(rs_m2_height(label, cex), 0)
    width <- max(rs_m2_width(ticks, axis_cex), 0)
    list(label = label, cex = cex, height = height, tick_width = width,
         margin = max(.78, .12 + height + .12 + width + .22))
}

rs_m2_draw_left_label <- function(plan) {
    if (!nzchar(plan$label)) return(invisible(NULL))
    b <- rs_m2_bounds()
    fig <- graphics::par("fig")
    dev <- grDevices::dev.size("in")
    left <- fig[1L] * dev[1L]
    x <- left + .12 + plan$height / 2
    rs_m2_geometry("vertical axis title and tick separation",
        x + plan$height / 2 + .12 + plan$tick_width + .22, b["left"])
    rs_m2_geometry("vertical axis title height",
        rs_m2_width(plan$label, plan$cex), b["top"] - b["bottom"])
    rs_m2_inch_text(x, mean(b[c("bottom", "top")]), plan$label,
                   cex = plan$cex, srt = 90)
    invisible(NULL)
}
