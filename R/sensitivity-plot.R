
# Allocation-sensitivity graphics for ridgeShift.
# All computations are performed before plotting.
# This file changes presentation only.


plot.ridge_sensitivity <- function(x, ...) {

  d <- x$decisions

  stopifnot(
    is.data.frame(d),
    all(c("allocation", "rule", "selected") %in% names(d))
  )

  ordered_rule <- function(rule) {
    z <- d[d$rule == rule, , drop = FALSE]
    z[order(z$allocation), , drop = FALSE]
  }

  f <- ordered_rule("F")
  g <- ordered_rule("G")

  stopifnot(
    nrow(f) > 0L,
    nrow(f) == nrow(g),
    isTRUE(all.equal(
      f$allocation, g$allocation,
      tolerance = 0
    ))
  )

  shares <- 100 * f$allocation

  labels <- paste0(
    format(shares, trim = TRUE, digits = 5),
    "%"
  )

  blue <- "#17548A"
  orange <- "#A44519"
  gray <- "#777777"

  has_risk <- all(
    c("selected_risk", "oracle_risk",
      "selection_regret") %in% names(d)
  )

  xr <- range(shares)
  span <- diff(xr)

  if (span == 0) {
    span <- max(1, abs(xr[1L]) * 0.10)
  }

  xlim <- xr + c(-0.045, 0.045) * span

  old <- graphics::par(no.readonly = TRUE)

  on.exit({
    graphics::layout(1L)
    graphics::par(old)
  }, add = TRUE)

  graphics::par(
    family = "serif",
    fg = "#222222",
    col.axis = "#222222",
    col.lab = "#222222",
    mgp = c(2.4, 0.65, 0)
  )

  # Each region has its own allocated space.
  # No legend is drawn inside a statistical panel.

  blank_region <- function() {
    graphics::par(mar = c(0, 0, 0, 0))
    graphics::plot.new()
    graphics::plot.window(
      xlim = c(0, 1),
      ylim = c(0, 1),
      xaxs = "i",
      yaxs = "i"
    )
  }

  header <- function(title, oracle = FALSE) {

    blank_region()

    graphics::text(
      0.5, 0.76,
      title,
      font = 2,
      cex = 1.05
    )

    # Fixed symbol and text positions within the
    # header. These do not touch the plotting panels.

    items <- if (oracle) {
      list(
        list(x = 0.12, text = "Minimum MSE (F)",
             col = blue, pch = 16, lty = 1),
        list(x = 0.43, text = "Conservative (G)",
             col = orange, pch = 1, lty = 2),
        list(x = 0.77, text = "Oracle",
             col = gray, pch = 3, lty = 3)
      )
    } else {
      list(
        list(x = 0.25, text = "Minimum MSE (F)",
             col = blue, pch = 16, lty = 0),
        list(x = 0.59, text = "Conservative (G)",
             col = orange, pch = 1, lty = 0)
      )
    }

    for (item in items) {

      if (item$lty != 0) {
        graphics::segments(
          item$x - 0.035, 0.24,
          item$x + 0.005, 0.24,
          col = item$col,
          lty = item$lty,
          lwd = 1.8
        )
      }

      graphics::points(
        item$x - 0.015,
        0.24,
        pch = item$pch,
        col = item$col,
        cex = 1.0,
        lwd = 1.6
      )

      graphics::text(
        item$x + 0.018,
        0.24,
        item$text,
        adj = c(0, 0.5),
        cex = 0.75
      )
    }
  }

  caption <- function(message) {
    blank_region()

    graphics::text(
      0.5, 0.65,
      message,
      cex = 0.68,
      col = "#555555"
    )
  }

  points_for_rules <- function(yf, yg) {

    # Draw orange open circle first.
    graphics::points(
      shares, yg,
      pch = 1,
      col = orange,
      cex = 1.45,
      lwd = 2
    )

    # Draw blue point at its true location.
    # Identical selections create concentric markers.
    graphics::points(
      shares, yf,
      pch = 16,
      col = blue,
      cex = 0.82
    )
  }

  # ==========================================================
  # Exact target risk and regret
  # ==========================================================

  if (has_risk) {

    numeric_columns <- c(
      "selected_risk",
      "oracle_risk",
      "selection_regret"
    )

    stopifnot(all(vapply(
      d[numeric_columns],
      function(z) is.numeric(z) && all(is.finite(z)),
      logical(1)
    )))

    # Four regions:
    #   1 title and legend
    #   2 target prediction risk
    #   3 selection regret
    #   4 short caption

    graphics::layout(
      matrix(1:4, ncol = 1L),
      heights = c(0.70, 2.6, 2.6, 0.38)
    )

    header(
      "Target prediction risk and selection regret",
      oracle = TRUE
    )

    # Panel A ------------------------------------------

    graphics::par(
      mar = c(0.45, 4.8, 1.25, 0.75)
    )

    values <- c(
      f$selected_risk,
      g$selected_risk,
      f$oracle_risk
    )

    risk_range <- range(values)
    spread <- diff(risk_range)

    padding <- if (spread > 0) {
      0.08 * spread
    } else {
      max(0.01, 0.03 * abs(risk_range[1L]))
    }

    risk_limits <- risk_range + c(-padding, padding)

    graphics::plot(
      shares,
      f$selected_risk,
      type = "n",
      xlim = xlim,
      ylim = risk_limits,
      xaxt = "n",
      las = 1,
      xlab = "",
      ylab = "Target prediction risk",
      main = "",
      ...
    )

    graphics::abline(
      h = graphics::axTicks(2),
      col = "#ECECEC",
      lwd = 0.8
    )

    graphics::lines(
      shares, f$oracle_risk,
      col = gray,
      lty = 3,
      lwd = 1.7
    )

    graphics::points(
      shares, f$oracle_risk,
      pch = 3,
      col = gray,
      cex = 1.0
    )

    graphics::lines(
      shares, f$selected_risk,
      col = blue,
      lwd = 2
    )

    graphics::lines(
      shares, g$selected_risk,
      col = orange,
      lty = 2,
      lwd = 2
    )

    points_for_rules(
      f$selected_risk,
      g$selected_risk
    )

    graphics::mtext(
      "A. Target prediction risk",
      side = 3,
      line = 0.12,
      font = 2,
      cex = 0.82
    )

    # Panel B ------------------------------------------

    graphics::par(
      mar = c(3.4, 4.8, 1.25, 0.75)
    )

    regret_values <- c(
      f$selection_regret,
      g$selection_regret
    )

    regret_max <- max(0, regret_values)

    regret_limits <- c(
      min(0, regret_values),
      if (regret_max > 0) {
        regret_max * 1.08
      } else {
        0.01
      }
    )

    graphics::plot(
      shares,
      f$selection_regret,
      type = "n",
      xlim = xlim,
      ylim = regret_limits,
      xaxt = "n",
      las = 1,
      xlab = "Adaptation share",
      ylab = "Selection regret",
      main = ""
    )

    graphics::abline(
      h = graphics::axTicks(2),
      col = "#ECECEC",
      lwd = 0.8
    )

    graphics::abline(
      h = 0,
      col = gray,
      lty = 3
    )

    graphics::lines(
      shares, f$selection_regret,
      col = blue,
      lwd = 2
    )

    graphics::lines(
      shares, g$selection_regret,
      col = orange,
      lty = 2,
      lwd = 2
    )

    points_for_rules(
      f$selection_regret,
      g$selection_regret
    )

    graphics::axis(
      1,
      at = shares,
      labels = labels
    )

    graphics::mtext(
      "B. Selection regret",
      side = 3,
      line = 0.12,
      font = 2,
      cex = 0.82
    )

    caption(
      paste(
        "One simulated dataset.",
        "Lower values are better;",
        "oracle = lowest-risk fitted candidate."
      )
    )

  } else {

    # ========================================================
    # Selected updating strategy
    # ========================================================

    strategies <- ridge_strategy_names()
    strategy_ids <- names(strategies)

    yf <- match(f$selected, strategy_ids)
    yg <- match(g$selected, strategy_ids)

    stopifnot(
      all(!is.na(yf)),
      all(!is.na(yg))
    )

    graphics::layout(
      matrix(1:3, ncol = 1L),
      heights = c(0.7, 3.8, 0.4)
    )

    header("Selected updating strategy")

    graphics::par(
      mar = c(3.5, 11.8, 0.5, 0.75)
    )

    graphics::plot(
      shares, yf,
      type = "n",
      xlim = xlim,
      ylim = c(0.55, length(strategies) + 0.45),
      xaxt = "n",
      yaxt = "n",
      xlab = "Adaptation share",
      ylab = "",
      main = "",
      ...
    )

    graphics::abline(
      h = seq_along(strategies),
      col = "#ECECEC",
      lty = 3
    )

    graphics::axis(
      1,
      at = shares,
      labels = labels
    )

    graphics::axis(
      2,
      at = seq_along(strategies),
      labels = paste(
        strategy_ids,
        unname(strategies),
        sep = "   "
      ),
      las = 1,
      tick = FALSE,
      cex.axis = 0.79,
      gap.axis = -1
    )

    points_for_rules(yf, yg)

    caption(
      paste(
        "One simulated dataset.",
        "Concentric markers indicate agreement."
      )
    )
  }

  invisible(x)
}
