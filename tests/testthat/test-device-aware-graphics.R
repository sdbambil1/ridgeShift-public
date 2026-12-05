
# Graphical fixtures contain only the fields used by the
# established plotting methods. They are not research estimates.

m2_graphics_fixtures <- function() {

  scores <- c(
    A = 179660.86,
    B = 80130.5326,
    C = 178651.34,
    D = 12588.8924,
    E = 9896.4272
  )

  fit <- structure(
    list(
      decisions = list(
        F = list(
          selected = "E",
          validation_mse = scores
        ),
        G = list(selected = "E")
      )
    ),
    class = "ridge_shift"
  )

  allocations <- seq(0.2, 0.8, by = 0.1)

  sensitivity <- structure(
    list(
      decisions = data.frame(
        allocation = rep(allocations, 2),
        rule = rep(
          c("F", "G"),
          each = length(allocations)
        ),
        selected = rep(
          "E",
          2 * length(allocations)
        )
      )
    ),
    class = "ridge_sensitivity"
  )

  comparison <- structure(
    list(
      summary = data.frame(
        scenario = rep("EuStockMarkets", 2),
        budget = rep(660L, 2),
        rule = c("F", "G"),
        selected_risk_difference = c(-45, -42),
        simultaneous_lower = c(-56, -54),
        simultaneous_upper = c(-34, -30)
      ),
      allocations = c(0.5, 0.8),
      conf_level = 0.95,
      method = "normal"
    ),
    class = "ridge_risk_comparison"
  )

  list(
    fit = fit,
    sensitivity = sensitivity,
    comparison = comparison
  )
}

m2_draw_test <- function(
  object, width, height,
  allow_space_error = FALSE,
  ...
) {

  path <- tempfile(fileext = ".png")

  ragg::agg_png(
    path,
    width = width,
    height = height,
    units = "in",
    res = 120
  )

  device <- grDevices::dev.cur()

  on.exit({

    if (device %in% grDevices::dev.list()) {
      grDevices::dev.off(device)
    }

    unlink(path)

  }, add = TRUE)

  parameters <- c(
    "mar", "mai", "family",
    "cex", "cex.axis",
    "mgp", "xpd"
  )

  before <- graphics::par(parameters)
  original <- serialize(object, NULL)

  result <- tryCatch({

    graphics::plot(object, ...)
    NULL

  }, error = identity)

  if (allow_space_error && inherits(result, "error")) {

    testthat::expect_match(
      conditionMessage(result),
      "Enlarge the RStudio Plots pane",
      fixed = TRUE
    )

  } else {

    testthat::expect_null(result)
  }

  testthat::expect_equal(
    graphics::par(parameters),
    before,
    tolerance = 1e-12
  )

  testthat::expect_identical(
    serialize(object, NULL),
    original
  )

  invisible(result)
}

testthat::test_that(
  "academic plots respond to representative device dimensions",
  {

    fixtures <- m2_graphics_fixtures()

    sizes <- rbind(
      c(4, 3),
      c(5, 4),
      c(7, 5),
      c(10, 6),
      c(10, 3.8),
      c(4, 8),
      c(3.4, 4.7)
    )

    for (i in seq_len(nrow(sizes))) {

      for (object in fixtures) {

        m2_draw_test(
          object,
          sizes[i, 1],
          sizes[i, 2],
          allow_space_error = (
            sizes[i, 1] < 5 ||
            sizes[i, 2] < 4
          )
        )
      }
    }
  }
)

testthat::test_that(
  "candidate annotations preserve precision and fitted values",
  {

    x <- m2_graphics_fixtures()$fit

    for (factor in c(1e-5, 1, 1e5)) {

      y <- x

      y$decisions$F$validation_mse <-
        x$decisions$F$validation_mse * factor

      m2_draw_test(y, 7, 5)
    }

    x$decisions$G$selected <- "D"

    m2_draw_test(x, 5, 4)

    names(x$decisions$F$validation_mse) <- c(
      "Retain source",
      "Intercept recalibration",
      "Retune penalty",
      "Pooled ridge",
      "Target-only ridge"
    )

    x$decisions$F$selected <- "Target-only ridge"
    x$decisions$G$selected <- "Pooled ridge"

    m2_draw_test(x, 10, 6)
  }
)

testthat::test_that(
  "sensitivity legends remain separate across selection patterns",
  {

    x <- m2_graphics_fixtures()$sensitivity

    m2_draw_test(x, 5, 4)

    x$decisions$selected <- ifelse(
      x$decisions$rule == "F",
      "E", "A"
    )

    m2_draw_test(x, 5, 4)

    x$decisions$selected <- rep(
      LETTERS[1:5],
      length.out = nrow(x$decisions)
    )

    m2_draw_test(x, 7, 5)

    x$decisions <- data.frame(
      allocation = rep(
        seq(0.2, 0.8, length.out = 13),
        2
      ),
      rule = rep(c("F", "G"), each = 13),
      selected = rep("E", 26)
    )

    m2_draw_test(x, 10, 6)
  }
)

testthat::test_that(
  "comparison headers and labels accommodate inference settings",
  {

    x <- m2_graphics_fixtures()$comparison

    for (method in c(
      "normal", "student_t", "bootstrap_t"
    )) {

      x$method <- method

      m2_draw_test(x, 5, 4)
    }

    x$summary$scenario <-
      "Target distribution with substantial predictor-effect variation"

    m2_draw_test(x, 7, 5)

    m2_draw_test(
      x, 7, 5,
      by_scenario = TRUE
    )

    x$summary <- rbind(
      x$summary,
      transform(
        x$summary,
        scenario = "Second target distribution",
        budget = 200L
      )
    )

    m2_draw_test(x, 10, 6)

    m2_draw_test(
      x, 7, 5,
      by_scenario = TRUE
    )

    x$summary$selected_risk_difference <- c(
      -0.001, 0.002, 0, 0.001
    )

    x$summary$simultaneous_lower <-
      x$summary$selected_risk_difference - 0.01

    x$summary$simultaneous_upper <-
      x$summary$selected_risk_difference + 0.01

    m2_draw_test(x, 10, 6)
  }
)

testthat::test_that(
  "undersized devices produce informative errors and restore state",
  {

    fixtures <- m2_graphics_fixtures()

    for (object in fixtures) {

      result <- m2_draw_test(
        object, 1.8, 1.8,
        allow_space_error = TRUE
      )

      testthat::expect_s3_class(
        result, "error"
      )
    }
  }
)

testthat::test_that(
  "academic graphical version attributes remain compatible",
  {

    ns <- asNamespace("ridgeShift")

    for (method in c(
      "plot.ridge_shift",
      "plot.ridge_sensitivity",
      "plot.ridge_risk_comparison"
    )) {

      testthat::expect_identical(
        attr(
          get(method, envir = ns),
          "ridgeShift_plot_version"
        ),
        "academic-v3"
      )
    }
  }
)



testthat::test_that(
  "M2C numerical-axis formatting preserves distinct values",
  {

    formatter <- getFromNamespace(
      "rs_m2_format_axis",
      "ridgeShift"
    )

    testthat::expect_identical(
      formatter(c(0, 100000, 200000)),
      c("0", "100,000", "200,000")
    )

    testthat::expect_identical(
      formatter(c(-100000, 0, 100000)),
      c("-100,000", "0", "100,000")
    )

    for (ticks in list(
      c(-0.01, 0, 0.01),
      c(0.001, 0.002, 0.003),
      c(0, 0.125, 0.25),
      c(0, 1e-9, 2e-9),
      c(0, 1e13, 2e13)
    )) {

      labels <- formatter(ticks)

      testthat::expect_length(
        labels,
        length(ticks)
      )

      testthat::expect_false(
        anyDuplicated(labels) > 0
      )
    }

  }
)

testthat::test_that("M2C rendering failures preserve nondefault graphical settings", {
    objects <- m2_graphics_fixtures()
    for (object in objects) {
        path <- tempfile(fileext = ".png")
        ragg::agg_png(path, width = 7, height = 5, units = "in", res = 120)
        device <- grDevices::dev.cur()
        tryCatch({
            graphics::par(mar = c(3, 3, 2, 1), family = "sans", cex = 0.9, cex.axis = 0.77, mgp = c(1.8, 
                0.6, 0), las = 2, xpd = TRUE)
            monitored <- unique(c(c("mar", "mai", "family", "cex", "cex.axis", "mgp", "las", "xpd"), 
                "mex", "csi"))
            {
                graphics::plot.new()
                graphics::par(mar = c(3, 3, 2, 1))
                before <- graphics::par(monitored)
            }
            original <- serialize(object, NULL)
            testthat::expect_error(graphics::plot(object), NA)
            testthat::expect_equal(graphics::par(monitored), before, tolerance = 1e-12)
            error <- tryCatch({
                graphics::plot(object, xlim = c(NA_real_, NA_real_))
                NULL
            }, error = identity)
            testthat::expect_s3_class(error, "error")
            if (inherits(error, "error")) {
                testthat::expect_false(grepl("invalid value specified for graphical parameter \"pin\"", 
                  conditionMessage(error), fixed = TRUE))
            }
            testthat::expect_equal(graphics::par(monitored), before, tolerance = 1e-12)
            testthat::expect_identical(serialize(object, NULL), original)
            testthat::expect_error(graphics::plot(object), NA)
            testthat::expect_equal(graphics::par(monitored), before, tolerance = 1e-12)
        }, finally = {
            grDevices::dev.off(device)
            unlink(path)
        })
    }
})



 testthat::test_that("M2 final initialization-dependent graphical restoration", {
    fixtures <- m2_graphics_fixtures()
    fields <- c("mar", "mai", "cex", "csi", "mex", "family", "mgp", "las", "cex.axis", "xpd")
    explicit <- setdiff(fields, c("mai", "csi"))
    eq <- function(x, y) {
        isTRUE(all.equal(x, y, tolerance = 1e-12))
    }
    for (object in fixtures) {
        for (initialized in c(FALSE, TRUE)) {
            path <- tempfile(fileext = ".png")
            ragg::agg_png(path, width = 7, height = 5, units = "in", res = 120)
            device <- grDevices::dev.cur()
            tryCatch({
                graphics::par(mar = c(3, 3, 2, 1), family = "sans", cex = 0.9, cex.axis = 0.77, mgp = c(1.8, 
                  0.6, 0), las = 2, xpd = TRUE)
                if (initialized) {
                  graphics::par(mex = 1.2)
                  graphics::plot.new()
                  graphics::par(mar = c(3, 3, 2, 1))
                }
                original <- serialize(object, NULL)
                for (operation in c("success", "invalid", "subsequent")) {
                  before <- graphics::par(fields)
                  messages <- character()
                  warnings <- character()
                  problem <- tryCatch(withCallingHandlers({
                    if (operation == "invalid") {
                      graphics::plot(object, xlim = c(NA_real_, NA_real_))
                    }
                    else {
                      graphics::plot(object)
                    }
                    NULL
                  }, message = function(m) {
                    messages <<- c(messages, conditionMessage(m))
                    invokeRestart("muffleMessage")
                  }, warning = function(w) {
                    warnings <<- c(warnings, conditionMessage(w))
                    invokeRestart("muffleWarning")
                  }), error = identity)
                  if (operation == "invalid") {
                    testthat::expect_s3_class(problem, "error")
                    if (inherits(problem, "error")) {
                      testthat::expect_false(grepl("invalid value specified for graphical parameter \"pin\"", 
                        conditionMessage(problem), fixed = TRUE))
                    }
                  }
                  else {
                    testthat::expect_null(problem)
                  }
                  after <- graphics::par(fields)
                  testthat::expect_equal(after[explicit], before[explicit], tolerance = 1e-12)
                  if (initialized) {
                    testthat::expect_equal(after$csi, before$csi, tolerance = 1e-12)
                    expected_mai <- before$mai
                  }
                  else if (eq(after$csi, before$csi)) {
                    expected_mai <- before$mai
                  }
                  else {
                    expected_mai <- before$mar * after$csi * before$mex
                  }
                  testthat::expect_equal(after$mai, expected_mai, tolerance = 1e-12)
                  testthat::expect_length(messages, 0L)
                  testthat::expect_length(warnings, 0L)
                  testthat::expect_identical(serialize(object, NULL), original)
                }
            }, finally = {
                grDevices::dev.off(device)
                unlink(path)
            })
        }
    }
}) 
