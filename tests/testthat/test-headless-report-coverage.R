

# ============================================================
# Reporting graphics regression coverage
#
# Headless graphics, synthetic results.
# No graphics files are generated.
# ============================================================

stage18_fixture <- function() {

  mse <- c(
    A = 1.2, B = 0.9, C = 1.3,
    D = 1.1, E = 1.0
  )

  penalties <- c(
    A = 0.01, B = 0.01, C = 0.10,
    D = 0.01, E = 0.001
  )

  fit <- structure(
    list(
      adaptation = seq_len(40L),
      validation = seq_len(40L),
      decisions = list(
        F = list(
          selected = "B",
          validation_mse = mse
        ),
        G = list(selected = "A")
      ),
      selected_penalties = penalties
    ),
    class = "ridge_shift"
  )

  decisions <- data.frame(
    allocation = c(0.4, 0.4, 0.6, 0.6),
    adaptation_n = c(32L, 32L, 48L, 48L),
    validation_n = c(48L, 48L, 32L, 32L),
    rule = c("F", "G", "F", "G"),
    selected = c("B", "A", "E", "E"),
    stringsAsFactors = FALSE
  )

  candidates <- expand.grid(
    allocation = c(0.4, 0.6),
    candidate = LETTERS[1:5],
    KEEP.OUT.ATTRS = FALSE,
    stringsAsFactors = FALSE
  )

  candidates$validation_mse <- rep(
    unname(mse), 2L
  )

  candidates$penalty <- rep(
    unname(penalties), 2L
  )

  profile <- structure(
    list(
      decisions = decisions,
      candidates = candidates
    ),
    class = "ridge_sensitivity"
  )

  comparison <- structure(
    list(
      summary = data.frame(
        scenario = c("synthetic_A", "synthetic_B"),
        budget = c(50L, 100L),
        rule = c("F", "G"),
        n_pairs = c(50L, 50L),
        selected_risk_difference = c(0.03, -0.02),
        selected_risk_mcse = c(0.01, 0.01),
        simultaneous_lower = c(0.01, -0.05),
        simultaneous_upper = c(0.05, 0.01),
        oracle_risk_difference = c(0, 0),
        regret_difference = c(0.03, -0.02),
        stringsAsFactors = FALSE
      ),
      allocations = c(0.5, 0.8),
      conf_level = 0.95,
      family_size = 2L,
      method = "student_t"
    ),
    class = "ridge_risk_comparison"
  )

  list(
    fit = fit,
    profile = profile,
    comparison = comparison
  )
}

# ------------------------------------------------------------
# In-memory graphics helper
#
# Device output may have different representations
# across versions of ragg and R.
#
# We validate the graphics calls and device lifetime,
# not a platform-dependent pixel class.
# ------------------------------------------------------------

stage18_with_graphics <- function(expr) {

  testthat::skip_if_not_installed("ragg")

  device_before <- grDevices::dev.cur()

  capture <- ragg::agg_capture(
    width = 1600,
    height = 1100,
    units = "px",
    res = 120
  )

  device <- grDevices::dev.cur()

  on.exit({

    open <- grDevices::dev.list()

    if (!is.null(open) &&
        device %in% open) {

      grDevices::dev.off(which = device)
    }

  }, add = TRUE)

  testthat::expect_true(
    as.integer(device) > 1L
  )

  result <- force(expr)

  testthat::expect_identical(
    grDevices::dev.cur(),
    device
  )

  # The device provides its image in memory.
  # Do not assume nativeRaster class or numeric storage.
  captured <- capture()

  testthat::expect_false(
    is.null(captured)
  )

  testthat::expect_true(
    length(captured) > 0L
  )

  invisible(result)
}

testthat::test_that(
  "legacy report renders all three plots",
  {

    z <- stage18_fixture()

    original <- serialize(z, NULL)

    base <- getFromNamespace(
      "rs_report_base", "ridgeShift"
    )

    output <- stage18_with_graphics({

      testthat::expect_no_warning(
        utils::capture.output(
          base(
            fit = z$fit,
            profile = z$profile,
            comparison = z$comparison,
            display = FALSE,
            plots = TRUE
          )
        )
      )

    })

    completed <- grep(
      "Displayed plot:",
      output,
      value = TRUE,
      fixed = TRUE
    )

    testthat::expect_length(completed, 3L)

    for (label in c(
      "Candidate validation MSE",
      "Allocation sensitivity",
      "Paired risk comparison"
    )) {

      testthat::expect_true(
        any(grepl(
          label,
          completed,
          fixed = TRUE
        ))
      )
    }

    testthat::expect_identical(
      serialize(z, NULL),
      original
    )
  }
)

testthat::test_that(
  "interpreted reporting exercises plot interface",
  {

    z <- stage18_fixture()

    tables <- stage18_with_graphics({

      result <- NULL

      testthat::expect_no_warning(

        invisible(utils::capture.output({

          result <- ridgeShift::rs_report(
            fit = z$fit,
            profile = z$profile,
            comparison = z$comparison,
            display = FALSE,
            plots = TRUE
          )

        }))

      )

      result
    })

    testthat::expect_length(tables, 5L)

    testthat::expect_equal(
      nrow(tables[[1L]]), 5L
    )

    testthat::expect_equal(
      nrow(tables[[2L]]), 2L
    )
  }
)

testthat::test_that(
  "legacy graphics traps allocation mismatch",
  {

    z <- stage18_fixture()

    z$profile$decisions$allocation[2L] <- 0.45

    base <- getFromNamespace(
      "rs_report_base", "ridgeShift"
    )

    stage18_with_graphics({

      testthat::expect_warning(

        invisible(utils::capture.output(
          base(
            profile = z$profile,
            display = FALSE,
            plots = TRUE
          )
        )),

        "Allocation sensitivity"
      )
    })
  }
)

testthat::test_that(
  "legacy comparison handles zero interval width",
  {

    z <- stage18_fixture()

    z$comparison$summary$selected_risk_difference[] <- 0
    z$comparison$summary$simultaneous_lower[] <- 0
    z$comparison$summary$simultaneous_upper[] <- 0

    base <- getFromNamespace(
      "rs_report_base", "ridgeShift"
    )

    output <- stage18_with_graphics({

      testthat::expect_no_warning(

        utils::capture.output(
          base(
            comparison = z$comparison,
            display = FALSE,
            plots = TRUE
          )
        )

      )
    })

    testthat::expect_true(
      any(grepl(
        "Displayed plot: Paired risk comparison",
        output,
        fixed = TRUE
      ))
    )
  }
)

testthat::test_that(
  "validation rejects malformed source and target data",
  {

    set.seed(1998)

    source <- list(
      x = data.frame(
        x1 = rnorm(30),
        x2 = rnorm(30)
      ),
      y = rnorm(30)
    )

    target <- list(
      x = data.frame(
        x1 = rnorm(25),
        x2 = rnorm(25)
      ),
      y = rnorm(25)
    )

    validate <- ridgeShift::rs_validate_data

    testthat::expect_true(
      validate(source, target)$valid
    )

    testthat::expect_error(
      validate(NULL, target),
      "list containing"
    )

    testthat::expect_error(
      validate(source, NULL),
      "list containing"
    )

    testthat::expect_error(
      validate(source, target, min_source = 1),
      "integer of at least 2"
    )

    testthat::expect_error(
      validate(source, target, min_target = 2.5),
      "integer of at least 2"
    )

    bad <- source
    bad$x <- seq_len(30)

    testthat::expect_error(
      validate(bad, target),
      "data frame or matrix"
    )

    bad <- source
    bad$x <- matrix(
      as.character(seq_len(60)),
      ncol = 2,
      dimnames = list(NULL, c("x1", "x2"))
    )

    testthat::expect_error(
      validate(bad, target),
      "numeric matrix"
    )

    bad <- source
    bad$x$x1 <- as.character(bad$x$x1)

    testthat::expect_error(
      validate(bad, target),
      "nonnumeric predictors"
    )

    bad <- target
    bad$y <- bad$y[-1L]

    testthat::expect_error(
      validate(source, bad),
      "response length"
    )

    bad <- target
    bad$y[1L] <- Inf

    testthat::expect_error(
      validate(source, bad),
      "nonfinite values"
    )

    bad <- source
    bad$x$x1 <- 1

    testthat::expect_warning(
      validate(bad, target, constant = "warn"),
      "Constant predictors"
    )

    testthat::expect_error(
      validate(bad, target, constant = "error"),
      "Constant predictors"
    )

    ignored <- validate(
      bad, target, constant = "ignore"
    )

    testthat::expect_true(ignored$valid)

    testthat::expect_identical(
      ignored$constant_source, "x1"
    )
  }
)


