
testthat::test_that(
  "risk comparison and grouped plotting remain correct",
  {

    scenarios <- c(
      "no_shift",
      "intercept_shift",
      "coefficient_shift"
    )

    budgets <- c(30L, 100L, 300L)

    rules <- c(
      "minimum_mse",
      "conservative"
    )

    fixture <- expand.grid(
      scenario = scenarios,
      budget = budgets,
      rule = rules,
      replication = seq_len(12L),
      allocation = c(0.50, 0.80),
      KEEP.OUT.ATTRS = FALSE,
      stringsAsFactors = FALSE
    )

    # Construct 18 known contrasts.
    # 16 positive, 1 negative, 1 zero.

    delta <- rep(0.20, nrow(fixture))

    negative <- with(
      fixture,
      scenario == "coefficient_shift" &
        budget == 30L &
        rule == "minimum_mse"
    )

    zero <- with(
      fixture,
      scenario == "coefficient_shift" &
        budget == 100L &
        rule == "conservative"
    )

    delta[negative] <- -0.20
    delta[zero] <- 0

    # Keep selected risk above oracle risk.
    fixture$oracle_risk <- 1.00

    fixture$selected_risk <- 1.50 +
      ifelse(
        fixture$allocation == 0.80,
        delta +
          0.01 * (fixture$replication - 6.5),
        0
      )

    fixture$selection_regret <-
      fixture$selected_risk -
      fixture$oracle_risk

    testthat::expect_true(
      all(fixture$selection_regret >= 0)
    )

    # Run package public comparison function
    result <- ridgeShift::rs_compare_risk(
      decisions = fixture,
      allocations = c(0.50, 0.80),
      conf_level = 0.95
    )

    tab <- result$summary

    # Validate class and comparison family
    testthat::expect_s3_class(
      result,
      "ridge_risk_comparison"
    )

    testthat::expect_equal(
      result$family_size,
      18L
    )

    testthat::expect_equal(
      nrow(tab),
      18L
    )

    testthat::expect_equal(
      unname(as.integer(table(tab$scenario))),
      rep(6L, 3L)
    )

    testthat::expect_true(
      all(tab$n_pairs == 12L)
    )

    # Validate simultaneous Bonferroni adjustment
    critical <- stats::qnorm(
      0.05 / (2 * 18),
      lower.tail = FALSE
    )

    testthat::expect_equal(
      result$critical_value,
      critical,
      tolerance = 1e-12
    )

    # Verify confidence interval formulas
    testthat::expect_equal(
      tab$simultaneous_lower,
      tab$selected_risk_difference -
        critical * tab$selected_risk_mcse,
      tolerance = 1e-12
    )

    testthat::expect_equal(
      tab$simultaneous_upper,
      tab$selected_risk_difference +
        critical * tab$selected_risk_mcse,
      tolerance = 1e-12
    )

    # Verify known synthetic directions
    testthat::expect_equal(
      sum(tab$simultaneous_lower > 0),
      16L
    )

    testthat::expect_equal(
      sum(tab$simultaneous_upper < 0),
      1L
    )

    testthat::expect_equal(
      sum(
        tab$simultaneous_lower <= 0 &
          tab$simultaneous_upper >= 0
      ),
      1L
    )

    # Verify the paired risk decomposition
    testthat::expect_equal(
      tab$selected_risk_difference,
      tab$oracle_risk_difference +
        tab$regret_difference,
      tolerance = 1e-12
    )

    # Verify registered S3 plotting method
    plot_method <- utils::getS3method(
      "plot",
      "ridge_risk_comparison"
    )

    testthat::expect_true(
      is.function(plot_method)
    )

    # Exercise public grouped plotting
    plot_file <- tempfile(fileext = ".pdf")
    tryCatch({

    grDevices::pdf(
      plot_file,
      width = 12,
      height = 7,
      onefile = TRUE
    )

    plotted <- tryCatch(
      graphics::plot(
        result,
        by_scenario = TRUE
      ),
      finally = grDevices::dev.off()
    )

    testthat::expect_s3_class(
      plotted,
      "ridge_risk_comparison"
    )

    testthat::expect_true(
      file.exists(plot_file)
    )

    testthat::expect_gt(
      file.info(plot_file)$size,
      0
    )

    }, finally = unlink(plot_file))
  }
)

