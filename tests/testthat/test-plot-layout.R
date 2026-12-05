
testthat::test_that(
  "sensitivity plots render at vignette dimensions",
  {

    allocations <- c(0.35, 0.50, 0.75)

    base <- expand.grid(
      allocation = allocations,
      rule = c("F", "G"),
      KEEP.OUT.ATTRS = FALSE,
      stringsAsFactors = FALSE
    )

    base <- base[
      order(base$rule, base$allocation),
      ,
      drop = FALSE
    ]

    base$selected <- c(
      "E", "E", "B",
      "E", "E", "A"
    )

    base$selected_risk <- c(
      1.083, 1.039, 1.041,
      1.083, 1.039, 1.097
    )

    base$oracle_risk <- rep(
      c(1.039, 1.032, 1.038),
      2L
    )

    base$selection_regret <-
      base$selected_risk - base$oracle_risk

    risk_fixture <- structure(
      list(decisions = base),
      class = "ridge_sensitivity"
    )

    strategy_fixture <- structure(
      list(
        decisions = base[
          ,
          c("allocation", "rule", "selected"),
          drop = FALSE
        ]
      ),
      class = "ridge_sensitivity"
    )

    baseline <- serialize(
      list(risk_fixture, strategy_fixture),
      NULL
    )

    # Run at the smaller HTML-vignette figure size.
    # This catches plot-region and margin failures.
    for (size in list(c(7, 5), c(7, 6))) {

      for (fixture in list(
        risk_fixture,
        strategy_fixture
      )) {

        path <- tempfile(fileext = ".pdf")
        tryCatch({

        grDevices::pdf(
          path,
          width = size[1L],
          height = size[2L],
          onefile = TRUE
        )

        result <- tryCatch(
          plot(fixture),
          finally = grDevices::dev.off()
        )

        testthat::expect_s3_class(
          result,
          "ridge_sensitivity"
        )

        testthat::expect_true(
          file.exists(path)
        )

        testthat::expect_gt(
          file.info(path)$size,
          1000
        )

        }, finally = unlink(path))
      }
    }

    # Plotting must never change the fitted decisions.
    testthat::expect_identical(
      serialize(
        list(risk_fixture, strategy_fixture),
        NULL
      ),
      baseline
    )
  }
)
