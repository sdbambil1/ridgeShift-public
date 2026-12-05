

# ============================================================
# ridgeShift reporting regression tests
#
# All fixtures use synthetic observations.
# No browser, PDF, or research simulation is required.
# ============================================================

report_test_fixture <- function() {

  set.seed(1998)

  sx <- matrix(rnorm(240), ncol = 2)
  tx <- matrix(rnorm(120), ncol = 2)

  colnames(sx) <- colnames(tx) <- c("x1", "x2")

  sy <- 1 + sx[, 1] - 0.5 * sx[, 2] + rnorm(120)
  ty <- 1.4 + tx[, 1] - 0.5 * tx[, 2] + rnorm(60)

  target_order <- sample.int(60)

  set.seed(1998)

  fit <- ridgeShift::rs_update(
    source_x = sx,
    source_y = sy,
    target_x = tx,
    target_y = ty,
    allocation = 0.5,
    target_order = target_order
  )

  set.seed(1998)

  profile <- ridgeShift::rs_sensitivity(
    source_x = sx,
    source_y = sy,
    target_x = tx,
    target_y = ty,
    allocations = c(0.4, 0.6),
    target_order = target_order
  )

  list(fit = fit, profile = profile)
}

report_test_comparison <- function() {

  d <- data.frame(
    scenario = c("<script>&demo", "scenario B"),
    budget = c(20L, 20L),
    rule = c("F", "G"),
    n_pairs = c(20L, 20L),
    selected_risk_difference = c(0.04, -0.02),
    selected_risk_mcse = c(0.01, 0.01),
    simultaneous_lower = c(0.01, -0.05),
    simultaneous_upper = c(0.07, 0.01),
    oracle_risk_difference = c(0.005, -0.005),
    regret_difference = c(0.035, -0.015),
    stringsAsFactors = FALSE
  )

  structure(
    list(summary = d, method = "student_t"),
    class = "ridge_risk_comparison"
  )
}

# Normalize console wrapping before checking prose.

normalize_report_text <- function(x) {
  gsub(
    "[[:space:]]+",
    " ",
    paste(x, collapse = " ")
  )
}

testthat::test_that(
  "report returns correct statistical tables",
  {

    fixture <- report_test_fixture()
    comparison <- report_test_comparison()

    tables <- NULL

    output <- utils::capture.output({

      tables <- ridgeShift::rs_report(
        fit = fixture$fit,
        profile = fixture$profile,
        comparison = comparison,
        display = FALSE,
        plots = FALSE
      )

    })

    testthat::expect_named(
      tables,
      c(
        "1. Candidate performance",
        "2. Model selection",
        "3. Allocation decisions",
        "4. Allocation candidate performance",
        "5. Paired risk comparison"
      )
    )

    testthat::expect_equal(nrow(tables[[1]]), 5L)
    testthat::expect_equal(nrow(tables[[2]]), 2L)
    testthat::expect_equal(nrow(tables[[3]]), 4L)
    testthat::expect_equal(nrow(tables[[4]]), 10L)
    testthat::expect_equal(nrow(tables[[5]]), 2L)

    testthat::expect_true(
      all(is.finite(tables[[1]]$Validation_MSE))
    )

    testthat::expect_true(
      all(tables[[2]]$Selected %in% LETTERS[1:5])
    )

    testthat::expect_equal(
      tables[[5]]$Risk_Difference,
      comparison$summary$selected_risk_difference
    )

    testthat::expect_identical(
      tables[[5]]$Method,
      rep("student_t", 2L)
    )

    # The output is line-wrapped, so check the
    # normalized text rather than individual lines.

    printed <- normalize_report_text(output)

    testthat::expect_match(
      printed,
      "Interpretation:",
      fixed = TRUE
    )

    testthat::expect_match(
      printed,
      "not exact target-population risks",
      fixed = TRUE
    )

    testthat::expect_match(
      printed,
      "do not establish an optimal allocation",
      fixed = TRUE
    )
  }
)

testthat::test_that(
  "report interpretations distinguish rule selections",
  {

    interpret <- getFromNamespace(
      "rs_report_interpret",
      "ridgeShift"
    )

    selections <- data.frame(
      Rule = c(
        "Minimum MSE (F)",
        "Conservative (G)"
      ),
      Selected = c("B", "B"),
      Strategy = c(
        "Recalibrate intercept",
        "Recalibrate intercept"
      ),
      Validation_MSE = c(0.8, 0.8),
      stringsAsFactors = FALSE
    )

    agreement <- interpret(
      list("2. Model selection" = selections)
    )[[1]]

    testthat::expect_match(
      agreement,
      "agree for this fitted split",
      fixed = TRUE
    )

    selections$Selected[2] <- "A"
    selections$Strategy[2] <- "Retain source"
    selections$Validation_MSE[2] <- 0.9

    disagreement <- interpret(
      list("2. Model selection" = selections)
    )[[1]]

    testthat::expect_match(
      disagreement,
      "disagreement does not, by itself",
      fixed = TRUE
    )

    testthat::expect_match(
      disagreement,
      "target risk",
      fixed = TRUE
    )
  }
)

testthat::test_that(
  "report interprets paired confidence intervals",
  {

    interpret <- getFromNamespace(
      "rs_report_interpret",
      "ridgeShift"
    )

    tab <- data.frame(
      Rule = c(
        "Minimum MSE (F)",
        "Conservative (G)"
      ),
      Risk_Difference = c(0.04, -0.02),
      CI_Lower = c(0.01, -0.05),
      CI_Upper = c(0.07, 0.01),
      Replications = c(20L, 20L)
    )

    text <- interpret(
      list("5. Paired risk comparison" = tab)
    )[[1]]

    testthat::expect_match(
      text,
      "excludes zero",
      fixed = TRUE
    )

    testthat::expect_match(
      text,
      "includes zero",
      fixed = TRUE
    )

    testthat::expect_match(
      text,
      "relatively few replications",
      fixed = TRUE
    )

    tab$Replications <- c(100L, 100L)

    text_larger <- interpret(
      list("5. Paired risk comparison" = tab)
    )[[1]]

    testthat::expect_false(
      grepl(
        "relatively few replications",
        text_larger,
        fixed = TRUE
      )
    )

    testthat::expect_length(
      interpret(list()),
      0L
    )
  }
)

testthat::test_that(
  "report handles ties and missing finite MSE values",
  {

    interpret <- getFromNamespace(
      "rs_report_interpret",
      "ridgeShift"
    )

    candidates <- data.frame(
      Strategy = c("A", "B", "C"),
      Validation_MSE = c(1, 1, Inf)
    )

    tied <- interpret(
      list("1. Candidate performance" = candidates)
    )[[1]]

    testthat::expect_match(
      tied,
      "Strategy A, B",
      fixed = TRUE
    )

    candidates$Validation_MSE[] <- Inf

    testthat::expect_length(
      interpret(
        list("1. Candidate performance" = candidates)
      ),
      0L
    )
  }
)

testthat::test_that(
  "both HTML reporting implementations escape content",
  {

    comparison <- report_test_comparison()

    pages <- list()

    old_viewer <- getOption("viewer")

    on.exit(
      options(viewer = old_viewer),
      add = TRUE
    )

    options(
      viewer = function(url) {

        pages[[length(pages) + 1L]] <<- paste(
          readLines(url, warn = FALSE),
          collapse = "\n"
        )

        invisible(NULL)
      }
    )

    base_report <- getFromNamespace(
      "rs_report_base",
      "ridgeShift"
    )

    invisible(utils::capture.output(
      base_report(
        comparison = comparison,
        display = TRUE,
        plots = FALSE
      )
    ))

    invisible(utils::capture.output(
      ridgeShift::rs_report(
        comparison = comparison,
        display = TRUE,
        plots = FALSE
      )
    ))

    testthat::expect_length(pages, 2L)

    for (html in pages) {

      testthat::expect_match(
        html,
        "&lt;script&gt;&amp;demo",
        fixed = TRUE
      )

      testthat::expect_false(
        grepl(
          "<script>&demo",
          html,
          fixed = TRUE
        )
      )

      testthat::expect_match(
        html,
        "<table>",
        fixed = TRUE
      )

      testthat::expect_match(
        html,
        "Paired risk comparison",
        fixed = TRUE
      )
    }

    testthat::expect_match(
      pages[[2]],
      "Interpretation.",
      fixed = TRUE
    )
  }
)

testthat::test_that(
  "report rejects invalid inputs",
  {

    testthat::expect_error(
      ridgeShift::rs_report(
        display = FALSE,
        plots = FALSE
      ),
      "at least one"
    )

    comparison <- report_test_comparison()

    for (digits in c(0, 13, NA_real_)) {

      testthat::expect_error(
        ridgeShift::rs_report(
          comparison = comparison,
          digits = digits,
          display = FALSE,
          plots = FALSE
        )
      )
    }

    malformed <- comparison
    malformed$summary$selected_risk_mcse <- NULL

    testthat::expect_error(
      ridgeShift::rs_report(
        comparison = malformed,
        display = FALSE,
        plots = FALSE
      )
    )

    wrong_class <- comparison
    class(wrong_class) <- "unknown_comparison"

    testthat::expect_error(
      ridgeShift::rs_report(
        comparison = wrong_class,
        display = FALSE,
        plots = FALSE
      )
    )
  }
)


