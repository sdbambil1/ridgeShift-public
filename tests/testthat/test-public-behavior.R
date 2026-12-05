
# ============================================================
# Public behavior and validation regression tests
# ridgeShift 0.1.0
# ============================================================

rs_public_data <- function() {

  set.seed(1998)

  source_x <- matrix(
    rnorm(160),
    ncol = 2,
    dimnames = list(NULL, c("x1", "x2"))
  )

  target_x <- matrix(
    rnorm(100),
    ncol = 2,
    dimnames = list(NULL, c("x1", "x2"))
  )

  source_y <- (
    source_x[, 1] -
    0.5 * source_x[, 2] +
    rnorm(nrow(source_x))
  )

  target_y <- (
    0.3 +
    target_x[, 1] -
    0.5 * target_x[, 2] +
    rnorm(nrow(target_x))
  )

  truth <- list(
    intercept = 0.3,
    beta = c(1, -0.5),
    covariance = diag(2),
    error_variance = 1
  )

  list(
    source_x = source_x,
    source_y = source_y,
    target_x = target_x,
    target_y = target_y,
    truth = truth
  )
}

rs_public_fit <- function() {

  d <- rs_public_data()

  set.seed(1998)

  fit <- ridgeShift::rs_update(
    d$source_x,
    d$source_y,
    d$target_x,
    d$target_y,
    allocation = 0.5,
    target_parameters = d$truth
  )

  list(fit = fit, data = d)
}

rs_public_decisions <- function() {

  d <- expand.grid(
    scenario = c("intercept_shift", "slope_shift"),
    budget = 50L,
    rule = c("F", "G"),
    replication = seq_len(6L),
    allocation = c(0.4, 0.6),
    KEEP.OUT.ATTRS = FALSE,
    stringsAsFactors = FALSE
  )

  d$oracle_risk <- (
    1 +
    0.01 * d$replication
  )

  d$selected_risk <- (
    d$oracle_risk +
    0.20 +
    ifelse(d$rule == "G", 0.04, 0) +
    ifelse(
      d$allocation == 0.6,
      0.03 + 0.002 * d$replication,
      0
    )
  )

  d$selection_regret <- (
    d$selected_risk - d$oracle_risk
  )

  d
}

# ------------------------------------------------------------
# TEST 1: Fitted-model public display
# ------------------------------------------------------------

testthat::test_that(
  "fitted-model print and summary methods work",
  {

    obj <- rs_public_fit()
    fit <- obj$fit

    printed <- paste(
      capture.output(print(fit)),
      collapse = "\n"
    )

    testthat::expect_true(
      grepl("Ridge update", printed, fixed = TRUE)
    )

    testthat::expect_true(
      grepl("Minimum validation MSE", printed, fixed = TRUE)
    )

    testthat::expect_true(
      grepl("Conservative selection", printed, fixed = TRUE)
    )

    result <- summary(fit)

    testthat::expect_s3_class(
      result,
      "summary.ridge_shift"
    )

    testthat::expect_equal(
      rownames(result$candidates),
      c("A", "B", "C", "D", "E")
    )

    testthat::expect_equal(
      unname(result$candidates$validation_mse),
      unname(fit$decisions$F$validation_mse)
    )

    testthat::expect_equal(
      unname(result$candidates$target_risk),
      unname(
        fit$risk$candidate_risk[
          rownames(result$candidates)
        ]
      )
    )

    testthat::expect_equal(
      result$mean_improvement,
      fit$decisions$G$mean_improvement
    )

    testthat::expect_equal(
      result$standard_error,
      fit$decisions$G$standard_error
    )

    printed_summary <- paste(
      capture.output(print(result)),
      collapse = "\n"
    )

    testthat::expect_true(
      grepl(
        "Candidate scores",
        printed_summary,
        fixed = TRUE
      )
    )

    testthat::expect_true(
      grepl(
        "Mean paired improvement",
        printed_summary,
        fixed = TRUE
      )
    )

    testthat::expect_true(
      grepl(
        "Exact target risk",
        printed_summary,
        fixed = TRUE
      )
    )
  }
)

# ------------------------------------------------------------
# TEST 2: Allocation-sensitivity displays
# ------------------------------------------------------------

testthat::test_that(
  "allocation profile summaries agree with fitted decisions",
  {

    d <- rs_public_data()

    set.seed(1998)

    profile <- ridgeShift::rs_sensitivity(
      d$source_x,
      d$source_y,
      d$target_x,
      d$target_y,
      allocations = c(0.4, 0.6),
      target_parameters = d$truth
    )

    printed <- paste(
      capture.output(print(profile)),
      collapse = "\n"
    )

    testthat::expect_true(
      grepl(
        "Ridge allocation sensitivity",
        printed,
        fixed = TRUE
      )
    )

    testthat::expect_true(
      grepl(
        "Exact target risk",
        printed,
        fixed = TRUE
      )
    )

    result <- summary(profile)

    testthat::expect_s3_class(
      result,
      "summary.ridge_sensitivity"
    )

    testthat::expect_equal(
      nrow(result$decisions),
      nrow(profile$decisions)
    )

    testthat::expect_equal(
      nrow(result$candidates),
      nrow(profile$candidates)
    )

    testthat::expect_true(
      all(result$decisions$selected %in%
            c(
              "Retain source model",
              "Recalibrate intercept",
              "Retune source penalty",
              "Fit pooled ridge",
              "Fit target-only ridge"
            ))
    )

    printed_summary <- paste(
      capture.output(print(result)),
      collapse = "\n"
    )

    testthat::expect_true(
      grepl(
        "Decisions by allocation",
        printed_summary,
        fixed = TRUE
      )
    )

    testthat::expect_true(
      grepl(
        "Candidate scores by allocation",
        printed_summary,
        fixed = TRUE
      )
    )

    testthat::expect_true(
      grepl(
        "Validation rows can differ",
        printed_summary,
        fixed = TRUE
      )
    )
  }
)

# ------------------------------------------------------------
# TEST 3: Comparison printing and numerical consistency
# ------------------------------------------------------------

testthat::test_that(
  "paired-risk comparison printing agrees with calculations",
  {

    decisions <- rs_public_decisions()

    comparison <- ridgeShift::rs_compare_risk(
      decisions,
      allocations = c(0.4, 0.6),
      conf_level = 0.95
    )

    testthat::expect_s3_class(
      comparison,
      "ridge_risk_comparison"
    )

    printed <- paste(
      capture.output(print(comparison)),
      collapse = "\n"
    )

    testthat::expect_true(
      grepl(
        "Paired target-risk comparison",
        printed,
        fixed = TRUE
      )
    )

    testthat::expect_true(
      grepl(
        "Bonferroni simultaneous intervals",
        printed,
        fixed = TRUE
      )
    )

    testthat::expect_true(
      grepl(
        "Selected risk:",
        printed,
        fixed = TRUE
      )
    )

    testthat::expect_true(
      grepl(
        "Descriptive:",
        printed,
        fixed = TRUE
      )
    )

    testthat::expect_true(
      grepl(
        "Negative selected-risk differences",
        printed,
        fixed = TRUE
      )
    )

    # Independently calculate the expected paired
    # risk difference within each replication.
    expected <- (
      0.03 +
      0.002 * seq_len(6L)
    )

    expected_mean <- mean(expected)
    expected_se <- stats::sd(expected) / sqrt(6)

    testthat::expect_equal(
      comparison$family_size,
      4L
    )

    testthat::expect_true(
      all(comparison$summary$n_pairs == 6L)
    )

    testthat::expect_equal(
      unname(
        comparison$summary$selected_risk_difference
      ),
      rep(expected_mean, 4),
      tolerance = 1e-10
    )

    testthat::expect_equal(
      unname(
        comparison$summary$selected_risk_mcse
      ),
      rep(expected_se, 4),
      tolerance = 1e-10
    )

    critical <- stats::qnorm(
      1 - 0.05 / (2 * 4)
    )

    testthat::expect_equal(
      comparison$summary$simultaneous_lower,
      rep(
        expected_mean - critical * expected_se,
        4
      ),
      tolerance = 1e-10
    )

    testthat::expect_equal(
      comparison$summary$simultaneous_upper,
      rep(
        expected_mean + critical * expected_se,
        4
      ),
      tolerance = 1e-10
    )
  }
)

# ------------------------------------------------------------
# TEST 4: Exact target risk against independent calculation
# ------------------------------------------------------------

testthat::test_that(
  "exact target risk agrees with direct quadratic calculation",
  {

    obj <- rs_public_fit()

    fit <- obj$fit
    truth <- obj$data$truth

    result <- ridgeShift::rs_target_risk(
      fit,
      truth
    )

    coefficients <- fit$coefficients

    slope_errors <- sweep(
      coefficients[-1L, , drop = FALSE],
      1L,
      truth$beta,
      "-"
    )

    direct_risk <- (
      truth$error_variance +
      (coefficients[1L, ] - truth$intercept)^2 +
      colSums(slope_errors^2)
    )

    testthat::expect_equal(
      unname(result$candidate_risk),
      unname(direct_risk),
      tolerance = 1e-10
    )

    testthat::expect_equal(
      result$oracle_risk,
      min(direct_risk),
      tolerance = 1e-10
    )

    testthat::expect_equal(
      unname(result$selection_regret),
      unname(
        result$selected_risk - result$oracle_risk
      ),
      tolerance = 1e-10
    )

    testthat::expect_true(
      all(result$selection_regret >= -1e-10)
    )
  }
)

# ------------------------------------------------------------
# TEST 5: Invalid target-population parameters
# ------------------------------------------------------------

testthat::test_that(
  "target-risk validation rejects invalid population parameters",
  {

    obj <- rs_public_fit()

    fit <- obj$fit
    truth <- obj$data$truth

    bad_covariance <- truth
    bad_covariance$covariance <- diag(c(1, -1))

    testthat::expect_error(
      ridgeShift::rs_target_risk(
        fit,
        bad_covariance
      ),
      "positive semidefinite"
    )

    bad_symmetry <- truth
    bad_symmetry$covariance <- matrix(
      c(1, 0.5, 0, 1),
      nrow = 2
    )

    testthat::expect_error(
      ridgeShift::rs_target_risk(
        fit,
        bad_symmetry
      ),
      "valid target intercept"
    )

    bad_dimension <- truth
    bad_dimension$beta <- c(1, -0.5, 0.2)

    testthat::expect_error(
      ridgeShift::rs_target_risk(
        fit,
        bad_dimension
      ),
      "valid target intercept"
    )

    bad_variance <- truth
    bad_variance$error_variance <- -1

    testthat::expect_error(
      ridgeShift::rs_target_risk(
        fit,
        bad_variance
      ),
      "valid target intercept"
    )

    testthat::expect_error(
      ridgeShift::rs_target_risk(
        fit,
        list()
      ),
      "valid target intercept"
    )
  }
)

# ------------------------------------------------------------
# TEST 6: Invalid paired-comparison inputs
# ------------------------------------------------------------

testthat::test_that(
  "paired-risk comparisons reject invalid records",
  {

    decisions <- rs_public_decisions()

    # A replication missing from one allocation.

    missing <- decisions[-which(
      decisions$allocation == 0.6
    )[1L], , drop = FALSE]

    testthat::expect_error(
      ridgeShift::rs_compare_risk(
        missing,
        allocations = c(0.4, 0.6)
      ),
      "same replication keys"
    )

    # Duplicate replication key.

    duplicate <- rbind(
      decisions,
      decisions[1L, , drop = FALSE]
    )

    testthat::expect_error(
      ridgeShift::rs_compare_risk(
        duplicate,
        allocations = c(0.4, 0.6)
      ),
      "unique, complete replication keys"
    )

    # Incorrect selection regret.

    incorrect <- decisions
    incorrect$selection_regret[1L] <- 99

    testthat::expect_error(
      ridgeShift::rs_compare_risk(
        incorrect,
        allocations = c(0.4, 0.6)
      ),
      "Selection regret must equal"
    )

    # Nonfinite selected risk.

    nonfinite <- decisions
    nonfinite$selected_risk[1L] <- Inf

    testthat::expect_error(
      ridgeShift::rs_compare_risk(
        nonfinite,
        allocations = c(0.4, 0.6)
      ),
      "must be finite"
    )

    # Invalid confidence level.

    testthat::expect_error(
      ridgeShift::rs_compare_risk(
        decisions,
        allocations = c(0.4, 0.6),
        conf_level = 1
      ),
      "conf_level"
    )

    # Reversed allocations.

    testthat::expect_error(
      ridgeShift::rs_compare_risk(
        decisions,
        allocations = c(0.6, 0.4)
      ),
      "increasing adaptation fractions"
    )
  }
)

