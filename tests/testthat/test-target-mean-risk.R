testthat::test_that("nonzero target means are correct", {

  set.seed(1998L)

  sx <- matrix(rnorm(160), ncol = 2)
  tx <- matrix(rnorm(120), ncol = 2)

  colnames(sx) <- c("x1", "x2")
  colnames(tx) <- c("x1", "x2")

  sy <- 0.2 + sx[, 1] - 0.3 * sx[, 2] +
    rnorm(nrow(sx))

  ty <- 0.6 + 0.8 * tx[, 1] - 0.5 * tx[, 2] +
    rnorm(nrow(tx))

  fit <- rs_update(
    sx, sy, tx, ty,
    target_order = seq_len(nrow(tx)),
    lambda = 10^seq(-3, 1, length.out = 9L)
  )

  parameters <- list(
    intercept = 0.6,
    beta = c(0.8, -0.5),
    covariance = matrix(
      c(1, 0.25, 0.25, 1), nrow = 2
    ),
    error_variance = 1
  )

  zero <- parameters
  zero$mean <- c(0, 0)

  nonzero <- parameters
  nonzero$mean <- c(1.2, -0.7)

  old <- rs_target_risk(fit, parameters)
  explicit_zero <- rs_target_risk(fit, zero)

  testthat::expect_identical(old, explicit_zero)

  result <- rs_target_risk(fit, nonzero)

  coef <- fit$coefficients
  delta0 <- parameters$intercept - coef[1, ]

  delta <- sweep(
    coef[-1, , drop = FALSE],
    1, parameters$beta,
    function(estimate, truth) truth - estimate
  )

  expected <- parameters$error_variance +
    (delta0 + drop(crossprod(
      nonzero$mean, delta
    )))^2 +
    colSums(delta *
      (parameters$covariance %*% delta))

  testthat::expect_equal(
    unname(result$candidate_risk),
    unname(expected), tolerance = 1e-11
  )

  testthat::expect_equal(
    unname(result$oracle_risk),
    min(expected), tolerance = 1e-11
  )

  for (rule in c("F", "G")) {
    selected <- fit$decisions[[rule]]$selected
    testthat::expect_equal(
      unname(result$selected_risk[rule]),
      unname(expected[selected])
    )
    testthat::expect_equal(
      unname(result$selection_regret[rule]),
      unname(expected[selected] - min(expected))
    )
  }

  bad <- nonzero

  for (value in list(
    c(1),
    c(NA_real_, 0),
    c(Inf, 0),
    c("1", "2")
  )) {
    bad$mean <- value
    testthat::expect_error(
      rs_target_risk(fit, bad),
      "target_parameters"
    )
  }

  set.seed(1234L)
  fit_with_risk <- rs_update(
    sx, sy, tx, ty,
    target_order = seq_len(nrow(tx)),
    lambda = 10^seq(-3, 1, length.out = 9L),
    target_parameters = nonzero
  )

  testthat::expect_equal(
    fit_with_risk$risk,
    rs_target_risk(fit_with_risk, nonzero)
  )

  set.seed(5678L)
  profile <- rs_sensitivity(
    sx, sy, tx, ty,
    allocations = c(0.4, 0.6),
    target_order = seq_len(nrow(tx)),
    lambda = 10^seq(-3, 1, length.out = 9L),
    target_parameters = nonzero
  )

  for (element in profile$fits) {
    testthat::expect_equal(
      element$risk,
      rs_target_risk(element, nonzero)
    )
  }

})
