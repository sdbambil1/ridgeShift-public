
# Numerical robustness regression tests
# ridgeShift 0.1.0
# Seed: 1998

rs_robust_sample <- function(n, intercept = 0) {

  x <- matrix(
    stats::rnorm(n * 3L),
    nrow = n,
    ncol = 3L
  )

  colnames(x) <- c("x1", "x2", "x3")

  y <- as.numeric(
    intercept +
      x %*% c(1, -0.5, 0.25) +
      stats::rnorm(n, sd = 0.5)
  )

  list(x = x, y = y)
}

rs_robust_data <- function() {

  set.seed(1998)

  list(
    source = rs_robust_sample(200),
    target = rs_robust_sample(100, 0.3)
  )
}

rs_robust_fit <- function(sx, sy, tx, ty) {

  set.seed(1998)

  ridgeShift::rs_update(
    sx, sy, tx, ty,
    allocation = 0.50
  )
}

rs_robust_predict <- function(fit, x, rule) {

  p <- as.numeric(
    stats::predict(
      fit,
      newdata = x,
      rule = rule
    )
  )

  testthat::expect_length(
    p,
    nrow(x)
  )

  testthat::expect_true(
    all(is.finite(p))
  )

  p
}

# ------------------------------------------------------------
# Test 1. Reproducibility
# ------------------------------------------------------------

testthat::test_that(
  "fixed seeds reproduce fitted models and predictions",
  {

    d <- rs_robust_data()

    fit1 <- rs_robust_fit(
      d$source$x,
      d$source$y,
      d$target$x,
      d$target$y
    )

    fit2 <- rs_robust_fit(
      d$source$x,
      d$source$y,
      d$target$x,
      d$target$y
    )

    testthat::expect_identical(
      fit1,
      fit2
    )

    for (rule in c("F", "G")) {

      p1 <- rs_robust_predict(
        fit1, d$target$x, rule
      )

      p2 <- rs_robust_predict(
        fit2, d$target$x, rule
      )

      testthat::expect_identical(p1, p2)
    }
  }
)

# ------------------------------------------------------------
# Test 2. Challenging predictor configurations
# ------------------------------------------------------------

testthat::test_that(
  "difficult predictor designs produce finite predictions",
  {

    d <- rs_robust_data()

    sx <- d$source$x
    tx <- d$target$x

    cases <- list(
      baseline = list(sx = sx, tx = tx)
    )

    # Near collinearity

    set.seed(1998)

    a <- sx
    b <- tx

    a[, 3] <- a[, 1] +
      1e-8 * stats::rnorm(nrow(a))

    b[, 3] <- b[, 1] +
      1e-8 * stats::rnorm(nrow(b))

    cases$near_collinear <- list(
      sx = a,
      tx = b
    )

    # Exact collinearity

    a <- sx
    b <- tx

    a[, 3] <- a[, 1]
    b[, 3] <- b[, 1]

    cases$exact_collinear <- list(
      sx = a,
      tx = b
    )

    # Constant predictor

    a <- sx
    b <- tx

    a[, 3] <- 1
    b[, 3] <- 1

    cases$constant <- list(
      sx = a,
      tx = b
    )

    # Large scale imbalance

    a <- sx
    b <- tx

    a[, 2] <- a[, 2] * 1e6
    b[, 2] <- b[, 2] * 1e6

    cases$scale_imbalance <- list(
      sx = a,
      tx = b
    )

    for (name in names(cases)) {

      item <- cases[[name]]

      fit <- rs_robust_fit(
        item$sx,
        d$source$y,
        item$tx,
        d$target$y
      )

      # Compatible with the installed testthat API.

      testthat::expect_s3_class(
        fit,
        "ridge_shift"
      )

      losses <- unlist(
        fit$validation_losses,
        use.names = FALSE
      )

      testthat::expect_true(
        is.numeric(losses) &&
          length(losses) > 0L &&
          all(is.finite(losses))
      )

      for (rule in c("F", "G")) {

        rs_robust_predict(
          fit,
          item$tx,
          rule
        )
      }
    }
  }
)

# ------------------------------------------------------------
# Test 3. Controlled perturbation
# ------------------------------------------------------------

testthat::test_that(
  "near-collinear perturbations preserve stable predictions",
  {

    d <- rs_robust_data()

    set.seed(1998)

    sx <- d$source$x
    tx <- d$target$x

    sx[, 3] <- sx[, 1] +
      1e-8 * stats::rnorm(nrow(sx))

    tx[, 3] <- tx[, 1] +
      1e-8 * stats::rnorm(nrow(tx))

    # Apply small perturbations.

    set.seed(1998)

    sx2 <- sx
    tx2 <- tx

    sx2[, 3] <- sx2[, 3] +
      1e-9 * stats::rnorm(nrow(sx2))

    tx2[, 3] <- tx2[, 3] +
      1e-9 * stats::rnorm(nrow(tx2))

    fit1 <- rs_robust_fit(
      sx,
      d$source$y,
      tx,
      d$target$y
    )

    fit2 <- rs_robust_fit(
      sx2,
      d$source$y,
      tx2,
      d$target$y
    )

    # Verify identical adaptation and validation splits.

    testthat::expect_identical(
      fit1$adaptation,
      fit2$adaptation
    )

    testthat::expect_identical(
      fit1$validation,
      fit2$validation
    )

    # Verify identical cross-validation assignments.

    for (component in c(
      "source",
      "pooled",
      "target"
    )) {

      testthat::expect_identical(
        fit1$tuning[[component]]$fold_id,
        fit2$tuning[[component]]$fold_id
      )
    }

    # Compare predictions at common evaluation points.

    for (rule in c("F", "G")) {

      p1 <- rs_robust_predict(
        fit1,
        tx,
        rule
      )

      p2 <- rs_robust_predict(
        fit2,
        tx,
        rule
      )

      maximum <- max(abs(p1 - p2))

      rms <- sqrt(
        mean((p1 - p2)^2)
      )

      testthat::expect_lt(
        maximum,
        1e-6
      )

      testthat::expect_lt(
        rms,
        1e-6
      )
    }

    # Compare validation losses.

    loss1 <- unlist(
      fit1$validation_losses,
      use.names = FALSE
    )

    loss2 <- unlist(
      fit2$validation_losses,
      use.names = FALSE
    )

    testthat::expect_length(
      loss1,
      length(loss2)
    )

    testthat::expect_true(
      all(is.finite(loss1)) &&
        all(is.finite(loss2))
    )

    testthat::expect_lt(
      max(abs(loss1 - loss2)),
      1e-6
    )
  }
)
