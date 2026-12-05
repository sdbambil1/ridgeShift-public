testthat::test_that("original research design is reproduced", {

  p <- 15L
  n_source <- 400L
  budgets <- c(30L, 80L, 200L)
  scenarios <- c("no_shift", "intercept_shift", "coefficient_shift")
  allocations <- c(0.5, 2/3, 0.8)
  lambda <- 10^seq(-4, 2, length.out = 25L)

  Sigma <- outer(seq_len(p), seq_len(p),
                 function(i, j) 0.5^abs(i - j))
  beta_source <- c(rep(1, 5), rep(0.5, 5), rep(0, 5))
  direction <- c(rep(1, 5), rep(0, 10))
  norm <- sqrt(drop(crossprod(direction, Sigma %*% direction)))

  make_X <- function(n, offset = 0L) {
    i <- seq_len(n) + offset
    j <- seq_len(p)
    X <- outer(i, j, function(a, b) {
      sin(a * b / 23) + cos((a + 2*b) / 11) +
        sin((a + b*b) / 31)
    })
    storage.mode(X) <- "double"
    colnames(X) <- paste0("x", j)
    X
  }

  source_x <- make_X(n_source)
  source_y <- as.vector(source_x %*% beta_source +
                        sin(seq_len(n_source) / 5))

  cells <- expand.grid(
    scenario = scenarios, budget = budgets,
    KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE
  )

  expected_F <- list(
    c("D","E","E"), c("A","A","D"), c("C","C","E"),
    c("D","D","C"), c("B","A","A"), c("D","C","A"),
    c("A","B","A"), c("D","C","B"), c("C","E","E")
  )

  expected_G <- list(
    c("D","E","E"), c("A","A","D"), c("C","C","E"),
    c("D","D","C"), c("A","A","A"), c("D","C","A"),
    c("A","A","A"), c("D","C","B"), c("C","A","E")
  )

  for (cell_id in seq_len(nrow(cells))) {

    scenario <- cells$scenario[cell_id]
    budget <- cells$budget[cell_id]

    intercept <- if (scenario == "intercept_shift")
      sqrt(0.1) else 0

    beta <- beta_source
    if (scenario == "coefficient_shift") {
      beta <- beta + sqrt(0.1) * direction / norm
    }

    target_x <- make_X(budget, 700L + 300L * cell_id)
    target_y <- as.vector(
      intercept + target_x %*% beta +
      cos(seq_len(budget) / 7)
    )

    parameters <- list(
      intercept = intercept, beta = beta,
      covariance = Sigma, error_variance = 1,
      mean = rep(0, p)
    )

    # Reproduce the Stage 11E package RNG setup.
    set.seed(2001L + cell_id,
             kind = "L\u0027Ecuyer-CMRG",
             normal.kind = "Inversion",
             sample.kind = "Rejection")

    result <- rs_sensitivity(
      source_x = source_x, source_y = source_y,
      target_x = target_x, target_y = target_y,
      allocations = allocations,
      target_order = seq_len(budget),
      lambda = lambda, target_parameters = parameters
    )

    testthat::expect_length(result$fits, 3L)

    for (k in seq_along(allocations)) {

      fit <- result$fits[[k]]
      coefficients <- fit$coefficients

      testthat::expect_identical(
        colnames(coefficients), c("A","B","C","D","E")
      )

      testthat::expect_equal(
        length(fit$adaptation),
        floor(budget * allocations[k])
      )
      testthat::expect_equal(
        length(fit$validation),
        budget - floor(budget * allocations[k])
      )

      selected <- vapply(
        fit$decisions, function(x) x$selected, character(1)
      )

      testthat::expect_identical(
        unname(selected),
        c(expected_F[[cell_id]][k], expected_G[[cell_id]][k])
      )

      # Independent closed-form ridge check for retention.
      penalty <- unname(fit$selected_penalties["A"])
      xm <- colMeans(source_x)
      ym <- mean(source_y)
      Xc <- sweep(source_x, 2, xm, "-")
      yc <- source_y - ym
      slopes <- drop(solve(
        crossprod(Xc) + n_source * penalty * diag(p),
        crossprod(Xc, yc)
      ))
      reference <- c(ym - sum(xm * slopes), slopes)

      testthat::expect_equal(
        unname(coefficients[, "A"]),
        unname(reference), tolerance = 1e-8
      )

      # Independent exact population risk for every candidate.
      slope_error <- sweep(
        coefficients[-1, , drop = FALSE], 1, beta, "-"
      )
      reference_risk <- 1 +
        (coefficients[1, ] - intercept)^2 +
        colSums(slope_error * (Sigma %*% slope_error))

      testthat::expect_equal(
        unname(fit$risk$candidate_risk),
        unname(reference_risk), tolerance = 1e-8
      )

      testthat::expect_equal(
        unname(fit$risk$selected_risk),
        unname(reference_risk[selected]),
        tolerance = 1e-8
      )

    }
  }
})
