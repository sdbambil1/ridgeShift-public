testthat::test_that("inference methods preserve legacy behavior", {
  x <- expand.grid(
    scenario = "shift", budget = 40L,
    rule = c("minimum_mse", "conservative"),
    replication = seq_len(12L),
    allocation = c(0.5, 0.8),
    KEEP.OUT.ATTRS = FALSE,
    stringsAsFactors = FALSE
  )
  x$oracle_risk <- 1
  x$selected_risk <- 2 +
    ifelse(x$allocation == 0.8,
      0.2 + 0.04 * sin(x$replication), 0)
  x$selection_regret <- x$selected_risk - x$oracle_risk

  legacy <- rs_compare_risk_normal(x)
  default <- rs_compare_risk(x)
  explicit <- rs_compare_risk(x, method = "normal")
  testthat::expect_identical(default, legacy)
  testthat::expect_identical(explicit, legacy)

  tt <- rs_compare_risk(x, method = "student_t")
  z <- stats::qt(1 - 0.05 / (2 * tt$family_size),
                 df = tt$summary$n_pairs - 1L)
  testthat::expect_equal(
    tt$summary$simultaneous_lower,
    tt$summary$selected_risk_difference -
      z * tt$summary$selected_risk_mcse
  )
  testthat::expect_equal(
    tt$summary$simultaneous_upper,
    tt$summary$selected_risk_difference +
      z * tt$summary$selected_risk_mcse
  )
  testthat::expect_identical(
    tt$paired_differences, legacy$paired_differences
  )

  old_kind <- RNGkind()
  had_seed <- exists(".Random.seed",
    envir = .GlobalEnv, inherits = FALSE)
  if (had_seed) old_seed <- get(
    ".Random.seed", envir = .GlobalEnv)
  on.exit({
    do.call(RNGkind, as.list(old_kind))
    if (had_seed) {
      assign(".Random.seed", old_seed, envir = .GlobalEnv)
    } else if (exists(".Random.seed", envir = .GlobalEnv,
                      inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  }, add = TRUE)

  set.seed(777L)
  before <- .Random.seed
  b1 <- rs_compare_risk(x, method = "bootstrap_t",
                         bootstrap_reps = 999L, seed = 1998L)
  testthat::expect_identical(.Random.seed, before)
  b2 <- rs_compare_risk(x, method = "bootstrap_t",
                         bootstrap_reps = 999L, seed = 1998L)
  testthat::expect_identical(b1, b2)
  testthat::expect_true(all(is.finite(
    b1$summary$simultaneous_lower)))
  testthat::expect_true(all(
    b1$summary$simultaneous_lower <=
    b1$summary$simultaneous_upper))
  testthat::expect_identical(
    b1$paired_differences, legacy$paired_differences
  )
  testthat::expect_error(
    rs_compare_risk(x, method = "invalid"), "method"
  )
  testthat::expect_error(
    rs_compare_risk(x, method = "bootstrap_t",
                    bootstrap_reps = 10L), "bootstrap_reps"
  )
  testthat::expect_error(
    rs_compare_risk(x, method = "bootstrap_t",
                    seed = -1L), "seed"
  )
})
