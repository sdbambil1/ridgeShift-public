
testthat::test_that("allocation boundaries are stable", {

  h <- getFromNamespace("rs_allocation_size", "ridgeShift")

  testthat::expect_equal(
    h(660, c(.2, .3, .5, .6, .7, .8, .9)),
    c(132, 198, 330, 396, 462, 528, 594)
  )

  testthat::expect_equal(h(180, .35), 63)
  testthat::expect_equal(h(340, .35), 119)
  testthat::expect_equal(h(660, .35), 231)
  testthat::expect_equal(h(80, 2/3), 53)
  testthat::expect_equal(h(200, 2/3), 133)
  testthat::expect_equal(h(660, 462.9/660), 462)
  testthat::expect_equal(h(660, 461.99/660), 461)

  grid <- expand.grid(
    m = 10:2000, p = seq(10, 90, by = 5)
  )

  actual <- vapply(seq_len(nrow(grid)), function(i) {
    h(grid$m[i], grid$p[i]/100)
  }, numeric(1))

  testthat::expect_equal(
    actual, floor(grid$m * grid$p / 100)
  )

  testthat::expect_error(h(0, .5))
  testthat::expect_error(h(660, NA_real_))
  testthat::expect_error(h(660, 1))

})

testthat::test_that("public splits use the corrected count", {

  set.seed(2001)

  sx <- matrix(rnorm(180), ncol = 3)
  tx <- matrix(rnorm(1980), ncol = 3)

  sy <- sx[, 1] + rnorm(60)
  ty <- tx[, 1] + rnorm(660)

  ord <- seq_len(660)

  set.seed(2001)

  fit <- rs_update(
    sx, sy, tx, ty,
    allocation = .7, target_order = ord
  )

  testthat::expect_identical(
    fit$adaptation, ord[1:462]
  )

  testthat::expect_identical(
    fit$validation, ord[463:660]
  )

  testthat::expect_length(
    intersect(fit$adaptation, fit$validation), 0
  )

  set.seed(2001)

  s <- rs_sensitivity(
    sx, sy, tx, ty,
    allocations = c(.5, .7, .8),
    target_order = ord
  )

  testthat::expect_identical(
    s$fits[[2]]$adaptation, fit$adaptation
  )

  testthat::expect_identical(
    s$fits[[2]]$validation, fit$validation
  )

  for (f in s$fits) {

    testthat::expect_equal(
      length(f$adaptation) + length(f$validation),
      660
    )

  }

})

testthat::test_that("minimum split sizes remain admissible", {

  set.seed(2001)

  sx <- matrix(rnorm(120), ncol = 2)
  tx <- matrix(rnorm(20), ncol = 2)

  sy <- sx[, 1] + rnorm(60)
  ty <- tx[, 1] + rnorm(10)

  ord <- seq_len(10)

  set.seed(2001)

  fit_min <- rs_update(
    sx, sy, tx, ty,
    allocation = .5,
    target_order = ord
  )

  testthat::expect_length(fit_min$adaptation, 5)
  testthat::expect_length(fit_min$validation, 5)

  set.seed(2001)

  fit_max <- rs_update(
    sx, sy, tx, ty,
    allocation = .8,
    target_order = ord
  )

  testthat::expect_length(fit_max$adaptation, 8)
  testthat::expect_length(fit_max$validation, 2)

  testthat::expect_error(
    rs_update(
      sx, sy, tx, ty,
      allocation = .49,
      target_order = ord
    )
  )

  testthat::expect_error(
    rs_update(
      sx, sy, tx, ty,
      allocation = .9,
      target_order = ord
    )
  )

  testthat::expect_error(
    rs_sensitivity(
      sx, sy, tx, ty,
      allocations = c(.49, .8),
      target_order = ord
    )
  )

  testthat::expect_error(
    rs_sensitivity(
      sx, sy, tx, ty,
      allocations = c(.5, .9),
      target_order = ord
    )
  )

})

testthat::test_that("corrected boundary agrees with reference split", {

  set.seed(2001)

  sx <- matrix(rnorm(120), ncol = 2)
  tx <- matrix(rnorm(1320), ncol = 2)

  sy <- sx[, 1] + rnorm(60)
  ty <- tx[, 1] + rnorm(660)

  ord <- sample.int(660)

  set.seed(2001)

  corrected <- rs_update(
    sx, sy, tx, ty,
    allocation = .7,
    target_order = ord
  )

  set.seed(2001)

  reference <- rs_update(
    sx, sy, tx, ty,
    allocation = 462.25/660,
    target_order = ord
  )

  testthat::expect_identical(
    corrected$adaptation,
    ord[1:462]
  )

  testthat::expect_identical(
    corrected$validation,
    ord[463:660]
  )

  testthat::expect_identical(
    corrected$selected_penalties,
    reference$selected_penalties
  )

  testthat::expect_equal(
    corrected$coefficients,
    reference$coefficients,
    tolerance = 1e-12
  )

  testthat::expect_equal(
    corrected$decisions,
    reference$decisions,
    tolerance = 1e-12
  )

  testthat::expect_equal(
    predict(corrected, tx, rule = "F"),
    predict(reference, tx, rule = "F"),
    tolerance = 1e-12
  )

  testthat::expect_equal(
    predict(corrected, tx, rule = "G"),
    predict(reference, tx, rule = "G"),
    tolerance = 1e-12
  )

})

testthat::test_that("tolerance preserves ordinary flooring", {

  h <- getFromNamespace("rs_allocation_size", "ridgeShift")

  testthat::expect_equal(h(660, .7), 462)
  testthat::expect_equal(h(660, 7/10), 462)
  testthat::expect_equal(h(660, 1 - .3), 462)

  testthat::expect_equal(
    h(660, (462 - 1e-8)/660),
    461
  )

  testthat::expect_equal(
    h(660, (462 + 1e-8)/660),
    462
  )

  testthat::expect_equal(
    h(660, c(.35, .5, .7, .8)),
    c(231, 330, 462, 528)
  )

  testthat::expect_error(h(660, c(.5, NA_real_)))
  testthat::expect_error(h(660, numeric()))
  testthat::expect_error(h(660))
  testthat::expect_error(h())

})

