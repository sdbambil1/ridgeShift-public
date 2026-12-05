testthat::test_that('numeric frames match matrices', {
  set.seed(1998)
  sx <- matrix(rnorm(120), ncol = 2,
    dimnames = list(NULL, c('x1', 'x2')))
  tx <- matrix(rnorm(80), ncol = 2,
    dimnames = list(NULL, c('x1', 'x2')))
  sy <- sx[, 1] - sx[, 2] + rnorm(60)
  ty <- tx[, 1] - tx[, 2] + rnorm(40)

  set.seed(777)
  a <- rs_update(sx, sy, tx, ty)
  set.seed(777)
  b <- rs_update(
    as.data.frame(sx), sy,
    as.data.frame(tx), ty)

  testthat::expect_equal(
    a$coefficients, b$coefficients)
  testthat::expect_equal(
    a$decisions, b$decisions)

  testthat::expect_equal(
    predict(a, tx[1:3, , drop = FALSE]),
    predict(b, as.data.frame(
      tx[1:3, , drop = FALSE]))
  )

  testthat::expect_true(
    'penalty' %in% names(summary(b)$candidates))
})

testthat::test_that('fit plot works', {
  set.seed(42)
  x <- matrix(rnorm(100), ncol = 2)
  y <- x[, 1] + rnorm(50)
  fit <- rs_update(x, y, x, y + 0.25)

  before <- serialize(fit, NULL)
  file <- tempfile(fileext = '.pdf')

  grDevices::pdf(file, width = 9, height = 5)
  tryCatch(
    testthat::expect_identical(plot(fit), fit),
    finally = grDevices::dev.off()
  )

  testthat::expect_gt(file.info(file)$size, 1000)
  testthat::expect_identical(
    serialize(fit, NULL), before)
  unlink(file)
})
