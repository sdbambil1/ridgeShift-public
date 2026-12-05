library(ridgeShift)

d <- data.frame(
  x1 = c(1, 2, 3, 4, 5),
  x2 = c(5, 4, 3, 2, 1),
  y = c(0, 1, 0, 1, 0)
)

f <- tempfile(fileext = '.csv')
utils::write.csv(d, f, row.names = FALSE)

z <- rs_read_data(f, response = 'y')

stopifnot(
  identical(names(z$x), c('x1', 'x2')),
  isTRUE(all.equal(z$y, d$y)),
  z$n == 5L,
  z$p == 2L
)

one <- rs_read_data(
  f, response = 'y', predictors = 'x1'
)

stopifnot(ncol(one$x) == 1L)

bad <- try(
  rs_read_data(f, response = 'absent'),
  silent = TRUE
)

stopifnot(inherits(bad, 'try-error'))

d$x1[2] <- NA_real_
utils::write.csv(d, f, row.names = FALSE)

bad_na <- try(
  rs_read_data(f, response = 'y'),
  silent = TRUE
)

stopifnot(inherits(bad_na, 'try-error'))

cat('IMPORT TESTS PASSED\n')
