library(ridgeShift)

s <- list(
  x = data.frame(
    x1 = c(1, 2, 3, 4, 5, 6),
    x2 = c(6, 4, 5, 2, 3, 1)
  ),
  y = c(2, 4, 3, 5, 7, 6)
)

t <- list(
  x = data.frame(
    x1 = c(2, 3, 4, 5, 6),
    x2 = c(4, 6, 3, 5, 2)
  ),
  y = c(3, 4, 6, 5, 8)
)

v <- rs_validate_data(s, t)
stopifnot(
  isTRUE(v$valid),
  v$n_source == 6L,
  v$n_target == 5L,
  v$p == 2L
)

fails <- function(expr) {
  inherits(
    try(eval.parent(substitute(expr)), silent = TRUE),
    'try-error'
  )
}

bad <- t
bad$x <- bad$x[, c('x2', 'x1'), drop = FALSE]
stopifnot(fails(rs_validate_data(s, bad)))

bad <- t
bad$x <- bad$x[, 'x1', drop = FALSE]
stopifnot(fails(rs_validate_data(s, bad)))

bad <- t
bad$x$x1[1] <- NA_real_
stopifnot(fails(rs_validate_data(s, bad)))

bad <- t
bad$y <- bad$y[-1]
stopifnot(fails(rs_validate_data(s, bad)))

bad <- t
bad$x$x1 <- letters[1:5]
stopifnot(fails(rs_validate_data(s, bad)))

bad <- t
bad$x$x1[] <- 2
stopifnot(fails(rs_validate_data(
  s, bad, constant = 'error'
)))

stopifnot(fails(rs_validate_data(
  s, t, min_target = 10L
)))

# Integration with imported CSV data
source_file <- tempfile(fileext = '.csv')
target_file <- tempfile(fileext = '.csv')

utils::write.csv(
  data.frame(s$x, y = s$y),
  source_file, row.names = FALSE
)
utils::write.csv(
  data.frame(t$x, y = t$y),
  target_file, row.names = FALSE
)

si <- rs_read_data(source_file, response = 'y')
ti <- rs_read_data(target_file, response = 'y')

vi <- rs_validate_data(si, ti)
stopifnot(isTRUE(vi$valid), vi$p == 2L)

cat('DATA VALIDATION TESTS PASSED\n')
