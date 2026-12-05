library(ridgeShift)

f <- structure(list(
  decisions = list(
    F = list(
      selected = 'B',
      validation_mse = c(
        A = 1.09, B = 0.94, C = 1.09,
        D = 1.04, E = 1.05
      )
    ),
    G = list(selected = 'A')
  )
), class = 'ridge_shift')

a <- rs_audit(fit = f, seed = 1998)

stopifnot(
  inherits(a, 'ridge_shift_audit'),
  a$metadata$package == 'ridgeShift',
  a$metadata$declared_seed == 1998L,
  identical(a$metadata$seed_verified, FALSE),
  nrow(a$model_selections) == 2L,
  nrow(a$candidate_validation_mse) == 5L,
  length(a$session_info) > 0L
)

stopifnot(identical(
  a$model_selections$Selected,
  c('B', 'A')
))

bad <- try(rs_audit(seed = 1998), silent = TRUE)
stopifnot(inherits(bad, 'try-error'))

bad <- try(
  rs_audit(fit = f, seed = -1),
  silent = TRUE
)
stopifnot(inherits(bad, 'try-error'))

cat('REPRODUCIBILITY AUDIT TESTS PASSED\n')
