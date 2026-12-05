library(ridgeShift)

# Reproducible synthetic regression example
set.seed(1998)
n_source <- 160L
n_target <- 96L
make_predictors <- function(n, shift = 0) {
  data.frame(
    x1 = rnorm(n, mean = shift),
    x2 = rnorm(n),
    x3 = rnorm(n)
  )
}
source_data <- make_predictors(n_source, 0)
target_data <- make_predictors(n_target, 0.4)
source_data$y <-
  1 + 1.2 * source_data$x1 -
  0.7 * source_data$x2 +
  0.4 * source_data$x3 +
  rnorm(n_source, sd = 0.5)
target_data$y <-
  1.5 + 1.2 * target_data$x1 -
  0.7 * target_data$x2 +
  0.4 * target_data$x3 +
  rnorm(n_target, sd = 0.5)

# 1. Save and import source/target datasets
source_file <- tempfile(fileext = '.csv')
target_file <- tempfile(fileext = '.csv')
utils::write.csv(
  source_data, source_file, row.names = FALSE
)
utils::write.csv(
  target_data, target_file, row.names = FALSE
)
source <- rs_read_data(
  source_file, response = 'y'
)
target <- rs_read_data(
  target_file, response = 'y'
)
stopifnot(
  source$n == n_source,
  target$n == n_target,
  source$p == 3L,
  target$p == 3L,
  identical(
    names(source$x), c('x1', 'x2', 'x3')
  ),
  identical(names(source$x), names(target$x)),
  all(vapply(source$x, is.numeric, logical(1))),
  all(vapply(target$x, is.numeric, logical(1)))
)
cat('Source/target CSV import: PASS\n')

# 2. Check source/target predictor compatibility
compatible <- function(a, b) {
  identical(names(a$x), names(b$x)) &&
    ncol(a$x) == ncol(b$x) &&
    all(vapply(a$x, is.numeric, logical(1))) &&
    all(vapply(b$x, is.numeric, logical(1)))
}
stopifnot(compatible(source, target))
wrong_order <- target
wrong_order$x <- wrong_order$x[,
  c('x2', 'x1', 'x3'), drop = FALSE
]
stopifnot(!compatible(source, wrong_order))
missing_column <- target
missing_column$x <- missing_column$x[,
  c('x1', 'x2'), drop = FALSE
]
stopifnot(!compatible(source, missing_column))
cat('Predictor compatibility checks: PASS\n')

# 3. Verify invalid data are rejected
invalid <- source_data
invalid$x1[1] <- NA_real_
invalid_file <- tempfile(fileext = '.csv')
utils::write.csv(
  invalid, invalid_file, row.names = FALSE
)
bad <- try(
  rs_read_data(invalid_file, response = 'y'),
  silent = TRUE
)
stopifnot(inherits(bad, 'try-error'))
bad <- try(
  rs_read_data(source_file, response = 'absent'),
  silent = TRUE
)
stopifnot(inherits(bad, 'try-error'))
cat('Invalid-input rejection: PASS\n')

# 4. Fit ridgeShift using imported data
set.seed(1998)
fit1 <- rs_update(
  source$x,
  source$y,
  target$x,
  target$y
)
stopifnot(inherits(fit1, 'ridge_shift'))
stopifnot(
  all(c('F', 'G') %in%
      names(fit1$decisions))
)
for (rule in c('F', 'G')) {
  stopifnot(
    fit1$decisions[[rule]]$selected %in%
      c('A', 'B', 'C', 'D', 'E')
  )
}
cat('Imported-data model fitting: PASS\n')

# 5. Verify reproducibility
set.seed(1998)
fit2 <- rs_update(
  source$x,
  source$y,
  target$x,
  target$y
)
for (rule in c('F', 'G')) {
  stopifnot(
    identical(
      fit1$decisions[[rule]]$selected,
      fit2$decisions[[rule]]$selected
    )
  )
  stopifnot(isTRUE(all.equal(
    fit1$decisions[[rule]]$validation_mse,
    fit2$decisions[[rule]]$validation_mse,
    tolerance = 1e-12
  )))
}
cat('Reproducibility: PASS\n')

# 6. Run the reporting interface
report_output <- utils::capture.output({
  tables <- rs_report(
    fit = fit1,
    display = FALSE,
    plots = FALSE
  )
})
stopifnot(
  is.list(tables),
  '1. Candidate performance' %in% names(tables),
  '2. Model selection' %in% names(tables)
)
candidates <- tables[[
  '1. Candidate performance'
]]
decisions <- tables[[
  '2. Model selection'
]]
stopifnot(
  nrow(candidates) == 5L,
  nrow(decisions) == 2L,
  all(is.finite(candidates$Validation_MSE)),
  all(decisions$Selected %in%
      c('A', 'B', 'C', 'D', 'E'))
)
cat('Statistical reporting: PASS\n')

# 7. Verify interpretations from actual results
interpret <- getFromNamespace(
  'rs_report_interpret', 'ridgeShift'
)
interpretations <- interpret(tables)
stopifnot(
  is.list(interpretations),
  length(interpretations) >= 2L,
  all(nzchar(unlist(interpretations)))
)
cat('Automatic interpretations: PASS\n')

cat('\nINTEGRATION TEST PASS\n')
