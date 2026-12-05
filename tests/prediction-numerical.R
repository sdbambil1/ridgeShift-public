library(ridgeShift)

set.seed(1998)

# A small fixed numerical regression example.
ns <- 100L
nt <- 80L
p <- 3L

xs <- matrix(
  rnorm(ns * p), nrow = ns, ncol = p
)

xt <- matrix(
  rnorm(nt * p), nrow = nt, ncol = p
)

colnames(xs) <- paste0('x', seq_len(p))
colnames(xt) <- colnames(xs)

beta <- c(1.2, -0.8, 0.5)

ys <- as.numeric(
  0.8 + xs %*% beta + rnorm(ns, sd = 0.5)
)

yt <- as.numeric(
  1.4 + xt %*% beta + rnorm(nt, sd = 0.5)
)

set.seed(1998)

fit <- rs_update(xs, ys, xt, yt)

stopifnot(inherits(fit, 'ridge_shift'))

# Validate prediction inputs through the public API.
newdata <- data.frame(
  x1 = c(0.2, -0.5, 1.1, 0.7),
  x2 = c(1.0, 0.3, -0.8, 0.1),
  x3 = c(-0.4, 0.6, 0.2, -0.2)
)

# Manual regression prediction using the stored
# intercept and coefficient vector.
# Extract an already-fitted strategy coefficient vector.
# Support named matrix, data frame, or list storage.
extract_beta <- function(model, strategy, p) {
  coefficients <- model$coefficients
  if (is.list(coefficients) &&
      !is.data.frame(coefficients)) {
    if (!strategy %in% names(coefficients)) {
      stop('Missing strategy coefficients: ', strategy)
    }
    beta <- coefficients[[strategy]]
  } else if (is.matrix(coefficients) ||
             is.data.frame(coefficients)) {
    mat <- as.matrix(coefficients)
    if (!is.numeric(mat)) {
      stop('Coefficient matrix is not numeric.')
    }
    if (strategy %in% colnames(mat) &&
        nrow(mat) == p + 1L) {
      beta <- mat[, strategy, drop = TRUE]
    } else if (strategy %in% rownames(mat) &&
               ncol(mat) == p + 1L) {
      beta <- mat[strategy, , drop = TRUE]
    } else {
      stop(
        'Could not identify coefficients for strategy ',
        strategy, '. Matrix dimensions: ',
        paste(dim(mat), collapse = ' x ')
      )
    }
  } else {
    stop(
      'Unsupported coefficient storage: ',
      paste(class(coefficients), collapse = ', ')
    )
  }
  if (!is.numeric(beta) ||
      length(beta) != p + 1L ||
      any(!is.finite(beta))) {
    stop('Invalid coefficient vector: ', strategy)
  }
  as.numeric(beta)
}

manual_predict <- function(model, strategy, x) {
  beta <- extract_beta(
    model, strategy, ncol(x)
  )
  as.numeric(
    beta[1L] +
      as.matrix(x) %*% beta[-1L]
  )
}

check_equal <- function(actual, expected, label) {
  if (!is.numeric(actual) ||
      length(actual) != length(expected) ||
      !isTRUE(all.equal(
        as.numeric(actual),
        as.numeric(expected),
        tolerance = 1e-10,
        check.attributes = FALSE
      ))) {
    stop(label, ': numerical disagreement')
  }
  TRUE
}

expects_error <- function(expr) {
  inherits(
    try(eval.parent(substitute(expr)),
        silent = TRUE),
    'try-error'
  )
}

# --------------------------------------------------------
# 2. Verify strategies A-E independently.
#
# A copy of the fitted object is used to select
# each already-fitted strategy. No refitting occurs.
# --------------------------------------------------------

strategies <- c('A', 'B', 'C', 'D', 'E')

stopifnot(
  !is.null(fit$coefficients),
  length(strategies) == 5L
)

# Verify all five fitted coefficient vectors.
for (strategy in strategies) {
  beta <- extract_beta(fit, strategy, p)
  stopifnot(length(beta) == p + 1L)
}

for (strategy in strategies) {

  adjusted <- fit
  adjusted$decisions$F$selected <- strategy

  predicted <- stats::predict(
    adjusted, newdata, rule = 'F'
  )

  expected <- manual_predict(
    fit, strategy, newdata
  )

  check_equal(
    predicted, expected,
    paste('Strategy', strategy)
  )
}

cat('All five fitted strategies: PASS\n')

# --------------------------------------------------------
# 3. Verify actual F/G selections.
# --------------------------------------------------------

for (rule in c('F', 'G')) {

  chosen <- fit$decisions[[rule]]$selected

  stopifnot(chosen %in% strategies)

  predicted <- stats::predict(
    fit, newdata, rule = rule
  )

  expected <- manual_predict(
    fit, chosen, newdata
  )

  check_equal(
    predicted, expected,
    paste('Selection rule', rule)
  )
}

# Force F/G to select distinct, already fitted
# strategies to exercise both rule branches.

different <- fit
different$decisions$F$selected <- 'A'
different$decisions$G$selected <- 'B'

pred_f <- stats::predict(
  different, newdata, rule = 'F'
)

pred_g <- stats::predict(
  different, newdata, rule = 'G'
)

check_equal(
  pred_f, manual_predict(fit, 'A', newdata),
  'Distinct F selection'
)

check_equal(
  pred_g, manual_predict(fit, 'B', newdata),
  'Distinct G selection'
)

cat('F/G rule selection: PASS\n')

# --------------------------------------------------------
# 4. Reordered named predictors.
# --------------------------------------------------------

reordered <- newdata[,
  c('x3', 'x1', 'x2'), drop = FALSE
]

for (rule in c('F', 'G')) {

  original <- stats::predict(
    fit, newdata, rule = rule
  )

  changed <- stats::predict(
    fit, reordered, rule = rule
  )

  check_equal(
    original, changed,
    paste('Reordered columns', rule)
  )
}

cat('Predictor column reordering: PASS\n')

# --------------------------------------------------------
# 5. Invalid predictor inputs.
# --------------------------------------------------------

missing_column <- newdata[,
  c('x1', 'x2'), drop = FALSE
]

extra_column <- newdata
extra_column$x4 <- 1

nonnumeric <- newdata
nonnumeric$x2 <- letters[1:nrow(newdata)]

missing_value <- newdata
missing_value$x1[1] <- NA_real_

infinite_value <- newdata
infinite_value$x1[1] <- Inf

for (rule in c('F', 'G')) {

  stopifnot(expects_error(
    stats::predict(fit, missing_column, rule = rule)
  ))

  stopifnot(expects_error(
    stats::predict(fit, extra_column, rule = rule)
  ))

  stopifnot(expects_error(
    stats::predict(fit, nonnumeric, rule = rule)
  ))

  stopifnot(expects_error(
    stats::predict(fit, missing_value, rule = rule)
  ))

  stopifnot(expects_error(
    stats::predict(fit, infinite_value, rule = rule)
  ))
}

cat('Invalid prediction inputs: PASS\n')

# --------------------------------------------------------
# 6. Single and multiple observations.
# --------------------------------------------------------

single <- newdata[1, , drop = FALSE]

one <- stats::predict(fit, single, rule = 'F')
many <- stats::predict(fit, newdata, rule = 'F')

stopifnot(
  length(one) == 1L,
  length(many) == nrow(newdata)
)

check_equal(
  one, many[1L],
  'Single-row prediction'
)

cat('Single/multiple observations: PASS\n')

# --------------------------------------------------------
# 7. Repeated-call reproducibility.
# --------------------------------------------------------

for (rule in c('F', 'G')) {

  p1 <- stats::predict(
    fit, newdata, rule = rule
  )

  p2 <- stats::predict(
    fit, newdata, rule = rule
  )

  check_equal(
    p1, p2,
    paste('Repeated prediction', rule)
  )
}

cat('Repeated-call reproducibility: PASS\n')

cat('\nPREDICTION NUMERICAL TEST: PASS\n')

# Reject unsupported prediction overflow.
local({
    set.seed(2001L)
    x <- cbind(x1 = sin((1:40)/5),
               x2 = cos((1:40)/7))
    y <- 1 + 20*x[, 1L] - 10*x[, 2L]
    f <- ridgeShift::rs_update(
        x, y, x, y, target_order = 1:40,
        lambda = c(.001, .01, .1))
    beta <- f$coefficients[-1L, f$decisions$G$selected]
    z <- matrix(sign(beta)*1e308, nrow = 1L,
                dimnames = list(NULL, colnames(x)))
    ans <- tryCatch(predict(f, z, rule = 'G'),
                    error = identity)
    stopifnot(inherits(ans, 'error'))
    stopifnot(grepl('numerical scale',
                    conditionMessage(ans)))
})
