

# ============================================================
# ridgeShift: bootstrap and validation regression tests
# Synthetic fixtures only.
# ============================================================

edge_risk_data <- function(differences, rules = "F") {

  n <- length(differences)

  stopifnot(
    is.numeric(differences),
    n >= 2L,
    all(is.finite(differences))
  )

  make_rows <- function(rule, allocation) {

    upper <- identical(allocation, 0.8)

    selected <- if (upper) {
      10 + differences
    } else {
      rep(10, n)
    }

    oracle <- rep(5, n)

    data.frame(
      scenario = "synthetic",
      budget = 50L,
      rule = rule,
      replication = seq_len(n),
      allocation = allocation,
      selected_risk = selected,
      oracle_risk = oracle,
      selection_regret = selected - oracle,
      stringsAsFactors = FALSE
    )
  }

  do.call(rbind, lapply(rules, function(rule) {
    rbind(
      make_rows(rule, 0.5),
      make_rows(rule, 0.8)
    )
  }))
}

testthat::test_that(
  "constant paired differences give exact bootstrap intervals",
  {

    d <- edge_risk_data(rep(1, 4L))

    result <- ridgeShift::rs_compare_risk(
      decisions = d,
      allocations = c(0.5, 0.8),
      method = "bootstrap_t",
      bootstrap_reps = 999L,
      seed = 1998
    )

    testthat::expect_s3_class(
      result, "ridge_risk_comparison"
    )

    testthat::expect_identical(
      result$method, "bootstrap_t"
    )

    testthat::expect_equal(
      result$summary$selected_risk_difference, 1
    )

    testthat::expect_equal(
      result$summary$simultaneous_lower, 1
    )

    testthat::expect_equal(
      result$summary$simultaneous_upper, 1
    )

    testthat::expect_equal(
      result$summary$selected_risk_mcse, 0
    )

    testthat::expect_identical(
      result$bootstrap_reps, 999L
    )
  }
)

testthat::test_that(
  "studentized bootstrap detects degeneracy",
  {

    d <- edge_risk_data(c(0.5, 1.5))

    testthat::expect_error(
      ridgeShift::rs_compare_risk(
        decisions = d,
        method = "bootstrap_t",
        bootstrap_reps = 999L,
        seed = 1998
      ),
      "Studentized bootstrap is unstable"
    )
  }
)

testthat::test_that(
  "bootstrap preserves an existing RNG state",
  {

    old_kind <- RNGkind()

    had_seed <- exists(
      ".Random.seed",
      envir = .GlobalEnv,
      inherits = FALSE
    )

    if (had_seed) {
      old_seed <- get(".Random.seed", envir = .GlobalEnv)
    }

    on.exit({

      do.call(RNGkind, as.list(old_kind))

      if (had_seed) {
        assign(
          ".Random.seed", old_seed,
          envir = .GlobalEnv
        )
      } else if (exists(
        ".Random.seed",
        envir = .GlobalEnv,
        inherits = FALSE
      )) {
        rm(".Random.seed", envir = .GlobalEnv)
      }

    }, add = TRUE)

    set.seed(2468)

    before_seed <- get(".Random.seed", envir = .GlobalEnv)
    before_kind <- RNGkind()

    d <- edge_risk_data(
      c(0.2, 0.4, 0.8, 1.0, 1.2, 1.5)
    )

    result <- ridgeShift::rs_compare_risk(
      d,
      method = "bootstrap_t",
      bootstrap_reps = 999L,
      seed = 1998
    )

    testthat::expect_identical(
      get(".Random.seed", envir = .GlobalEnv),
      before_seed
    )

    testthat::expect_identical(
      RNGkind(), before_kind
    )

    testthat::expect_true(all(is.finite(
      result$summary$simultaneous_lower
    )))

    testthat::expect_true(all(is.finite(
      result$summary$simultaneous_upper
    )))
  }
)

testthat::test_that(
  "bootstrap restores an initially absent RNG state",
  {

    old_kind <- RNGkind()

    had_seed <- exists(
      ".Random.seed",
      envir = .GlobalEnv,
      inherits = FALSE
    )

    if (had_seed) {
      old_seed <- get(".Random.seed", envir = .GlobalEnv)
    }

    on.exit({

      do.call(RNGkind, as.list(old_kind))

      if (had_seed) {
        assign(
          ".Random.seed", old_seed,
          envir = .GlobalEnv
        )
      } else if (exists(
        ".Random.seed",
        envir = .GlobalEnv,
        inherits = FALSE
      )) {
        rm(".Random.seed", envir = .GlobalEnv)
      }

    }, add = TRUE)

    if (exists(
      ".Random.seed",
      envir = .GlobalEnv,
      inherits = FALSE
    )) {
      rm(".Random.seed", envir = .GlobalEnv)
    }

    before_kind <- RNGkind()

    d <- edge_risk_data(rep(1, 4L))

    result <- ridgeShift::rs_compare_risk(
      d,
      method = "bootstrap_t",
      bootstrap_reps = 999L,
      seed = 1998
    )

    testthat::expect_false(exists(
      ".Random.seed",
      envir = .GlobalEnv,
      inherits = FALSE
    ))

    testthat::expect_identical(
      RNGkind(), before_kind
    )

    testthat::expect_equal(
      result$summary$simultaneous_lower, 1
    )
  }
)

testthat::test_that(
  "bootstrap restores RNG state after an error",
  {

    old_kind <- RNGkind()

    had_seed <- exists(
      ".Random.seed",
      envir = .GlobalEnv,
      inherits = FALSE
    )

    if (had_seed) {
      old_seed <- get(".Random.seed", envir = .GlobalEnv)
    }

    on.exit({

      do.call(RNGkind, as.list(old_kind))

      if (had_seed) {
        assign(
          ".Random.seed", old_seed,
          envir = .GlobalEnv
        )
      } else if (exists(
        ".Random.seed",
        envir = .GlobalEnv,
        inherits = FALSE
      )) {
        rm(".Random.seed", envir = .GlobalEnv)
      }

    }, add = TRUE)

    set.seed(5432)

    before_seed <- get(".Random.seed", envir = .GlobalEnv)
    before_kind <- RNGkind()

    d <- edge_risk_data(c(0.5, 1.5))

    testthat::expect_error(
      ridgeShift::rs_compare_risk(
        d,
        method = "bootstrap_t",
        bootstrap_reps = 999L,
        seed = 1998
      ),
      "Studentized bootstrap is unstable"
    )

    testthat::expect_identical(
      get(".Random.seed", envir = .GlobalEnv),
      before_seed
    )

    testthat::expect_identical(
      RNGkind(), before_kind
    )
  }
)

testthat::test_that(
  "validation rejects inconsistent predictor structure",
  {

    source <- list(
      x = data.frame(
        x1 = c(1, 2, 3, 4),
        x2 = c(4, 3, 2, 1)
      ),
      y = c(2, 4, 6, 8)
    )

    target <- list(
      x = data.frame(
        x1 = c(2, 3, 4, 5),
        x2 = c(5, 4, 3, 2)
      ),
      y = c(3, 5, 7, 9)
    )

    validate <- ridgeShift::rs_validate_data

    testthat::expect_true(
      validate(source, target, constant = "error")$valid
    )

    changed <- target
    names(changed$x)[2L] <- "x3"

    testthat::expect_error(
      validate(source, changed, constant = "ignore"),
      "predictor names differ"
    )

    reordered <- target
    reordered$x <- reordered$x[c("x2", "x1")]

    testthat::expect_error(
      validate(source, reordered, constant = "ignore"),
      "different orders"
    )

    fewer <- target
    fewer$x <- fewer$x["x1"]

    testthat::expect_error(
      validate(source, fewer, constant = "ignore"),
      "different numbers of predictors"
    )

    duplicate <- target
    names(duplicate$x) <- c("x1", "x1")

    testthat::expect_error(
      validate(source, duplicate, constant = "ignore"),
      "duplicate predictor names"
    )

    missing <- target
    missing$x$x1[1L] <- NA_real_

    testthat::expect_error(
      validate(source, missing, constant = "ignore"),
      "predictors contain missing values"
    )
  }
)
