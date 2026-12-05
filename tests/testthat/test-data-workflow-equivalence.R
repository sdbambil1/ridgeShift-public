
testthat::test_that(
  "CSV import preserves source and target observations",
  {

    set.seed(1998)

    make_data <- function(n, intercept, beta) {

      x <- matrix(
        stats::rnorm(n * length(beta)),
        nrow = n,
        ncol = length(beta)
      )

      colnames(x) <- paste0(
        "x", seq_along(beta)
      )

      y <- drop(intercept + x %*% beta) +
        stats::rnorm(n)

      list(
        x = x,
        y = as.numeric(y)
      )
    }

    source <- make_data(
      500L,
      0,
      c(0.8, -0.5, 0.3, 0.6)
    )

    target <- make_data(
      200L,
      0.4,
      c(0.8, -0.4, 0.4, 0.6)
    )

    predictors <- colnames(source$x)

    temporary <- tempfile(
      "ridgeShift-import-test-"
    )

    dir.create(temporary)

    on.exit(
      unlink(temporary, recursive = TRUE),
      add = TRUE
    )

    source_file <- file.path(
      temporary, "source.csv"
    )

    target_file <- file.path(
      temporary, "target.csv"
    )

    utils::write.csv(
      data.frame(
        source$x,
        response = source$y
      ),
      source_file,
      row.names = FALSE
    )

    utils::write.csv(
      data.frame(
        target$x,
        response = target$y
      ),
      target_file,
      row.names = FALSE
    )

    imported_source <- ridgeShift::rs_read_data(
      source_file,
      response = "response",
      predictors = predictors
    )

    imported_target <- ridgeShift::rs_read_data(
      target_file,
      response = "response",
      predictors = predictors
    )

    testthat::expect_s3_class(
      imported_source,
      "ridge_shift_data"
    )

    testthat::expect_s3_class(
      imported_target,
      "ridge_shift_data"
    )

    testthat::expect_equal(
      as.matrix(imported_source$x),
      source$x,
      tolerance = 1e-10
    )

    testthat::expect_equal(
      as.matrix(imported_target$x),
      target$x,
      tolerance = 1e-10
    )

    testthat::expect_equal(
      imported_source$y,
      source$y,
      tolerance = 1e-10
    )

    testthat::expect_equal(
      imported_target$y,
      target$y,
      tolerance = 1e-10
    )

    testthat::expect_identical(
      colnames(imported_source$x),
      predictors
    )

    testthat::expect_identical(
      colnames(imported_target$x),
      predictors
    )

    validation <- ridgeShift::rs_validate_data(
      source = imported_source,
      target = imported_target,
      min_source = 5L,
      min_target = 10L,
      constant = "error"
    )

    testthat::expect_true(
      validation$valid
    )

    testthat::expect_equal(
      validation$n_source,
      500L
    )

    testthat::expect_equal(
      validation$n_target,
      200L
    )

    testthat::expect_equal(
      validation$p,
      4L
    )

    # --------------------------------------------------------
    # Compare fitting directly versus after CSV import.
    #
    # Keep the target split, penalty grid, and RNG
    # identical for both fits.
    # --------------------------------------------------------

    target_order <- sample.int(200L)

    lambda <- 10^seq(
      -4, 2,
      length.out = 25L
    )

    set.seed(1998)

    direct <- ridgeShift::rs_update(
      source_x = source$x,
      source_y = source$y,
      target_x = target$x,
      target_y = target$y,
      allocation = 0.50,
      target_order = target_order,
      lambda = lambda
    )

    set.seed(1998)

    imported <- ridgeShift::rs_update(
      source_x = as.matrix(imported_source$x),
      source_y = imported_source$y,
      target_x = as.matrix(imported_target$x),
      target_y = imported_target$y,
      allocation = 0.50,
      target_order = target_order,
      lambda = lambda
    )

    testthat::expect_s3_class(
      direct,
      "ridge_shift"
    )

    testthat::expect_s3_class(
      imported,
      "ridge_shift"
    )

    testthat::expect_equal(
      direct$coefficients,
      imported$coefficients,
      tolerance = 1e-10
    )

    testthat::expect_equal(
      direct$selected_penalties,
      imported$selected_penalties,
      tolerance = 1e-10
    )

    testthat::expect_equal(
      direct$decisions$F$validation_mse,
      imported$decisions$F$validation_mse,
      tolerance = 1e-10
    )

    testthat::expect_identical(
      direct$decisions$F$selected,
      imported$decisions$F$selected
    )

    testthat::expect_identical(
      direct$decisions$G$selected,
      imported$decisions$G$selected
    )

    newdata <- target$x[
      1:10, ,
      drop = FALSE
    ]

    for (rule in c("F", "G")) {

      testthat::expect_equal(
        stats::predict(
          direct,
          newdata = newdata,
          rule = rule
        ),
        stats::predict(
          imported,
          newdata = newdata,
          rule = rule
        ),
        tolerance = 1e-10
      )
    }
  }
)

testthat::test_that(
  "CSV import rejects malformed observations",
  {

    temporary <- tempfile(
      "ridgeShift-invalid-data-"
    )

    dir.create(temporary)

    on.exit(
      unlink(temporary, recursive = TRUE),
      add = TRUE
    )

    good <- data.frame(
      x1 = seq_len(20),
      x2 = seq_len(20)^2,
      response = seq_len(20) / 2
    )

    good_file <- file.path(
      temporary, "good.csv"
    )

    utils::write.csv(
      good,
      good_file,
      row.names = FALSE
    )

    testthat::expect_error(
      ridgeShift::rs_read_data(
        file.path(
          temporary, "missing.csv"
        ),
        response = "response"
      ),
      "does not exist"
    )

    testthat::expect_error(
      ridgeShift::rs_read_data(
        good_file,
        response = "missing_response"
      ),
      "not found"
    )

    missing <- good

    missing$x1[1] <- NA_real_

    missing_file <- file.path(
      temporary, "missing-values.csv"
    )

    utils::write.csv(
      missing,
      missing_file,
      row.names = FALSE
    )

    testthat::expect_error(
      ridgeShift::rs_read_data(
        missing_file,
        response = "response"
      ),
      "Missing values"
    )

    nonnumeric <- good

    nonnumeric$x2 <- as.character(
      nonnumeric$x2
    )

    nonnumeric$x2[1] <- "invalid"

    text_file <- file.path(
      temporary, "nonnumeric.csv"
    )

    utils::write.csv(
      nonnumeric,
      text_file,
      row.names = FALSE
    )

    testthat::expect_error(
      ridgeShift::rs_read_data(
        text_file,
        response = "response"
      ),
      "Non-numeric"
    )
  }
)

testthat::test_that(
  "source-target validation rejects predictor mismatches",
  {

    set.seed(1998)

    source <- list(
      x = data.frame(
        x1 = stats::rnorm(50),
        x2 = stats::rnorm(50)
      ),
      y = stats::rnorm(50)
    )

    target <- list(
      x = data.frame(
        x1 = stats::rnorm(30),
        x2 = stats::rnorm(30)
      ),
      y = stats::rnorm(30)
    )

    testthat::expect_true(
      ridgeShift::rs_validate_data(
        source,
        target,
        constant = "error"
      )$valid
    )

    renamed <- target

    names(renamed$x)[1] <- "different_x1"

    testthat::expect_error(
      ridgeShift::rs_validate_data(
        source,
        renamed
      ),
      "names differ"
    )

    reordered <- target

    reordered$x <- reordered$x[
      , c("x2", "x1"),
      drop = FALSE
    ]

    testthat::expect_error(
      ridgeShift::rs_validate_data(
        source,
        reordered
      ),
      "different orders"
    )

    constant <- target

    constant$x$x1 <- 1

    testthat::expect_error(
      ridgeShift::rs_validate_data(
        source,
        constant,
        constant = "error"
      ),
      "Constant predictors"
    )
  }
)

