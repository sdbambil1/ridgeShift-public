

testthat::test_that(
  "bundled example data are available and valid",
  {

    source_file <- system.file(
      "extdata",
      "source-example.csv",
      package = "ridgeShift",
      mustWork = TRUE
    )

    target_file <- system.file(
      "extdata",
      "target-example.csv",
      package = "ridgeShift",
      mustWork = TRUE
    )

    testthat::expect_true(
      file.exists(source_file)
    )

    testthat::expect_true(
      file.exists(target_file)
    )

    source <- ridgeShift::rs_read_data(
      source_file,
      response = "y"
    )

    target <- ridgeShift::rs_read_data(
      target_file,
      response = "y"
    )

    testthat::expect_equal(source$n, 60L)
    testthat::expect_equal(target$n, 40L)

    testthat::expect_identical(
      source$predictors,
      c("x1", "x2")
    )

    testthat::expect_identical(
      target$predictors,
      c("x1", "x2")
    )

    result <- ridgeShift::rs_validate_data(
      source,
      target
    )

    testthat::expect_true(result$valid)

    testthat::expect_true(
      all(is.finite(source$y))
    )

    testthat::expect_true(
      all(is.finite(target$y))
    )
  }
)

testthat::test_that(
  "bundled example supports a reproducible model update",
  {

    source <- ridgeShift::rs_read_data(
      system.file(
        "extdata",
        "source-example.csv",
        package = "ridgeShift",
        mustWork = TRUE
      ),
      response = "y"
    )

    target <- ridgeShift::rs_read_data(
      system.file(
        "extdata",
        "target-example.csv",
        package = "ridgeShift",
        mustWork = TRUE
      ),
      response = "y"
    )

    set.seed(1998)

    first <- ridgeShift::rs_update(
      source_x = source$x,
      source_y = source$y,
      target_x = target$x,
      target_y = target$y,
      allocation = 0.5
    )

    set.seed(1998)

    second <- ridgeShift::rs_update(
      source_x = source$x,
      source_y = source$y,
      target_x = target$x,
      target_y = target$y,
      allocation = 0.5
    )

    testthat::expect_s3_class(
      first,
      "ridge_shift"
    )

    testthat::expect_equal(
      first$decisions,
      second$decisions
    )

    testthat::expect_equal(
      first$coefficients,
      second$coefficients
    )

    testthat::expect_equal(
      first$selected_penalties,
      second$selected_penalties
    )

    testthat::expect_true(
      all(c("F", "G") %in%
        names(first$decisions))
    )
  }
)
