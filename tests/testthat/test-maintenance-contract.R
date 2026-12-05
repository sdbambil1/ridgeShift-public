
testthat::test_that(
  "the public interface contains the documented functions",
  {

    expected <- c(
      "rs_update",
      "rs_sensitivity",
      "rs_target_risk",
      "rs_compare_risk",
      "rs_read_data",
      "rs_validate_data",
      "rs_report",
      "rs_audit"
    )

    exports <- getNamespaceExports("ridgeShift")

    testthat::expect_true(
      all(expected %in% exports)
    )

    for (name in expected) {

      testthat::expect_true(
        is.function(
          getExportedValue("ridgeShift", name)
        )
      )
    }
  }
)

testthat::test_that(
  "the maintenance policy is installed",
  {

    policy <- system.file(
      "MAINTENANCE.md",
      package = "ridgeShift",
      mustWork = TRUE
    )

    testthat::expect_true(file.exists(policy))

    lines <- readLines(policy, warn = FALSE)

    headings <- c(
      "Function documentation",
      "Test independence",
      "Supported R versions",
      "Continuous integration"
    )

    for (heading in headings) {

      testthat::expect_true(
        any(grepl(
          heading,
          lines,
          fixed = TRUE
        ))
      )
    }
  }
)

testthat::test_that(
  "DESCRIPTION records the package version",
  {

    version <- utils::packageDescription(
      "ridgeShift",
      fields = "Version"
    )

    testthat::expect_identical(
      version, as.character(base::getNamespaceVersion("ridgeShift"))
    )
  }
)
