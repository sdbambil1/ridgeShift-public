

# ============================================================
# ridgeShift: import and audit regression coverage
# Synthetic fixtures only.
# ============================================================

testthat::test_that(
  "read_data validates file paths and file formats",
  {

    tmp <- tempfile("ridgeShift-input-")
    dir.create(tmp)
    on.exit(unlink(tmp, recursive = TRUE), add = TRUE)

    good <- data.frame(
      x1 = 1:8,
      x2 = c(2, 3, 5, 7, 11, 13, 17, 19),
      y = c(3, 2, 5, 4, 7, 6, 9, 8)
    )

    csv <- file.path(tmp, "good.csv")
    utils::write.csv(good, csv, row.names = FALSE)

    testthat::expect_error(
      ridgeShift::rs_read_data(NULL, "y"),
      "nonempty file path"
    )

    testthat::expect_error(
      ridgeShift::rs_read_data("", "y"),
      "nonempty file path"
    )

    testthat::expect_error(
      ridgeShift::rs_read_data(NA_character_, "y"),
      "nonempty file path"
    )

    testthat::expect_error(
      ridgeShift::rs_read_data(c(csv, csv), "y"),
      "nonempty file path"
    )

    testthat::expect_error(
      ridgeShift::rs_read_data(tmp, "y"),
      "not a directory"
    )

    txt <- file.path(tmp, "sample.txt")
    writeLines("sample", txt)

    testthat::expect_error(
      ridgeShift::rs_read_data(txt, "y"),
      "Unsupported file format"
    )

    for (response in list(
      NULL,
      "",
      NA_character_,
      1,
      c("y", "x1")
    )) {
      testthat::expect_error(
        ridgeShift::rs_read_data(csv, response),
        "response"
      )
    }

    for (sheet in list(
      0,
      -1,
      1.5,
      NA_real_,
      Inf,
      "",
      c(1, 2)
    )) {
      testthat::expect_error(
        ridgeShift::rs_read_data(
          csv,
          response = "y",
          sheet = sheet
        ),
        "sheet"
      )
    }

    # Worksheet names and indices are syntactically valid,
    # even though CSV input does not use an Excel worksheet.
    testthat::expect_equal(
      ridgeShift::rs_read_data(
        csv, "y", sheet = "Sheet1"
      )$n,
      8L
    )

    testthat::expect_equal(
      ridgeShift::rs_read_data(
        csv, "y", sheet = 2L
      )$n,
      8L
    )
  }
)

testthat::test_that(
  "read_data validates table structure and names",
  {

    tmp <- tempfile("ridgeShift-structure-")
    dir.create(tmp)
    on.exit(unlink(tmp, recursive = TRUE), add = TRUE)

    write_table <- function(data, filename) {
      f <- file.path(tmp, filename)
      utils::write.csv(
        data, f,
        row.names = FALSE,
        na = ""
      )
      f
    }

    single_row <- write_table(
      data.frame(x1 = 1, y = 2),
      "one-row.csv"
    )

    testthat::expect_error(
      ridgeShift::rs_read_data(single_row, "y"),
      "at least two observations"
    )

    one_column <- write_table(
      data.frame(y = 1:4),
      "one-column.csv"
    )

    testthat::expect_error(
      ridgeShift::rs_read_data(one_column, "y"),
      "at least one predictor"
    )

    unnamed <- data.frame(
      x1 = 1:4,
      y = 2:5
    )
    names(unnamed)[1] <- ""

    unnamed_file <- write_table(
      unnamed, "unnamed.csv"
    )

    testthat::expect_error(
      ridgeShift::rs_read_data(
        unnamed_file, "y"
      ),
      "nonempty names"
    )

    duplicate <- data.frame(
      x1 = 1:4,
      x2 = 2:5,
      y = 3:6
    )
    names(duplicate)[2] <- "x1"

    duplicate_file <- write_table(
      duplicate, "duplicate.csv"
    )

    testthat::expect_error(
      ridgeShift::rs_read_data(
        duplicate_file, "y"
      ),
      "Duplicate column names"
    )

    valid <- write_table(
      data.frame(
        x1 = 1:8,
        x2 = 8:1,
        y = 2:9
      ),
      "valid.csv"
    )

    for (pred in list(
      character(),
      1,
      NA_character_,
      c("x1", ""),
      c("x1", "x1")
    )) {
      testthat::expect_error(
        ridgeShift::rs_read_data(
          valid, "y",
          predictors = pred
        )
      )
    }

    testthat::expect_error(
      ridgeShift::rs_read_data(
        valid, "y", predictors = "y"
      ),
      "response column cannot also"
    )

    testthat::expect_error(
      ridgeShift::rs_read_data(
        valid, "y",
        predictors = "not_present"
      ),
      "Unknown predictor columns"
    )

    selected <- ridgeShift::rs_read_data(
      valid, "y",
      predictors = c("x2", "x1")
    )

    testthat::expect_identical(
      names(selected$x),
      c("x2", "x1")
    )

    testthat::expect_identical(
      selected$predictors,
      c("x2", "x1")
    )

    testthat::expect_identical(
      selected$format,
      "csv"
    )

    testthat::expect_null(selected$sheet)

    testthat::expect_equal(selected$n, 8L)
    testthat::expect_equal(selected$p, 2L)
  }
)

testthat::test_that(
  "read_data rejects invalid numeric observations",
  {

    tmp <- tempfile("ridgeShift-numeric-")
    dir.create(tmp)
    on.exit(unlink(tmp, recursive = TRUE), add = TRUE)

    original <- data.frame(
      x1 = c(1, 2, 3, 4, 5),
      x2 = c(2, 4, 6, 8, 10),
      y = c(3, 5, 7, 9, 11)
    )

    check_bad <- function(data, expected, file) {

      path <- file.path(tmp, file)

      utils::write.csv(
        data, path, row.names = FALSE
      )

      testthat::expect_error(
        ridgeShift::rs_read_data(
          path, response = "y"
        ),
        expected
      )
    }

    bad <- original
    bad$y <- as.character(bad$y)
    bad$y[1] <- "invalid"

    check_bad(
      bad,
      "must be numeric",
      "text-response.csv"
    )

    bad <- original
    bad$y[1] <- NA_real_

    check_bad(
      bad,
      "Missing values",
      "missing-response.csv"
    )

    bad <- original
    bad$x1[1] <- Inf

    check_bad(
      bad,
      "finite numeric values",
      "infinite-predictor.csv"
    )

    bad <- original
    bad$y[1] <- -Inf

    check_bad(
      bad,
      "finite numeric values",
      "infinite-response.csv"
    )
  }
)

# ------------------------------------------------------------
# Audit fixtures contain valid class structures, but are
# deterministic test objects, not simulated research results.
# ------------------------------------------------------------

audit_fixture <- function() {

  fit <- structure(
    list(
      decisions = list(
        F = list(
          selected = "B",
          validation_mse = c(
            A = 1.1,
            B = 0.9,
            C = 1.2,
            D = 1.0,
            E = 1.05
          )
        ),
        G = list(selected = "A")
      )
    ),
    class = "ridge_shift"
  )

  profile <- structure(
    list(
      decisions = data.frame(
        allocation = c(0.5, 0.5),
        rule = c("F", "G"),
        selected = c("B", "A")
      )
    ),
    class = "ridge_sensitivity"
  )

  comparison <- structure(
    list(
      summary = data.frame(
        estimate = 0.01,
        lower = -0.02,
        upper = 0.04
      )
    ),
    class = "ridge_risk_comparison"
  )

  list(
    fit = fit,
    profile = profile,
    comparison = comparison
  )
}

testthat::test_that(
  "audit records provided results without claiming RNG verification",
  {

    z <- audit_fixture()

    a <- ridgeShift::rs_audit(
      fit = z$fit,
      profile = z$profile,
      comparison = z$comparison,
      seed = 1998
    )

    testthat::expect_s3_class(
      a, "ridge_shift_audit"
    )

    testthat::expect_identical(
      a$metadata$package,
      "ridgeShift"
    )

    testthat::expect_identical(
      a$metadata$declared_seed,
      1998L
    )

    testthat::expect_false(
      a$metadata$seed_verified
    )

    testthat::expect_identical(
      a$model_selections$Selected,
      c("B", "A")
    )

    testthat::expect_equal(
      nrow(a$candidate_validation_mse),
      5L
    )

    testthat::expect_equal(
      a$allocation_decisions,
      z$profile$decisions
    )

    testthat::expect_equal(
      a$paired_risk_comparison,
      z$comparison$summary
    )

    testthat::expect_true(
      length(a$session_info) > 0L
    )

    testthat::expect_true(
      any(grepl(
        "does not verify the historical RNG seed",
        a$limitations,
        fixed = TRUE
      ))
    )

    no_seed <- ridgeShift::rs_audit(
      fit = z$fit
    )

    testthat::expect_null(
      no_seed$metadata$declared_seed
    )

    testthat::expect_null(
      no_seed$allocation_decisions
    )

    testthat::expect_null(
      no_seed$paired_risk_comparison
    )

    only_profile <- ridgeShift::rs_audit(
      profile = z$profile
    )

    testthat::expect_null(
      only_profile$model_selections
    )

    only_comparison <- ridgeShift::rs_audit(
      comparison = z$comparison
    )

    testthat::expect_null(
      only_comparison$candidate_validation_mse
    )
  }
)

testthat::test_that(
  "audit rejects invalid result objects and RNG seeds",
  {

    z <- audit_fixture()

    testthat::expect_error(
      ridgeShift::rs_audit(),
      "at least one"
    )

    testthat::expect_error(
      ridgeShift::rs_audit(fit = list()),
      "ridge_shift"
    )

    testthat::expect_error(
      ridgeShift::rs_audit(profile = list()),
      "ridge_sensitivity"
    )

    testthat::expect_error(
      ridgeShift::rs_audit(comparison = list()),
      "ridge_risk_comparison"
    )

    for (seed in list(
      -1,
      1.5,
      Inf,
      NA_real_,
      "1998",
      numeric(),
      c(1, 2),
      .Machine$integer.max + 1
    )) {
      testthat::expect_error(
        ridgeShift::rs_audit(
          fit = z$fit,
          seed = seed
        ),
        "nonnegative integer"
      )
    }

    testthat::expect_identical(
      ridgeShift::rs_audit(
        fit = z$fit,
        seed = 0
      )$metadata$declared_seed,
      0L
    )

    # Missing decisions

    bad <- z$fit
    bad$decisions <- list()

    testthat::expect_error(
      ridgeShift::rs_audit(fit = bad),
      "F/G decisions"
    )

    # Invalid selected strategy

    bad <- z$fit
    bad$decisions$G$selected <- "Z"

    testthat::expect_error(
      ridgeShift::rs_audit(fit = bad),
      "Invalid selected strategy"
    )

    bad <- z$fit
    bad$decisions$F$selected <- NA_character_

    testthat::expect_error(
      ridgeShift::rs_audit(fit = bad),
      "Invalid selected strategy"
    )

    # Invalid validation MSE

    bad <- z$fit
    bad$decisions$F$validation_mse["B"] <- NA_real_

    testthat::expect_error(
      ridgeShift::rs_audit(fit = bad),
      "incomplete or invalid"
    )

    bad <- z$fit
    names(bad$decisions$F$validation_mse)[1] <- "Z"

    testthat::expect_error(
      ridgeShift::rs_audit(fit = bad),
      "incomplete or invalid"
    )

    # Malformed optional summaries

    bad_profile <- z$profile
    bad_profile$decisions <- NULL

    testthat::expect_error(
      ridgeShift::rs_audit(profile = bad_profile),
      "Allocation decisions"
    )

    bad_comparison <- z$comparison
    bad_comparison$summary <- NULL

    testthat::expect_error(
      ridgeShift::rs_audit(
        comparison = bad_comparison
      ),
      "Paired comparison summary"
    )
  }
)


