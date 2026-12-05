

testthat::test_that(
  "M3 reports use loaded namespace version metadata",
  {

    ns <- asNamespace("ridgeShift")

    actual <- as.character(
      base::getNamespaceVersion(ns)
    )

    testthat::expect_identical(
      actual, unname(read.dcf(file.path(base::getNamespaceInfo(ns, "path"), "DESCRIPTION"), fields = "Version")[1L, 1L])
    )

    testthat::expect_identical(
      actual,
      as.character(
        utils::packageVersion(
          "ridgeShift",
          lib.loc = dirname(
            getNamespaceInfo(ns, "path")
          )
        )
      )
    )

    report <- get(
      "rs_report",
      envir = ns,
      inherits = FALSE
    )

    # D1 extends the historical M3 interface.
    # Preserve every legacy argument and its position.

    testthat::expect_identical(
      names(formals(report)),
      c(
        "fit", "profile", "comparison",
        "digits", "display", "plots", "stability"
      )
    )

    original_report <- get(
      "rs_d1_original_report",
      envir = ns,
      inherits = FALSE
    )

    testthat::expect_identical(
      as.list(formals(report))[1:6],
      as.list(formals(original_report))
    )

    testthat::expect_null(
      formals(report)$stability
    )

    # Verify actual report operation with a small reproducible
    # fixture. No graphical device or Viewer is required.

    set.seed(2001)

    sx <- matrix(
      stats::rnorm(240),
      ncol = 3
    )

    tx <- matrix(
      stats::rnorm(180),
      ncol = 3
    )

    colnames(sx) <- colnames(tx) <-
      c("x1", "x2", "x3")

    sy <- drop(
      1 + sx %*% c(1, -0.5, 0.25) +
        stats::rnorm(nrow(sx))
    )

    ty <- drop(
      1 + tx %*% c(1, -0.5, 0.25) +
        stats::rnorm(nrow(tx))
    )

    fit <- ridgeShift::rs_update(
      sx, sy, tx, ty,
      allocation = 0.5
    )

    original <- serialize(
      fit, NULL
    )

    tables <- ridgeShift::rs_report(
      fit = fit,
      display = FALSE,
      plots = FALSE
    )

    testthat::expect_true(
      is.list(tables)
    )

    testthat::expect_true(
      length(tables) > 0L
    )

    testthat::expect_identical(
      serialize(fit, NULL),
      original
    )

    # Inspect live namespace implementations for the
    # dynamically generated subtitle.
    #
    # Evaluate only the identified metadata expressions;
    # no report rendering, file export or Viewer call.

    expressions <- list()

    visit <- function(x) {

      if (!is.call(x)) {
        return(invisible(NULL))
      }

      head <- paste(
        deparse(x[[1]]),
        collapse = ""
      )

      if (
        identical(head, "paste0") &&
          length(x) == 4L &&
          is.character(x[[2]]) &&
          grepl(
            "Version ",
            x[[2]],
            fixed = TRUE
          ) &&
          grepl(
            "getNamespaceVersion",
            paste(
              deparse(x[[3]]),
              collapse = ""
            ),
            fixed = TRUE
          )
      ) {

        expressions[[
          length(expressions) + 1L
        ]] <<- x
      }

      parts <- as.list(x)

      if (length(parts) > 1L) {

        for (i in seq.int(2L, length(parts))) {

          if (identical(
            unname(parts[i]),
            unname(alist(x = ))
          )) next

          visit(parts[[i]])
        }
      }

      invisible(NULL)
    }

    for (name in ls(ns, all.names = TRUE)) {

      object <- get(
        name,
        envir = ns,
        inherits = FALSE
      )

      if (is.function(object)) {

        visit(base::body(object))
      }
    }

    testthat::expect_true(
      length(expressions) >= 1L
    )

    for (expression in expressions) {

      rendered <- eval(
        expression,
        envir = ns
      )

      testthat::expect_true(grepl(
        paste("Version", actual),
        rendered,
        fixed = TRUE
      ))

      testthat::expect_false(grepl(
        "Version 0.1.0",
        rendered,
        fixed = TRUE
      ))
    }
  }
)





testthat::test_that(
  "D1 report and audit preserve legacy contracts and optional stability results",
  {

    ns <- asNamespace("ridgeShift")

    report <- get(
      "rs_report",
      envir = ns,
      inherits = FALSE
    )

    audit <- get(
      "rs_audit",
      envir = ns,
      inherits = FALSE
    )

    original_report <- get(
      "rs_d1_original_report",
      envir = ns,
      inherits = FALSE
    )

    original_audit <- get(
      "rs_d1_original_audit",
      envir = ns,
      inherits = FALSE
    )

    testthat::expect_identical(
      names(formals(report)),
      c(
        "fit", "profile", "comparison",
        "digits", "display", "plots", "stability"
      )
    )

    testthat::expect_identical(
      names(formals(audit)),
      c(
        "fit", "profile", "comparison",
        "seed", "stability"
      )
    )

    testthat::expect_identical(
      as.list(formals(report))[1:6],
      as.list(formals(original_report))
    )

    testthat::expect_identical(
      as.list(formals(audit))[1:4],
      as.list(formals(original_audit))
    )

    testthat::expect_null(
      formals(report)$stability
    )

    testthat::expect_null(
      formals(audit)$stability
    )

    # Deterministic fitted-object fixture.

    set.seed(
      2001L,
      kind = "L'Ecuyer-CMRG"
    )

    x <- cbind(
      x1 = sin(seq_len(40L) / 5),
      x2 = cos(seq_len(40L) / 7)
    )

    sy <- 1 + x[, 1L] -
      .3 * x[, 2L] +
      sin(seq_len(40L)) / 5

    ty <- 1.4 + .8 * x[, 1L] -
      .3 * x[, 2L] +
      cos(seq_len(40L)) / 5

    fit <- ridgeShift::rs_update(
      x, sy, x, ty,
      allocation = .5,
      lambda = c(.001, .01, .1, 1),
      target_order = seq_len(40L)
    )

    fit_snapshot <- serialize(
      fit,
      NULL
    )

    stability <- ridgeShift::rs_stability(
      fit
    )

    stability_snapshot <- serialize(
      stability,
      NULL
    )

    # Historical six-argument positional calls remain valid.

    reference_console <- utils::capture.output({

      reference_report <- original_report(
        fit, NULL, NULL, 5L, FALSE, FALSE
      )

    })

    legacy_console <- utils::capture.output({

      legacy_report <- report(
        fit, NULL, NULL, 5L, FALSE, FALSE
      )

    })

    testthat::expect_identical(
      legacy_report,
      reference_report
    )

    testthat::expect_identical(
      legacy_console,
      reference_console
    )

    explicit_null_console <- utils::capture.output({

      explicit_null_report <- report(
        fit = fit,
        display = FALSE,
        plots = FALSE,
        stability = NULL
      )

    })

    testthat::expect_identical(
      explicit_null_report,
      reference_report
    )

    testthat::expect_identical(
      explicit_null_console,
      reference_console
    )

    # Stability-only reporting.

    stability_only <- withVisible(
      report(
        display = FALSE,
        plots = FALSE,
        stability = stability
      )
    )

    testthat::expect_false(
      stability_only$visible
    )

    testthat::expect_identical(
      stability_only$value,
      list(
        existing = NULL,
        stability = stability
      )
    )

    # Combined reporting retains every legacy table.

    combined_console <- utils::capture.output({

      combined_report <- report(
        fit = fit,
        display = FALSE,
        plots = FALSE,
        stability = stability
      )

    })

    testthat::expect_identical(
      combined_report$existing,
      reference_report
    )

    testthat::expect_identical(
      combined_report$stability,
      stability
    )

    testthat::expect_identical(
      combined_console,
      reference_console
    )

    # Audit timestamps are legitimately time-dependent.
    # Compare all remaining metadata and results unchanged.

    remove_timestamp <- function(x) {

      if (
        is.list(x$metadata) &&
        "audit_time" %in% names(x$metadata)
      ) {
        x$metadata$audit_time <- NULL
      }

      x
    }

    reference_audit <- original_audit(
      fit,
      NULL,
      NULL,
      2001L
    )

    legacy_audit <- audit(
      fit,
      NULL,
      NULL,
      2001L
    )

    testthat::expect_identical(
      remove_timestamp(legacy_audit),
      remove_timestamp(reference_audit)
    )

    testthat::expect_identical(
      remove_timestamp(
        audit(
          fit = fit,
          seed = 2001L,
          stability = NULL
        )
      ),
      remove_timestamp(reference_audit)
    )

    audit_only <- audit(
      stability = stability
    )

    testthat::expect_null(
      audit_only$existing
    )

    testthat::expect_identical(
      audit_only$mode,
      stability$mode
    )

    testthat::expect_identical(
      audit_only$definitions,
      stability$definitions
    )

    testthat::expect_identical(
      audit_only$thresholds,
      stability$thresholds
    )

    testthat::expect_identical(
      audit_only$rules,
      stability$rules
    )

    testthat::expect_identical(
      audit_only$limitations,
      stability$limitations
    )

    combined_audit <- audit(
      fit = fit,
      seed = 2001L,
      stability = stability
    )

    testthat::expect_identical(
      remove_timestamp(combined_audit$existing),
      remove_timestamp(reference_audit)
    )

    testthat::expect_identical(
      combined_audit$definitions,
      stability$definitions
    )

    # Invalid stability inputs must not be accepted.

    testthat::expect_error(
      report(
        display = FALSE,
        plots = FALSE,
        stability = list()
      ),
      "Invalid stability object"
    )

    testthat::expect_error(
      audit(stability = list()),
      "Invalid stability object"
    )

    # Reporting and auditing must not modify their input objects.

    testthat::expect_identical(
      serialize(fit, NULL),
      fit_snapshot
    )

    testthat::expect_identical(
      serialize(stability, NULL),
      stability_snapshot
    )
  }
)


testthat::test_that(
  "D1 replication audit retains matching declarations and exclusions",
  {

    records <- data.frame(
      design_id = "D",
      replication_id = c("1", "2", "1", "3"),
      configuration_id = c(
        "left", "left",
        "right", "right"
      ),
      rule = "F",
      selected = c("A", "B", "B", "C"),
      pair_id = c("p1", "p2", "p1", "p3"),
      stringsAsFactors = FALSE
    )

    records$available <- rep(
      list(LETTERS[1:5]),
      nrow(records)
    )

    declaration <- data.frame(
      design_id = "D",
      from_configuration = "left",
      to_configuration = "right",
      from_rule = "F",
      to_rule = "F",
      matching_design = "Deterministic matched repetitions",
      stringsAsFactors = FALSE
    )

    stability <- ridgeShift::rs_stability(
      records,
      comparisons = declaration
    )

    original <- serialize(
      stability,
      NULL
    )

    result <- ridgeShift::rs_audit(
      stability = stability
    )

    testthat::expect_null(
      result$existing
    )

    testthat::expect_identical(
      result$mode,
      "C"
    )

    testthat::expect_length(
      result$comparisons,
      1L
    )

    comparison <- result$comparisons[[1L]]

    testthat::expect_equal(
      comparison$matched,
      1L
    )

    testthat::expect_equal(
      nrow(comparison$exclusions),
      2L
    )

    testthat::expect_identical(
      comparison$declaration,
      stability$comparisons[[1L]]$declaration
    )

    testthat::expect_identical(
      comparison$exclusions,
      stability$comparisons[[1L]]$exclusions
    )

    testthat::expect_identical(
      result$definitions,
      stability$definitions
    )

    testthat::expect_identical(
      serialize(stability, NULL),
      original
    )
  }
)


