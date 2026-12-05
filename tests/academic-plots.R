library(ridgeShift)

objects <- readRDS(
  'academic-plot-fixtures.rds'
)

classes <- c(
  'ridge_shift',
  'ridge_sensitivity',
  'ridge_risk_comparison'
)

stopifnot(length(objects) == 3L)

for (i in seq_along(classes)) {

  method <- getS3method(
    'plot', classes[i]
  )

  stopifnot(is.function(method))

  stopifnot(identical(
    attr(method, 'ridgeShift_plot_version'),
    'academic-v3'
  ))

  if (capabilities('png')) {

    filename <- tempfile(fileext = '.png')

    grDevices::png(
      filename,
      width = 1100,
      height = 750,
      res = 130
    )

    result <- try(
      plot(objects[[i]]),
      silent = TRUE
    )

    grDevices::dev.off()

    stopifnot(
      !inherits(result, 'try-error'),
      file.exists(filename),
      file.info(filename)$size > 1000
    )

    unlink(filename)
  }
}

# Test documented by_scenario argument.

risk <- getS3method(
  'plot', 'ridge_risk_comparison'
)

stopifnot(
  'by_scenario' %in% names(formals(risk))
)

if (capabilities('png')) {

  risk_object <- objects[[3L]]

  for (mode in c(FALSE, TRUE)) {

    filename <- tempfile(fileext = '.png')

    grDevices::png(
      filename,
      width = 1100,
      height = 750,
      res = 130
    )

    result <- try(
      plot(risk_object, by_scenario = mode),
      silent = TRUE
    )

    grDevices::dev.off()

    stopifnot(
      !inherits(result, 'try-error'),
      file.exists(filename),
      file.info(filename)$size > 1000
    )

    unlink(filename)
  }
}

cat('ALL ACADEMIC PLOT TESTS PASSED\n')

# Deterministic replacement-fixture regression contract.
local({
verify_cases <- function (cases) 
{
    objects <- cases$fixture
    stopifnot(length(objects) == 3L, identical(class(objects[[1L]]), "ridge_shift"), identical(class(objects[[2L]]), "ridge_sensitivity"), identical(class(objects[[3L]]), "ridge_risk_comparison"))
    scores <- objects[[1L]]$decisions$F$validation_mse
    stopifnot(identical(names(scores), LETTERS[1:5]), all(is.finite(scores)), all(scores >= 0), identical(names(which.min(scores)), "B"), scores[["A"]] == scores[["C"]], objects[[1L]]$decisions$G$selected == "A")
    a <- objects[[2L]]$decisions
    stopifnot(identical(sort(unique(a$allocation)), c(0.35, 0.5, 0.65, 0.8)), nrow(a) == 8L, all(table(a$allocation, a$rule) == 1L), all(a$selected %in% LETTERS[1:5]))
    for (x in list(cases$risk, cases$single)) {
        d <- x$decisions
        stopifnot(all(is.finite(d$selected_risk)), all(is.finite(d$oracle_risk)), all(is.finite(d$selection_regret)), all(d$selected_risk >= d$oracle_risk), all(d$oracle_risk >= 0), all(d$selection_regret >= 0), all(d$selected_risk - d$oracle_risk == d$selection_regret))
    }
    paired <- objects[[3L]]$summary
    stopifnot(all(paired$selected_risk_difference < 0), all(paired$simultaneous_lower < 0), all(paired$simultaneous_upper > 0), all(paired$n_pairs == 12L))
    b <- cases$boundary$summary
    stopifnot(all(is.finite(b$selected_risk_difference)), all(is.finite(b$simultaneous_lower)), all(is.finite(b$simultaneous_upper)), all(b$simultaneous_lower <= b$simultaneous_upper), any(b$selected_risk_difference < 0), any(b$selected_risk_difference > 0), any(b$selected_risk_difference < b$simultaneous_lower | b$selected_risk_difference > b$simultaneous_upper), any(b$simultaneous_lower == b$simultaneous_upper), length(unique(cases$single$decisions$allocation)) == 1L, all(cases$single$decisions$selection_regret == 
        0))
    invisible(TRUE)
}

additional_driver <- function () 
{
    generator <- system.file("reproducibility", "generate-academic-fixtures.R", package = "ridgeShift", mustWork = TRUE)
    generator_env <- new.env(parent = baseenv())
    rng_kind <- RNGkind()
    rng_exists <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    if (rng_exists) {
        rng_before <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    }
    sys.source(generator, envir = generator_env)
    cases <- generator_env$make_academic_cases()
    stopifnot(identical(cases$fixture, readRDS("academic-plot-fixtures.rds")), identical(cases, generator_env$make_academic_cases()), identical(RNGkind(), rng_kind), identical(exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE), rng_exists))
    if (rng_exists) {
        stopifnot(identical(get(".Random.seed", envir = .GlobalEnv, inherits = FALSE), rng_before))
    }
    verify_cases(cases)
    stopifnot(capabilities("png"))
    draw_test <- function(object, ...) {
        path <- tempfile(fileext = ".png")
        grDevices::png(path, width = 1300, height = 900, res = 120)
        device <- grDevices::dev.cur()
        on.exit({
            if (device %in% grDevices::dev.list()) {
                grDevices::dev.off(device)
            }
            unlink(path)
        }, add = TRUE)
        before <- serialize(object, NULL)
        graphics::plot(object, ...)
        stopifnot(identical(serialize(object, NULL), before))
        grDevices::dev.off(device)
        stopifnot(file.exists(path), file.info(path)$size > 1000)
        invisible(TRUE)
    }
    draw_test(cases$risk)
    draw_test(cases$boundary, by_scenario = FALSE)
    draw_test(cases$boundary, by_scenario = TRUE)
    draw_test(cases$single)
    cat("SYNTHETIC GRAPHICAL REGRESSION CONTRACT: PASS\n")
    invisible(TRUE)
}
additional_driver()
})
