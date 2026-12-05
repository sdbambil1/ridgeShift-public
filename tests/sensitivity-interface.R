library(ridgeShift)

check_sensitivity_interface <- function() {
  previous <- options(width = 40L)
  on.exit(options(previous), add = TRUE)

  # Restore the caller's RNG configuration and state.
  previous_rng_kind <- RNGkind()
  had_rng_seed <- exists(
    ".Random.seed", envir = .GlobalEnv,
    inherits = FALSE
  )

  if (had_rng_seed) {
    previous_rng_seed <- get(
      ".Random.seed", envir = .GlobalEnv,
      inherits = FALSE
    )
  }

  on.exit({
    do.call(RNGkind, as.list(previous_rng_kind))

    if (had_rng_seed) {
      assign(
        ".Random.seed", previous_rng_seed,
        envir = .GlobalEnv
      )
    } else if (exists(
      ".Random.seed", envir = .GlobalEnv,
      inherits = FALSE
    )) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  }, add = TRUE)

  set.seed(2001L, kind = "L'Ecuyer-CMRG",
           normal.kind = "Inversion", sample.kind = "Rejection")

  beta <- c(1, -0.5)
  sample_data <- function(n, intercept) {
    x <- matrix(stats::rnorm(2L * n), ncol = 2L)
    list(x = x, y = drop(intercept + x %*% beta) + stats::rnorm(n))
  }
  source <- sample_data(100L, 0)
  target <- sample_data(80L, 0.3)
  truth <- list(intercept = 0.3, beta = beta,
                covariance = diag(2L), error_variance = 1)

  fit <- function(parameters = NULL) {
    rs_sensitivity(
      source$x, source$y, target$x, target$y,
      allocations = c(0.35, 0.50, 0.75),
      target_order = seq_len(nrow(target$x)),
      target_parameters = parameters
    )
  }

  observed <- fit()
  scored <- fit(truth)
  compact <- utils::capture.output(print(scored))
  headers <- grep("^ *(35|50|75)% \\| ", compact)
  expected_headers <- paste(
    rep(c("35%", "50%", "75%"), each = 2L),
    rep(c("Minimum MSE", "Conservative"), 3L), sep = " | "
  )

  stopifnot(
    identical(trimws(compact[headers]), expected_headers),
    all(grepl("^  Selected risk:", compact[headers + 3L])),
    all(grepl("^  Oracle risk:", compact[headers + 4L])),
    all(grepl("^  Regret:", compact[headers + 5L])),
    max(nchar(compact, type = "width")) <= 40L,
    !any(grepl("Oracle risk:", utils::capture.output(print(observed)),
               fixed = TRUE))
  )

  options(width = 100L)
  wide <- utils::capture.output(print(scored))
  stopifnot(
    any(grepl("Share.*Adapt.*Validate.*Rule.*Strategy", wide)),
    any(grepl("Share.*Rule.*Selected.*Oracle.*Regret", wide))
  )

  grDevices::pdf(file = NULL, width = 7, height = 5)
  on.exit(grDevices::dev.off(), add = TRUE)

  before <- graphics::par(c("mar", "mfrow", "mgp"))
  for (profile in list(observed, scored)) {
    result <- withVisible(plot(profile))
    stopifnot(
      !result$visible,
      identical(result$value, profile),
      identical(graphics::par(c("mar", "mfrow", "mgp")), before)
    )
  }
}

check_sensitivity_interface()
cat("PASS. Narrow and wide displays and both plot methods verified.\n")
