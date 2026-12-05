library(ridgeShift)

stopifnot(all(c("rs_update", "rs_sensitivity", "rs_target_risk",
                "rs_compare_risk") %in% getNamespaceExports("ridgeShift")))

set.seed(2001L, kind = "L'Ecuyer-CMRG")
xs <- cbind(x1 = seq_len(30) / 10, x2 = sin(seq_len(30)))
xt <- cbind(x1 = seq_len(20) / 10, x2 = cos(seq_len(20)))
ys <- 1 + xs[, 1] - 0.5 * xs[, 2]
yt <- 1.3 + xt[, 1] - 0.5 * xt[, 2]
target <- list(intercept = 1.3, beta = c(1, -0.5),
               covariance = diag(2), error_variance = 1)
ord <- seq_len(nrow(xt))

fit <- rs_update(xs, ys, xt, yt, target_order = ord,
                 target_parameters = target)
stopifnot(
  identical(fit$risk, rs_target_risk(fit, target)),
  fit$risk$oracle_risk == min(fit$risk$candidate_risk),
  all(fit$risk$selection_regret >= 0)
)

# Use two generated datasets to exercise replication pairing.
records <- lapply(seq_len(2L), function(i) {
  profile <- rs_sensitivity(
    xs, ys, xt, yt + stats::rnorm(nrow(xt), sd = 0.1),
    target_order = ord, target_parameters = target
  )
  stopifnot(
    identical(profile$fits[[1L]]$adaptation, ord[1:10]),
    identical(profile$fits[[2L]]$adaptation, ord[1:16]),
    identical(profile$fits[[1L]]$coefficients[, "A"],
              profile$fits[[2L]]$coefficients[, "A"])
  )
  for (split in c(list(fit), profile$fits)) {
    newdata <- xt[1:3, , drop = FALSE]
    for (rule in c("F", "G")) {
      selected <- split$decisions[[rule]]$selected
      expected <- drop(cbind(1, newdata) %*% split$coefficients[, selected])
      actual <- stats::predict(split, newdata[, c("x2", "x1")], rule = rule)
      stopifnot(isTRUE(all.equal(actual, expected)))
    }
  }

  transform(profile$decisions, scenario = "intercept_shift",
            budget = nrow(xt), replication = i)
})

comparison <- rs_compare_risk(do.call(rbind, records))
tab <- comparison$summary
stopifnot(
  comparison$family_size == 2L,
  all(tab$n_pairs == 2L),
  isTRUE(all.equal(tab$selected_risk_difference,
                   tab$oracle_risk_difference + tab$regret_difference,
                   tolerance = 1e-10))
)
cat("PASS. All five public entry points work in the installed package.\n")
