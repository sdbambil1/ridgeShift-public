

library(ridgeShift)

local({

  set.seed(2001L, kind = "L'Ecuyer-CMRG")

  ns <- asNamespace("ridgeShift")

  internal <- function(name) {
    get(name, envir = ns, inherits = FALSE)
  }

  same <- function(a, b) {

    isTRUE(all.equal(
      a, b,
      check.attributes = FALSE,
      tolerance = 1e-12
    ))
  }

  rejects <- function(expr, pattern) {

    msg <- tryCatch(
      {
        force(expr)
        NULL
      },
      error = conditionMessage
    )

    stopifnot(
      is.character(msg),
      length(msg) == 1L,
      grepl(pattern, msg, ignore.case = TRUE)
    )
  }

  candidate <- internal("rs_d1_candidates")
  transition <- internal("rs_d1_transition")
  risk <- internal("rs_d1_risk")

  # Candidate availability, ties and materiality.

  z <- candidate(
    c(A = 4, B = 2, C = 2, D = 3),
    1, 2, .5
  )

  stopifnot(
    identical(z$available, c(TRUE, TRUE, TRUE, TRUE, FALSE)),
    same(z$gap_to_minimum, c(2, 0, 0, 1, NA)),
    identical(z$exact_tie, c(FALSE, TRUE, TRUE, FALSE, NA)),
    identical(z$near_tie, c(FALSE, TRUE, TRUE, TRUE, NA)),
    same(z$absolute_improvement, c(0, 2, 2, 1, NA)),
    same(z$relative_improvement, c(0, .5, .5, .25, NA)),
    identical(z$material_absolute, c(FALSE, FALSE, FALSE, FALSE, NA)),
    identical(z$material_relative, c(FALSE, FALSE, FALSE, FALSE, NA))
  )

  stopifnot(
    all(is.na(candidate(c(A = 0, B = 1))$relative_improvement)),
    all(is.na(candidate(c(B = 1))$absolute_improvement)),
    all(is.na(candidate(
      c(A = 1e-300, B = 1e300)
    )$relative_improvement[2:5]))
  )

  rejects(candidate(c(A = -1)), "nonnegative")
  rejects(candidate(c(A = NaN)), "finite")
  rejects(candidate(c(A = Inf)), "finite")
  rejects(candidate(c(A = NA_real_)), "No available")
  rejects(candidate(c(A = 1, A = 2)), "Invalid")
  rejects(candidate(c(X = 1)), "Invalid")

  rejects(
    candidate(matrix(1, 1, 1, dimnames = list("A", "A"))),
    "Invalid"
  )

  # Independent asymmetric transition reference.

  t1 <- transition(
    c("A", "A", "B", "C"),
    c("B", "B", "A", "C")
  )

  expected <- matrix(0, 5, 5)

  expected[1, 2] <- 2
  expected[2, 1] <- 1
  expected[3, 3] <- 1

  stopifnot(
    t1$matched == 4,
    t1$switching == 3,
    t1$switching_proportion == .75,
    identical(dim(t1$counts), c(5L, 5L)),
    same(as.numeric(t1$counts), as.numeric(expected)),
    same(t1$joint, expected / 4),
    same(t1$from_marginal, rowSums(expected)),
    same(t1$to_marginal, colSums(expected)),
    same(
      rowSums(t1$row_conditional[1:3, , drop = FALSE]),
      rep(1, 3)
    ),
    same(
      colSums(t1$column_conditional[, 1:3, drop = FALSE]),
      rep(1, 3)
    ),
    all(is.na(t1$row_conditional[4:5, ])),
    all(is.na(t1$column_conditional[, 4:5]))
  )

  t2 <- transition(
    c("A", "A", "B"),
    c("A", "B", "B")
  )

  stopifnot(
    t2$row_conditional["A", "B"] == .5,
    t2$column_conditional["A", "B"] == .5
  )

  empty <- transition(character(), character())

  stopifnot(
    empty$matched == 0,
    empty$switching == 0,
    is.na(empty$switching_proportion),
    all(is.na(empty$joint)),
    all(is.na(empty$row_conditional)),
    all(is.na(empty$column_conditional))
  )

  rejects(transition("A", c("A", "B")), "Invalid transition")
  rejects(transition("X", "A"), "Invalid transition")
  rejects(transition(NA_character_, "A"), "Invalid transition")

  # Explicit matched replication fixture.

  records <- data.frame(
    design_id = "D",
    replication_id = as.character(c(1:5, 1:4, 6)),
    configuration_id = rep(c("left", "right"), each = 5),
    rule = "F",
    selected = c(
      "A", "A", "B", NA, "E",
      "B", "B", "A", "D", "C"
    ),
    pair_id = paste0("p", c(1:5, 1:4, 6)),
    stringsAsFactors = FALSE
  )

  records$available <- rep(
    list(LETTERS[1:5]),
    nrow(records)
  )

  records$available[[1L]] <- c("A", "B")

  records$assessment_risk <- c(
    4, 5, 6, 7, 8,
    3, 7, 6, 7, 9
  )

  records$assessment_id <- "assessment"
  records$assessment_independent <- TRUE

  records$population_risk <- records$assessment_risk
  records$population_id <- "population"
  records$oracle_risk <- 2

  records$selection_regret <-
    records$population_risk - records$oracle_risk

  decl <- data.frame(
    design_id = "D",
    from_configuration = "left",
    to_configuration = "right",
    from_rule = "F",
    to_rule = "F",
    matching_design = "deterministic matched fixture"
  )

  before <- serialize(records, NULL)

  obj <- rs_stability(
    records,
    comparisons = decl
  )

  c1 <- obj$comparisons[[1L]]

  stopifnot(
    identical(serialize(records, NULL), before),
    c1$unmatched_from == 1L,
    c1$unmatched_to == 1L,
    c1$missing_selection_pairs == 1L,
    nrow(c1$exclusions) == 3L,
    c1$transition$matched == 3L,
    c1$transition$counts["A", "B"] == 2,
    c1$transition$counts["B", "A"] == 1,
    same(c1$risk$assessment_difference, c(-1, 2, 0)),
    same(c1$risk$population_difference, c(-1, 2, 0)),
    same(c1$risk$regret_from, c(2, 3, 4)),
    same(c1$risk$regret_to, c(1, 5, 4))
  )

  f <- obj$frequencies[
    obj$frequencies$configuration_id == "left",
  ]

  stopifnot(
    all(f$effective_replications == 4),
    all(f$missing_selections == 1),
    sum(f$selection_count) == 4,
    sum(f$proportion) == 1,
    f$available_count[f$candidate == "C"] == 4
  )

  reversed <- records[
    rev(seq_len(nrow(records))),
  ]

  stopifnot(
    identical(
      obj,
      rs_stability(reversed, comparisons = decl)
    )
  )

  # Availability and pairing safeguards.

  bad <- records
  bad$available[[1L]] <- "B"

  rejects(rs_stability(bad), "unavailable")

  bad <- records
  bad$available[[1L]] <- c("A", "A")

  rejects(rs_stability(bad), "availability")

  rejects(
    rs_stability(rbind(records, records[1L, ])),
    "Duplicate"
  )

  bad <- records
  bad$pair_id[2L] <- bad$pair_id[1L]

  rejects(
    rs_stability(bad, comparisons = decl),
    "ambiguous"
  )

  bad <- records
  bad$replication_id[6L] <- "other"

  rejects(
    rs_stability(bad, comparisons = decl),
    "inconsistent replication"
  )

  bad <- records
  bad$pair_id[1L] <- NA_character_

  rejects(
    rs_stability(bad, comparisons = decl),
    "pairing identifier"
  )

  bad <- records
  bad$pair_id <- NULL

  rejects(
    rs_stability(bad, comparisons = decl),
    "Explicit pair_id"
  )

  # Common risk definitions.

  bad <- records

  bad$assessment_independent[6L] <- FALSE
  bad$population_id[7L] <- "other"

  c2 <- rs_stability(
    bad,
    comparisons = decl
  )$comparisons[[1L]]$risk

  stopifnot(
    is.na(c2$assessment_difference[1L]),
    is.na(c2$population_difference[2L]),
    is.na(c2$regret_from[2L]),
    is.na(c2$regret_to[2L]),
    c2$assessment_status[1L] ==
      "common_independent_basis_not_established",
    c2$population_status[2L] ==
      "common_population_not_established"
  )

  bad <- records
  bad$assessment_id[6L] <- "different assessment"

  c3 <- rs_stability(
    bad,
    comparisons = decl
  )$comparisons[[1L]]$risk

  stopifnot(is.na(c3$assessment_difference[1L]))

  # Invalid risks in unmatched records.

  bad <- records
  bad$oracle_risk[5L] <- 100

  rejects(rs_stability(bad), "Oracle risk")

  bad <- records
  bad$selection_regret[5L] <- 100

  rejects(rs_stability(bad), "Inconsistent")

  bad <- records
  bad$population_risk[5L] <- Inf

  rejects(rs_stability(bad), "Invalid risk")

  bad <- records
  bad$population_risk[5L] <- NaN

  rejects(rs_stability(bad), "Invalid risk")

  bad <- records
  bad$assessment_independent <- as.integer(
    bad$assessment_independent
  )

  rejects(rs_stability(bad), "logical")

  bad <- records

  bad$population_risk[5L] <- 1e-200
  bad$oracle_risk[5L] <- 2e-200
  bad$selection_regret[5L] <- 0

  rejects(rs_stability(bad), "Oracle risk")

  bad <- records
  bad$population_risk[5L] <- NA_real_

  rejects(rs_stability(bad), "requires")

  bad <- records
  bad$oracle_risk <- NULL

  rejects(rs_stability(bad), "requires")

  # Confirmed zero-row production defect.

  pairs <- c1$matched_pairs[FALSE, , drop = FALSE]

  r0 <- risk(
    records[FALSE, , drop = FALSE],
    records[FALSE, , drop = FALSE],
    pairs
  )

  stopifnot(
    nrow(r0) == 0L,
    identical(r0$assessment_difference, numeric()),
    identical(r0$population_difference, numeric()),
    identical(r0$regret_from, numeric()),
    identical(r0$regret_to, numeric()),
    identical(r0$assessment_status, character()),
    identical(r0$population_status, character())
  )

  bad <- records

  bad$pair_id[
    bad$configuration_id == "right"
  ] <- paste0("q", 1:5)

  c0 <- rs_stability(
    bad,
    comparisons = decl
  )$comparisons[[1L]]

  stopifnot(
    c0$transition$matched == 0,
    nrow(c0$risk) == 0L,
    nrow(c0$exclusions) == 10L
  )

  f0 <- rs_stability(
    records[FALSE, , drop = FALSE]
  )$frequencies

  stopifnot(
    nrow(f0) == 0L,
    identical(names(f0), names(obj$frequencies))
  )

  bad <- records
  bad$selected[] <- NA_character_

  stopifnot(
    all(is.na(rs_stability(bad)$frequencies$proportion))
  )

  # F/G agreement and direction invariance.

  fg <- records

  fg$rule[
    fg$configuration_id == "right"
  ] <- "G"

  fg$configuration_id <- "same"

  dg <- decl

  dg$from_configuration <- "same"
  dg$to_configuration <- "same"
  dg$to_rule <- "G"

  fgobj <- rs_stability(
    fg,
    comparisons = dg
  )

  ag <- fgobj$comparisons[[1L]]$FG_agreement

  stopifnot(
    sum(ag$count) == 3L,
    ag$count[ag$category == "F_retains_G_updates"] == 2L,
    ag$count[ag$category == "F_updates_G_retains"] == 1L
  )

  dg$from_rule <- "G"
  dg$to_rule <- "F"

  stopifnot(
    identical(
      ag,
      rs_stability(
        fg,
        comparisons = dg
      )$comparisons[[1L]]$FG_agreement
    )
  )

  # Analytical population risk and fitted-object preservation.

  x <- cbind(
    x1 = sin(seq_len(40)),
    x2 = cos(seq_len(40) / 3)
  )

  y <- .5 + x[, 1L] - .2 * x[, 2L] +
    sin(seq_len(40) / 7)

  truth <- list(
    intercept = .5,
    beta = c(1, -.2),
    covariance = diag(2),
    error_variance = .25,
    mean = c(0, 0)
  )

  fit <- rs_update(
    x, y, x, y + .2,
    target_order = seq_len(nrow(x)),
    lambda = c(.01, .1, 1),
    target_parameters = truth
  )

  serialized <- serialize(fit, NULL)

  report1 <- rs_report(
    fit = fit,
    display = FALSE,
    plots = FALSE
  )

  audit1 <- rs_audit(
    fit = fit,
    seed = 2001L
  )

  s <- rs_stability(
    fit,
    near_tie = .001,
    materiality = .01
  )

  expected_risk <- vapply(
    seq_len(ncol(fit$coefficients)),
    function(j) {

      b <- fit$coefficients[, j]

      .25 + (b[1L] - .5)^2 +
        sum((b[-1L] - c(1, -.2))^2)

    },
    numeric(1L)
  )

  stopifnot(
    same(fit$risk$candidate_risk, expected_risk),
    identical(s$population_risk, fit$risk),
    same(
      fit$risk$selection_regret,
      fit$risk$selected_risk - min(expected_risk)
    ),
    identical(serialize(fit, NULL), serialized)
  )

  report2 <- rs_report(
    fit = fit,
    display = FALSE,
    plots = FALSE
  )

  audit2 <- rs_audit(
    fit = fit,
    seed = 2001L
  )

  stopifnot(identical(report1, report2))

  audit_fields <- c(
    "model_selections",
    "candidate_validation_mse",
    "allocation_decisions",
    "paired_risk_comparison"
  )

  for (field in audit_fields) {
    stopifnot(identical(audit1[[field]], audit2[[field]]))
  }

  # Sensitivity alignment and preservation.

  profile <- rs_sensitivity(
    x, y, x, y + .2,
    allocations = c(.5, .8),
    target_order = seq_len(nrow(x)),
    lambda = c(.01, .1, 1),
    target_parameters = truth
  )

  snapshot <- serialize(profile, NULL)

  p <- rs_stability(profile)

  stopifnot(
    nrow(p$decisions) == 4L,
    nrow(p$allocation_changes) == 2L,
    identical(serialize(profile, NULL), snapshot),
    is.null(p$frequencies)
  )

  for (i in seq_along(profile$fits)) {

    stopifnot(
      identical(
        p$profiles[[i]]$population_risk,
        profile$fits[[i]]$risk
      )
    )
  }

  corrupt <- profile
  corrupt$fits <- rev(corrupt$fits)

  rejects(rs_stability(corrupt), "alignment")

  badfit <- fit

  badfit$decisions$G$validation_mse <- c(
    A = 1,
    A = 1
  )

  rejects(rs_stability(badfit), "contracts")

  one <- rs_sensitivity(
    x, y, x, y + .2,
    allocations = .5,
    target_order = seq_len(nrow(x)),
    lambda = c(.01, .1, 1),
    target_parameters = truth
  )

  one_stability <- rs_stability(one)

  stopifnot(
    nrow(one_stability$decisions) == 2L,
    is.null(one_stability$allocation_changes) ||
      nrow(one_stability$allocation_changes) == 0L
  )

  # Existing paired comparative inference.

  cr <- do.call(
    rbind,
    lapply(1:4, function(i) {

      transform(
        profile$decisions,
        scenario = "fixture",
        budget = nrow(x),
        replication = i,
        selected_risk = selected_risk + i * allocation / 10,
        oracle_risk = oracle_risk + i * allocation / 10
      )
    })
  )

  cmp1 <- rs_compare_risk(
    cr,
    allocations = c(.5, .8),
    method = "normal"
  )

  invisible(rs_stability(profile))

  cmp2 <- rs_compare_risk(
    cr,
    allocations = c(.5, .8),
    method = "normal"
  )

  stopifnot(
    identical(cmp1$summary, cmp2$summary),
    identical(
      cmp1$paired_differences,
      cmp2$paired_differences
    ),
    same(
      cmp1$summary$selected_risk_difference,
      cmp1$summary$oracle_risk_difference +
        cmp1$summary$regret_difference
    )
  )

  # Confirmed heatmap orientation correction.

  method <- internal("plot.ridge_stability")

  image_calls <- list()

  walk <- function(node) {

    if (is.call(node)) {

      target <- paste(
        deparse(node[[1L]]),
        collapse = ""
      )

      if (identical(target, "graphics::image")) {
      image_calls[[length(image_calls) + 1L]] <<- node
      }

      parts <- as.list(node)

      for (i in seq_along(parts)) {

        if (identical(
          unname(parts[i]),
          unname(alist(x = ))
        )) next

        walk(parts[[i]])
      }
    }

    invisible(NULL)
  }

  walk(base::body(method))

  stopifnot(
    length(image_calls) == 1L,
    identical(image_calls[[1L]][[4L]], quote(m))
  )

  # Programmatic graphical verification without opening devices.

  captured <- new.env(parent = emptyenv())

  captured$calls <- list()

  mock <- new.env(parent = environment(method))

  mock$Sys.getenv <- function(...) "1"

  mock$mock_device <- function(...) {
    stats::setNames(2L, "RStudioGD")
  }

  mock$mock_par <- function(...) {
    if (identical(captured$type, "improvement")) {
      graphics::par(...)
    } else {
      list()
    }
  }

  graphics_functions <- c(
    "image",
    "axis",
    "text",
    "barplot",
    "abline",
    "legend",
    "plot",
    "plot.new"
  )

  for (nm in graphics_functions) {

    mock[[paste0("mock_", nm)]] <- local({

      key <- nm

      function(...) {

        captured$calls[[length(captured$calls) + 1L]] <-
          list(
            name = key,
            args = list(...)
          )

        # Execute the real graphics operation only for
        # the geometry-dependent improvement branch.
        # Preserve all original call-capture semantics.
        if (identical(captured$type, "improvement")) {
          getExportedValue("graphics", key)(...)
        } else {
          invisible(NULL)
        }
      }
    })
  }

  rewrite <- function(node) {

    if (!is.call(node)) return(node)

    head <- paste(
      deparse(node[[1L]]),
      collapse = ""
    )

    if (head == "grDevices::dev.cur") {
      node[[1L]] <- as.name("mock_device")
    }

    if (head == "graphics::par") {
      node[[1L]] <- as.name("mock_par")
    }

    if (
      startsWith(head, "graphics::") &&
      head != "graphics::par"
    ) {

      node[[1L]] <- as.name(
        sub(
          "graphics::",
          "mock_",
          head,
          fixed = TRUE
        )
      )
    }

    parts <- as.list(node)

    for (i in seq_along(parts)) {

      if (identical(
        unname(parts[i]),
        unname(alist(x = ))
      )) next

      parts[i] <- list(rewrite(parts[[i]]))
    }

    as.call(parts)
  }

  method <- base::`body<-`(
    method,
    value = rewrite(base::body(method))
  )

  environment(method) <- mock

  demonstrations <- list(
    improvement = s,
    frequency = obj,
    transition = obj,
    switching = obj,
    agreement = fgobj,
    regret = obj
  )

  for (type in names(demonstrations)) {

    captured$calls <- list()

    captured$type <- type

    if (identical(type, "improvement")) {

      # Real in-memory device for physical measurements.
      # No PDF, image file or separate window is created.

      capture <- ragg::agg_capture(
        width = 7,
        height = 6,
        units = "in",
        res = 120,
        background = "white"
      )

      device <- grDevices::dev.cur()

      out <- tryCatch({

        graphics::par(
          mar = c(3, 2.4, 2, 1),
          mgp = c(2, .6, 0),
          las = 1
        )

        answer <- withVisible(
          method(
            demonstrations[[type]],
            type = type
          )
        )

        stopifnot(
          grDevices::dev.cur() == device,
          length(unique(as.vector(capture()))) > 1L
        )

        # Confirm that the actual rendered bar heights
        # still equal the historical candidate values.

        bars <- Filter(
          function(a) a$name == "barplot",
          captured$calls
        )

        stopifnot(length(bars) == 1L)

        z <- demonstrations[[type]]$candidates

        expected <- z$absolute_improvement[
          is.finite(z$absolute_improvement)
        ]

        stopifnot(
          identical(
            as.numeric(bars[[1L]]$args[[1L]]),
            as.numeric(expected)
          )
        )

        answer

      }, finally = {

        if (device %in% grDevices::dev.list()) {
          grDevices::dev.off(device)
        }
      })

    } else {

      out <- withVisible(
        method(
          demonstrations[[type]],
          type = type
        )
      )
    }

    stopifnot(
      !out$visible,
      identical(out$value, demonstrations[[type]]),
      length(captured$calls) > 0L
    )

    if (type == "transition") {

      calls <- captured$calls

      images <- Filter(
        function(a) a$name == "image",
        calls
      )

      stopifnot(length(images) == 1L)

      img <- images[[1L]]$args

      stopifnot(
        identical(img[[3L]], c1$transition$joint),
        identical(img$xlab, "From strategy"),
        identical(img$ylab, "To strategy")
      )

      axes <- Filter(
        function(a) a$name == "axis",
        calls
      )

      stopifnot(
        length(axes) == 2L,
        identical(axes[[1L]]$args[[1L]], 1),
        identical(axes[[2L]]$args[[1L]], 2),
        identical(axes[[1L]]$args[[3L]], LETTERS[1:5]),
        identical(axes[[2L]]$args[[3L]], LETTERS[1:5])
      )

      cells <- Filter(
        function(a) a$name == "text",
        calls
      )

      stopifnot(length(cells) == 25L)

      for (cell in cells) {

        a <- cell$args

        expected_label <- sprintf(
          "%.2f",
          c1$transition$joint[a[[1L]], a[[2L]]]
        )

        stopifnot(
          identical(a[[3L]], expected_label)
        )
      }
    }
  }

  fixture_path <- Sys.getenv(
    "RIDGESHIFT_D1_DEMONSTRATIONS",
    unset = ""
  )

  if (nzchar(fixture_path)) {
    saveRDS(demonstrations, fixture_path)
  }

  cat(
    "Independent D1 deterministic regression assertions: PASS\n"
  )

})

