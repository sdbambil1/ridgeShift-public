plot.ridge_shift <- function(x, ...) {

  candidates <- c('A', 'B', 'C', 'D', 'E')
  scores <- x$decisions$F$validation_mse

  if (!is.numeric(scores) ||
      !all(candidates %in% names(scores)) ||
      any(!is.finite(scores[candidates]))) {
    stop('Invalid candidate validation scores.',
         call. = FALSE)
  }

  selected <- vapply(c('F', 'G'), function(rule) {
    x$decisions[[rule]]$selected
  }, character(1))

  if (!all(selected %in% candidates)) {
    stop('Invalid fitted selection decisions.',
         call. = FALSE)
  }

  labels <- c(
    'A  Retain source',
    'B  Recalibrate intercept',
    'C  Retune penalty',
    'D  Pooled ridge',
    'E  Target-only ridge'
  )

  for (i in seq_along(candidates)) {
    rules <- names(selected)[selected == candidates[i]]
    if (length(rules)) {
      labels[i] <- paste0(
        labels[i], '  [',
        paste(rules, collapse = ', '), ']'
      )
    }
  }

  values <- unname(scores[candidates])
  colors <- ifelse(
    candidates %in% selected,
    '#17548A', 'grey75'
  )

  old <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(old), add = TRUE)

  graphics::par(
    mar = c(4.5, 9.5, 3.5, 1),
    las = 1
  )

  graphics::barplot(
    rev(values),
    names.arg = rev(labels),
    horiz = TRUE,
    col = rev(colors),
    border = NA,
    xlim = c(0, max(values) * 1.12),
    xlab = 'Held-out validation MSE',
    main = 'Ridge updating candidates',
    cex.names = 0.8,
    ...
  )

  graphics::mtext(
    sprintf(
      'Adaptation n = %d | Validation n = %d',
      length(x$adaptation),
      length(x$validation)
    ),
    side = 3, line = 0.35, cex = 0.75
  )

  invisible(x)
}
