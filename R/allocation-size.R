# Internal stabilized-floor allocation convention.
# A multiplier of one is the smallest tested tolerance
# passing the predefined rational-arithmetic grids.
# Intentionally near-integer products inside the tolerance
# cannot always be distinguished from representation error.

rs_allocation_size <- function(m, allocation) {
  if (!is.numeric(m) || length(m) != 1L ||
      !is.finite(m) || m < 1 ||
      m != floor(m) || m > .Machine$integer.max) {
    stop("Invalid target sample size.", call. = FALSE)
  }

  if (!is.numeric(allocation) ||
      !length(allocation) ||
      any(!is.finite(allocation)) ||
      any(allocation <= 0 | allocation >= 1)) {
    stop("Invalid allocation fraction.", call. = FALSE)
  }

  x <- m * allocation
  nearest <- round(x)

  tolerance <- .Machine$double.eps *
    pmax(1, abs(x))

  floor(ifelse(
    abs(x - nearest) <= tolerance,
    nearest,
    x
  ))
}
