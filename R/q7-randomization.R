
rs_q7_get_rng <-
function () 
{
    list(kind = RNGkind(), state = if (exists(".Random.seed", .GlobalEnv, inherits = FALSE)) get(".Random.seed", .GlobalEnv) else NULL)
}

rs_q7_restore_rng <-
function (z) 
{
    do.call(RNGkind, as.list(z$kind))
    if (is.null(z$state)) {
        if (exists(".Random.seed", .GlobalEnv, inherits = FALSE)) 
            rm(".Random.seed", envir = .GlobalEnv)
    }
    else {
        assign(".Random.seed", z$state, .GlobalEnv)
    }
    invisible(NULL)
}

rs_q7_adjacent <-
function (a, b) 
{
    if (a == b) 
        return(FALSE)
    lo <- min(a, b)
    hi <- max(a, b)
    bytes <- as.integer(writeBin(as.double(lo), raw(), size = 8L, endian = "little"))
    carry <- 1L
    for (i in seq_along(bytes)) {
        if (!carry) 
            break
        z <- bytes[i] + carry
        bytes[i] <- z%%256L
        carry <- z%/%256L
    }
    identical(as.raw(bytes), writeBin(as.double(hi), raw(), size = 8L, endian = "little"))
}

rs_q7_match <-
function (a, available) 
{
    stopifnot(is.numeric(a), length(a) == 1L, is.finite(a), a > 0, a < 1, is.numeric(available), all(is.finite(available)), all(available > 0 & available < 1), !anyDuplicated(available))
    exact <- which(available == a)
    if (length(exact) == 1L) 
        return(exact)
    adjacent <- which(vapply(available, function(b) rs_q7_adjacent(a, b), logical(1)))
    if (length(adjacent) != 1L) 
        stop("Allocation identity is unmatched or ambiguous.")
    adjacent
}

rs_q7_validate_registry <-
function (r) 
{
    stopifnot(inherits(r, "ridgeShift_allocation_registry"), identical(r$schema, 2L), is.numeric(r$allocations), all(is.finite(r$allocations)), all(r$allocations > 0 & r$allocations < 1), !anyDuplicated(r$allocations), length(r$allocations) == length(r$streams))
    states <- c(list(r$source, r$order, r$next_stream), r$streams)
    stopifnot(all(vapply(states, function(z) {
        is.integer(z) && length(z) == 7L && !anyNA(z)
    }, logical(1))))
    stopifnot(!anyDuplicated(vapply(states, paste, character(1), collapse = ",")))
    invisible(TRUE)
}

rs_allocation_registry <-
function (allocations, seed = 2001L, registry = NULL) 
{
    stopifnot(is.numeric(allocations), length(allocations) > 0L, all(is.finite(allocations)), all(allocations > 0 & allocations < 1), !anyDuplicated(allocations))
    creating <- is.null(registry)
if (creating) {
stopifnot(length(seed) == 1L, is.finite(seed), seed == floor(seed), seed >= 0, seed <= .Machine$integer.max)
        old <- rs_q7_get_rng()
        on.exit(rs_q7_restore_rng(old), add = TRUE)
        RNGkind("L'Ecuyer-CMRG", "Inversion", "Rejection")
        set.seed(as.integer(seed))
        source <- get(".Random.seed", .GlobalEnv)
        order <- parallel::nextRNGSubStream(source)
        registry <- structure(list(schema = 2L, seed = seed, allocations = numeric(), streams = list(), source = source, order = order, next_stream = parallel::nextRNGStream(source)), class = "ridgeShift_allocation_registry")
    }
    rs_q7_validate_registry(registry)
    for (a in if (creating) sort(as.double(allocations)) else as.double(allocations)) {
        if (a %in% registry$allocations) 
            next
        adjacent <- which(vapply(registry$allocations, function(b) rs_q7_adjacent(a, b), logical(1)))
        if (!creating && length(adjacent) > 0L)
stop("New allocation is adjacent to registered identity")
        registry$allocations <- c(registry$allocations, a)
        registry$streams[[length(registry$streams) + 1L]] <- registry$next_stream
        registry$next_stream <- parallel::nextRNGStream(registry$next_stream)
    }
    mapped <- vapply(allocations, rs_q7_match, integer(1), available = registry$allocations)
    if (anyDuplicated(mapped)) 
        stop("Duplicate resolved allocation identities.")
    rs_q7_validate_registry(registry)
    registry
}

rs_q7_draw <-
function (n, stream = NULL) 
{
    if (is.null(stream)) 
        return(sample.int(n))
    old <- rs_q7_get_rng()
    on.exit(rs_q7_restore_rng(old), add = TRUE)
    RNGkind("L'Ecuyer-CMRG", "Inversion", "Rejection")
    assign(".Random.seed", stream, .GlobalEnv)
    sample.int(n)
}
