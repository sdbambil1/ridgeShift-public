# ridgeShift 0.3.0 synthetic example generator.
# Distributed under the package MIT license.
# Source this file and explicitly call
# generate_example_data(directory).

generate_example_data <-
function (directory) 
{
    stopifnot(dir.exists(directory))
    old_kind <- RNGkind()
    had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    old_seed <- if (had_seed) {
        get(".Random.seed", envir = .GlobalEnv)
    }
    else NULL
    on.exit({
        do.call(RNGkind, as.list(old_kind))
        if (had_seed) {
            assign(".Random.seed", old_seed, envir = .GlobalEnv)
        } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
            rm(".Random.seed", envir = .GlobalEnv)
        }
    }, add = TRUE)
    RNGkind("L'Ecuyer-CMRG", "Inversion", "Rejection")
    set.seed(2001L)
    make_domain <- function(n, intercept) {
        x1 <- stats::rnorm(n)
        x2 <- stats::rnorm(n)
        error <- stats::rnorm(n, mean = 0, sd = 0.5)
        data.frame(x1 = x1, x2 = x2, y = intercept + x1 - 0.5 * x2 + error)
    }
    source <- make_domain(60L, 1)
    target <- make_domain(40L, 1.3)
    utils::write.csv(source, file.path(directory, "source-example.csv"), row.names = FALSE)
    utils::write.csv(target, file.path(directory, "target-example.csv"), row.names = FALSE)
    invisible(NULL)
}
