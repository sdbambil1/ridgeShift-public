check_cv <-
function (cv_penalty) 
{
    previous_kind <- RNGkind()
    previous_seed <- get0(".Random.seed", envir = .GlobalEnv, 
        inherits = FALSE)
    on.exit({
        do.call(RNGkind, as.list(previous_kind))
        if (!is.null(previous_seed)) {
            assign(".Random.seed", previous_seed, envir = .GlobalEnv)
        } else if (exists(".Random.seed", envir = .GlobalEnv, 
            inherits = FALSE)) {
            rm(".Random.seed", envir = .GlobalEnv)
        }
    })
    x <- cbind(c(-2, -1, 0, 1, 2, 3, 5), c(1, 0, 2, -1, 3, 1, 
        4))
    y <- c(-3, 2, 0, 4, 1, 8, -2)
    lambda <- c(0.001, 0.05, 0.5, 5)
    n <- nrow(x)
    set.seed(2001L, kind = "L'Ecuyer-CMRG", normal.kind = "Inversion", 
        sample.kind = "Rejection")
    seed <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    fold_id <- integer(n)
    fold_id[sample.int(n)] <- rep(seq_len(5L), length.out = n)
    losses <- matrix(NA_real_, nrow = n, ncol = length(lambda))
    for (fold in seq_len(5L)) {
        held_out <- fold_id == fold
        train_x <- x[!held_out, , drop = FALSE]
        train_y <- y[!held_out]
        x_mean <- colMeans(train_x)
        y_mean <- mean(train_y)
        centered_x <- sweep(train_x, 2L, x_mean, "-")
        for (j in seq_along(lambda)) {
            beta <- solve(crossprod(centered_x) + nrow(train_x) * 
                lambda[j] * diag(ncol(x)), crossprod(centered_x, 
                train_y - y_mean))
            intercept <- y_mean - drop(crossprod(x_mean, beta))
            predicted <- intercept + drop(x[held_out, , drop = FALSE] %*% 
                beta)
            losses[held_out, j] <- (y[held_out] - predicted)^2
        }
    }
    expected_mse <- colMeans(losses)
    equal_fold_mse <- rowMeans(vapply(seq_len(5L), function(fold) colMeans(losses[fold_id == 
        fold, , drop = FALSE]), numeric(length(lambda))))
    assign(".Random.seed", seed, envir = .GlobalEnv)
    actual <- cv_penalty(x, y, lambda)
    stopifnot(length(unique(as.integer(table(fold_id)))) > 1L, 
        max(abs(expected_mse - equal_fold_mse)) > 1e-06, identical(actual$fold_id, 
            fold_id), isTRUE(all.equal(unname(actual$mse), expected_mse, 
            tolerance = 1e-10)), identical(actual$index, which.min(expected_mse)))
}

check_cv(getFromNamespace("rs_cv_penalty", "ridgeShift"))
