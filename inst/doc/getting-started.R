## ----basic-fit----------------------------------------------------------------
library(ridgeShift)
set.seed(2001)
sx <- cbind(x1 = sin((1:40)/5), x2 = cos((1:40)/7))
tx <- cbind(x1 = sin((1:40)/6), x2 = cos((1:40)/8))
sy <- 1 + sx[, 1] - 0.3 * sx[, 2] + sin(1:40)/5
ty <- 1.4 + 0.8 * tx[, 1] - 0.3 * tx[, 2] + cos(1:40)/5
penalties <- c(0.001, 0.01, 0.1, 1)
fit <- rs_update(sx, sy, tx, ty, allocation = 0.5,
                 lambda = penalties, target_order = 1:40)

## ----candidate-results--------------------------------------------------------
summary(fit)
fit$selected_penalties
predict(fit, tx[1:3, , drop = FALSE], rule = 'G')

## ----allocation---------------------------------------------------------------
profile <- rs_sensitivity(sx, sy, tx, ty,
                          allocations = c(0.5, 0.75),
                          target_order = 1:40,
                          lambda = penalties)
profile$decisions
profile$candidates

## ----report-audit-------------------------------------------------------------
tables <- rs_report(fit = fit, profile = profile,
                    display = FALSE, plots = FALSE)
record <- rs_audit(fit = fit, profile = profile, seed = 2001)
names(tables)
names(record)

