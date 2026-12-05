## ----data-fit-----------------------------------------------------------------
library(ridgeShift)
set.seed(2001)
sx <- cbind(x1 = sin((1:40)/5), x2 = cos((1:40)/7))
tx <- cbind(x1 = sin((1:40)/6), x2 = cos((1:40)/8))
sy <- 1 + sx[, 1] - 0.3 * sx[, 2] + sin(1:40)/5
ty <- 1.4 + 0.8 * tx[, 1] - 0.3 * tx[, 2] + cos(1:40)/5
penalties <- c(0.001, 0.01, 0.1, 1)
fit <- rs_update(sx, sy, tx, ty, allocation = 0.5,
                 lambda = penalties, target_order = 1:40)

## ----iid----------------------------------------------------------------------
iid_fit <- rs_update(sx, sy, tx, ty,
  lambda=penalties, target_order=1:40,
  uncertainty=rs_uncertainty('iid', experimental_G=TRUE))
iid_fit$q7$uncertainty$standard_errors
iid_fit$q7$uncertainty$experimental_G

## ----hac----------------------------------------------------------------------
sm <- list(ids = paste0('S', 1:40),
           time = 2*(1:40),
           predictor_available = 2*(1:40),
           label_available = 2*(1:40)+1)
tm <- list(ids = paste0('T', 1:40),
           time = 2*(41:80),
           predictor_available = 2*(41:80),
           label_available = 2*(41:80)+1)
cfg <- rs_validation(
  source = list(method='chronological', initial=20L, horizon=5L),
  pooled = list(method='chronological', initial=30L, horizon=5L),
  target = list(method='chronological', initial=10L, horizon=4L),
  source_meta=sm, target_meta=tm,
  partition_mode='chronological', audit='full')
temporal_fit <- rs_update(sx, sy, tx, ty,
  target_order=1:40, lambda=penalties, validation=cfg)
temporal_fit$decisions
hac_fit <- rs_update(sx, sy, tx, ty,
  lambda=penalties, target_order=1:40, validation=cfg,
  uncertainty=rs_uncertainty('hac', lag=2L,
                             experimental_G=TRUE))
hac_fit$q7$uncertainty$covariance

## ----cluster------------------------------------------------------------------
cfg_group <- rs_validation(
  source=list(method='grouped', k=4L),
  pooled=list(method='grouped', k=4L),
  target=list(method='grouped', k=4L),
  source_meta=list(ids=paste0('S', 1:40),
    groups=rep(paste0('SG', 1:8), each=5)),
  target_meta=list(ids=paste0('T', 1:40),
    groups=rep(paste0('TG', 1:8), each=5)),
  partition_mode='grouped', audit='full')
group_fit <- rs_update(sx, sy, tx, ty,
  target_order=1:40, lambda=penalties, validation=cfg_group)
group_fit$decisions
cluster_fit <- rs_update(sx, sy, tx, ty,
  lambda=penalties, target_order=1:40, validation=cfg_group,
  uncertainty=rs_uncertainty('cluster', experimental_G=TRUE))
cluster_fit$q7$uncertainty$standard_errors
cluster_fit$q7$uncertainty$limitations

