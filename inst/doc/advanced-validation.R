## ----data---------------------------------------------------------------------
library(ridgeShift)
set.seed(2001)
sx <- cbind(x1 = sin((1:40)/5), x2 = cos((1:40)/7))
tx <- cbind(x1 = sin((1:40)/6), x2 = cos((1:40)/8))
sy <- 1 + sx[, 1] - 0.3 * sx[, 2] + sin(1:40)/5
ty <- 1.4 + 0.8 * tx[, 1] - 0.3 * tx[, 2] + cos(1:40)/5
penalties <- c(0.001, 0.01, 0.1, 1)

## ----explicit-----------------------------------------------------------------
cfg_explicit <- rs_validation(
  source=list(fold_id=rep(1:4, length.out=40)),
  pooled=list(fold_id=rep(1:4, length.out=60)),
  target=list(fold_id=rep(1:4, length.out=20)),
  audit='full')
explicit_fit <- rs_update(sx, sy, tx, ty,
  target_order=1:40, lambda=penalties,
  validation=cfg_explicit)
explicit_fit$decisions

## ----chronological------------------------------------------------------------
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

## ----grouped------------------------------------------------------------------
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

## ----registry-----------------------------------------------------------------
reg <- rs_allocation_registry(c(0.5, 0.75), seed=2001)
cfg_registry <- rs_validation(
  randomization='registry', registry=reg, audit='full')
p <- rs_sensitivity(sx, sy, tx, ty,
  allocations=c(0.5, 0.75), target_order=1:40,
  lambda=penalties, validation=cfg_registry)
p$decisions

