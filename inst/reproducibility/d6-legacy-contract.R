# Source in a fresh R process with a chosen ridgeShift installation.
# Returns statistical results, not version, timing or environment metadata.
d6_legacy_contract <- function() {
    X <- function(t) cbind(x1=sin(t/3),x2=cos(t/5),x3=sin(t/7)+cos(t/11),x4=(t%%9-4)/4)
    sx <- X(1:100); tx <- X(101:180); L <- c(.01,.1,.5,1); m <- nrow(tx)
    pack <- function(f) f[c("allocation","adaptation","validation","coefficients","selected_penalties","validation_losses","decisions","risk")]
    result <- list()
    for(family in c("gaussian","binomial")) {
        sy <- if(family=="gaussian") 2+sx[,1]-sx[,2]+sin(1:100)/3 else as.numeric((1:100)%%7<3)
        ty <- if(family=="gaussian") 3+tx[,1]+tx[,3]+cos(101:180)/3 else as.numeric((101:180)%%5<2)
        set.seed(2001)
        f <- ridgeShift::rs_update(sx,sy,tx,ty,lambda=L,target_order=seq_len(m),family=family,validation=ridgeShift::rs_validation(audit="full"))
        source <- ridgeShift::rs_source_model(coefficients=f$coefficients[-1,"A"],intercept=f$coefficients[1,"A"],family=family)
        set.seed(2001)
        e <- ridgeShift::rs_update(source,target_x=tx,target_y=ty,lambda=L,target_order=seq_len(m))
        set.seed(2001)
        p <- ridgeShift::rs_sensitivity(sx,sy,tx,ty,allocations=c(.5,.75),lambda=L,target_order=seq_len(m),family=family)
        result[[family]] <- list(raw=pack(f),external=pack(e),profile=lapply(p$fits,pack),
            predictions=stats::predict(f,tx,rule="F"))
    }
    result
}
