# Deterministic extension tests, not Monte Carlo experiments.
if (requireNamespace("glmnet", quietly = TRUE)) local({
    library(ridgeShift)
    close <- function(x,y,tol=1e-8) stopifnot(isTRUE(all.equal(unname(x),unname(y),tolerance=tol,check.attributes=FALSE)))
    reject <- function(expr) stopifnot(inherits(tryCatch(force(expr),error=function(e)e),"error"))
    pass <- function(label) cat("PASS:",label,"\n")
    X <- function(t) cbind(x1=sin(t/3),x2=cos(t/5),x3=sin(t/7)+cos(t/11),x4=(t%%9-4)/4)
    sx <- X(1:100); tx <- X(101:180); m <- nrow(tx); L <- c(0.005,0.05,0.2,1.5)
    yg <- 5+3*sx[,1]-1.5*sx[,2]+sin(1:100)/4
    tg <- 8+1.4*tx[,1]+1.7*tx[,3]+cos(101:180)/4
    yb <- as.numeric((1:100)%%7<3); tb <- as.numeric((101:180)%%5<2)
    truth <- list(intercept=8,beta=c(1.4,0,1.7,0),covariance=diag(4),mean=c(.2,0,-.1,0),error_variance=.1)
    check_kkt <- function(x,y,b,l,a,family) {
        e <- drop(b[1]+x%*%b[-1]); r <- if(family=="gaussian") e-y else stats::plogis(e)-y
        g <- drop(crossprod(x,r))/nrow(x)+l*(1-a)*b[-1]
        v <- ifelse(b[-1]==0,pmax(abs(g)-l*a,0),abs(g+l*a*sign(b[-1])))
        stopifnot(all(is.finite(c(v,r))),max(c(v,abs(mean(r))))<2e-5)
    }
    config <- rs_validation(audit="full")
    for (family in c("gaussian","binomial")) for (alpha in c(1,.5)) {
        sy <- if(family=="gaussian") yg else yb; ty <- if(family=="gaussian") tg else tb
        params <- if(family=="gaussian") truth else NULL
        set.seed(2001)
        f <- rs_update(sx,sy,tx,ty,allocation=.5,target_order=seq_len(m),lambda=L,
                       validation=config,family=family,alpha=alpha,target_parameters=params)
        stopifnot(identical(colnames(f$coefficients),LETTERS[1:5]),all(is.finite(f$coefficients)),
                  length(f$adaptation)==40L,length(f$validation)==40L,
                  !length(intersect(f$adaptation,f$validation)),f$regularization$alpha==alpha)
        ai <- f$adaptation; vi <- f$validation
        close(f$coefficients[-1,"A"],f$coefficients[-1,"B"],0)
        eB <- drop(f$coefficients[1,"B"]+tx[ai,,drop=FALSE]%*%f$coefficients[-1,"B"])
        scoreB <- if(family=="gaussian") mean(eB-ty[ai]) else mean(stats::plogis(eB)-ty[ai])
        stopifnot(abs(scoreB)<2e-6)
        for(id in c("A","C","D","E")) {
            xx <- switch(id,A=sx,C=sx,D=rbind(sx,tx[ai,,drop=FALSE]),E=tx[ai,,drop=FALSE])
            yy <- switch(id,A=sy,C=sy,D=c(sy,ty[ai]),E=ty[ai])
            check_kkt(xx,yy,f$coefficients[,id],f$selected_penalties[[id]],alpha,family)
        }
        eta <- cbind(1,tx[vi,,drop=FALSE])%*%f$coefficients
        losses <- if(family=="gaussian") (ty[vi]-eta)^2 else {
            pmax(eta,0)+log1p(exp(-abs(eta)))-ty[vi]*eta
        }
        close(losses,f$validation_losses)
        scores <- colMeans(losses); best <- LETTERS[2:5][which.min(scores[2:5])]
        d <- losses[,"A"]-losses[,best]
        stopifnot(f$decisions$F$selected==LETTERS[which.min(scores)],
                  f$decisions$G$selected==(if(mean(d)>stats::sd(d)/sqrt(length(d))) best else "A"))
        for(rule in c("F","G")) {
            e <- eta[,f$decisions[[rule]]$selected]; expected <- if(family=="binomial") stats::plogis(e) else e
            close(stats::predict(f,tx[vi,,drop=FALSE],rule=rule),expected)
        }
        if(family=="gaussian") {
            delta <- sweep(f$coefficients[-1,,drop=FALSE],1,truth$beta,"-")
            expected <- truth$error_variance+(f$coefficients[1,]-truth$intercept+drop(crossprod(truth$mean,delta)))^2+colSums(delta^2)
            close(rs_target_risk(f,truth)$candidate_risk,expected)
        } else stopifnot(rs_target_risk(f,truth)$status=="unsupported")
        report <- rs_report(f,display=FALSE,plots=FALSE); audit <- rs_audit(f)
        stopifnot(report$regularization$fit$regularization$alpha==alpha,
                  audit$regularization$fit$configuration$alpha==alpha,
                  all(c("alpha","solver","penalty_units","nonzero_slopes")%in%names(summary(f)$candidates)))
        stopifnot(is.list(rs_stability(f,rule=c("F","G"))))
        s <- rs_source_model(coefficients=f$coefficients[-1,"A"],intercept=f$coefficients[1,"A"],family=family,alpha=alpha)
        set.seed(2001)
        r <- rs_update(s,target_x=tx,target_y=ty,lambda=L,target_order=seq_len(m))
        available <- if(family=="gaussian") r$d2$eligibility$available else r$eligibility$available
        stopifnot(identical(unname(available),c(TRUE,TRUE,FALSE,FALSE,TRUE)))
        reject(rs_update(s,target_x=tx,target_y=ty,lambda=L,alpha=0)); reject(rs_maintain(s))
        raw <- rs_source_model(source_x=sx,source_y=sy,family=family,alpha=alpha)
        path <- rs_source_path(raw,L)
        s <- rs_source_model(coefficients=f$coefficients[-1,"A"],intercept=f$coefficients[1,"A"],
                 path=path,path_lambda=L,path_objective=f$regularization$objective,family=family,alpha=alpha)
        close(rs_source_path(s,L[c(2,1)]),path[,c(2,1),drop=FALSE])
        set.seed(2001)
        r <- rs_update(s,target_x=tx,target_y=ty,lambda=L,target_order=seq_len(m))
        available <- if(family=="gaussian") r$d2$eligibility$available else r$eligibility$available
        stopifnot(identical(unname(available),c(TRUE,TRUE,TRUE,FALSE,TRUE)))
        # Native external glmnet fit: its literal alpha and exact external lambda are retained.
        g <- if(alpha==1) glmnet::glmnet(sx,sy,family=family,alpha=1,lambda=L,standardize=FALSE) else
                         glmnet::glmnet(sx,sy,family=family,alpha=.5,lambda=L,standardize=FALSE)
        l <- g$lambda[2L]
        e <- rs_source_model(model=g,lambda=l,verification_data=tx,family=family,alpha=alpha)
        close(stats::predict(e,tx),as.numeric(stats::predict(g,newx=tx,s=l,type="response")))
        stopifnot(e$regularization$historical_penalty_units=="external_glmnet_lambda_not_canonical")
        set.seed(2001)
        profile <- rs_sensitivity(sx,sy,tx,ty,allocations=c(.5,.75),lambda=L,target_order=seq_len(m),family=family,alpha=alpha)
        stopifnot(length(profile$fits)==2L,all(vapply(profile$fits,function(z) z$regularization$alpha==alpha,logical(1L))))
        stopifnot(is.list(rs_stability(profile,rule=c("F","G"))))
        pass(paste(family,alpha,"KKT / candidate decisions / prediction / risk / imports / reporting / allocation"))
    }
    # Chronological plans and deliberate future label rejection.
    meta <- function(t,prefix) list(ids=paste0(prefix,t),time=t,label_available=t,predictor_available=t)
    specs <- function(initial,horizon) list(method="chronological",initial=initial,horizon=horizon,step=horizon)
    cfg <- rs_validation(source=specs(30,10),pooled=specs(40,20),target=specs(20,10),
        source_meta=meta(1:100,"S"),target_meta=meta(101:180,"T"),partition_mode="chronological",audit="full")
    for(family in c("gaussian","binomial")) {
        sy <- if(family=="gaussian") yg else yb; ty <- if(family=="gaussian") tg else tb
        f <- rs_update(sx,sy,tx,ty,lambda=L,target_order=seq_len(m),validation=cfg,family=family,alpha=.5)
        stopifnot(f$adaptation[40]==40L,f$validation[1]==41L)
        bad <- cfg; bad$target_meta$label_available[1] <- 1000
        reject(rs_update(sx,sy,tx,ty,lambda=L,target_order=seq_len(m),validation=bad,family=family,alpha=.5))
    }
    pass("Chronological fitting and unavailable-label rejection")
    single <- tb; single[1:40] <- 0
    f <- rs_update(sx,yb,tx,single,lambda=L,target_order=seq_len(m),family="binomial",alpha=1)
    stopifnot(!f$eligibility$available[2],!f$eligibility$available[5],f$eligibility$status[5]=="single_class")
    pass("Single-class rejection retained")
    f <- rs_update(sx,yb,tx,tb,lambda=L,target_order=seq_len(m),family="binomial",loss="brier",alpha=.5)
    close(f$validation_losses,(tb[f$validation]-f$validation_probability)^2)
    pass("Binary Brier tuning and assessment")
    backend <- getFromNamespace("rs_en_path","ridgeShift")
    f <- backend(sx[,1,drop=FALSE],rep(4,100),L,.5,"gaussian")
    stopifnot(all(f$valid),all(f$coefficients[1,]==4),all(f$coefficients[-1,]==0))
    f <- backend(sx[,1,drop=FALSE],yg,L,1,"gaussian"); stopifnot(all(f$valid))
    hd <- sapply(1:16,function(j) sin((1:10)*j/17)); colnames(hd) <- paste0("v",1:16)
    f <- backend(hd,seq_len(10)/3,L,.5,"gaussian"); stopifnot(all(f$valid))
    for(j in seq_along(L)) check_kkt(hd,seq_len(10)/3,f$coefficients[,j],L[j],.5,"gaussian")
    pass("One predictor / constant response / p greater than n")
    reject(rs_update(sx,yg,tx,tg,alpha=c(0,.5),lambda=L))
    for(family in c("gaussian","binomial")) {
        sy <- if(family=="gaussian") yg else yb; ty <- if(family=="gaussian") tg else tb
        set.seed(2001); a <- rs_update(sx,sy,tx,ty,family=family,lambda=L,target_order=seq_len(m))
        set.seed(2001); b <- rs_update(sx,sy,tx,ty,family=family,lambda=L,target_order=seq_len(m),alpha=0)
        stopifnot(identical(a,b))
    }
    # A data frame with this predictor name must not be treated as a tagged model.
    data_s <- as.data.frame(sx); data_t <- as.data.frame(tx)
    names(data_s)[1] <- names(data_t)[1] <- "regularization"
    set.seed(2001); f <- rs_update(data_s,yg,data_t,tg,lambda=L,target_order=seq_len(m))
    stopifnot(inherits(f,"ridge_shift"))
    pass("Explicit alpha zero equals omitted alpha and ordinary predictor names are preserved")
    cat("D6_FIXED_ALPHA_TESTS_COMPLETE\n")
})
