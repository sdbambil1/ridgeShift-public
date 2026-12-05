# Fixed-alpha regularization. Native ridge estimators are not replaced.
rs_en_legacy_source <- rs_source_model
rs_en_legacy_path <- rs_source_path
rs_en_legacy_update <- rs_update
rs_en_legacy_sensitivity <- rs_sensitivity
rs_en_legacy_report <- rs_report
rs_en_legacy_audit <- rs_audit
rs_en_legacy_summary_g <- summary.ridge_d2_fit
rs_en_legacy_summary_b <- summary.ridge_logistic_fit

rs_en_alpha <- function(alpha) {
    stopifnot(is.numeric(alpha), is.null(dim(alpha)), length(alpha) == 1L,
              is.finite(alpha), alpha >= 0, alpha <= 1)
    as.numeric(alpha)
}
rs_en_active <- function(x) {
    if (!is.list(x) || !inherits(x,c("ridge_source_model","ridge_shift","ridge_sensitivity",
        "ridge_logistic_fit","ridge_logistic_profile"))) return(FALSE)
    r <- x[["regularization",exact=TRUE]]
    is.list(r) && isTRUE(r$alpha > 0)
}
rs_en_resolve <- function(x, alpha, omitted) {
    alpha <- rs_en_alpha(alpha)
    if (rs_en_active(x)) {
        a <- x$regularization$alpha
        if (!omitted && alpha != a) stop("Source and requested alpha differ.")
        return(a)
    }
    if (alpha > 0 && inherits(x, "ridge_source_model"))
        stop("Construct the source representation with the requested positive alpha.")
    alpha
}
rs_en_objective <- function(family, alpha) {
    if (alpha == 0) return(if (family == "binomial") rs_d5_objective_name() else rs_d2_objective())
    if (family == "gaussian") "ridgeShift_mean_half_mse_elastic_net_unpenalized_intercept" else
        "ridgeShift_mean_bernoulli_nll_elastic_net_unpenalized_intercept"
}
rs_en_config <- function(family, alpha, historical_alpha = NA_real_,
                         historical_solver = "external_or_unspecified", historical_units = "unknown") {
    list(alpha = alpha, family = family, objective = rs_en_objective(family, alpha),
         backend = "glmnet (exact constant-case solutions where applicable)",
         glmnet_version = as.character(utils::packageVersion("glmnet")),
         standardize = FALSE, intercept_penalized = FALSE,
         historical_alpha = historical_alpha, historical_solver = historical_solver,
         historical_penalty_units = historical_units)
}

# KKT in ORIGINAL design and response units, independent of solver stopping rule.
rs_en_certificate <- function(x, y, b, lambda, alpha, family) {
    eta <- drop(b[1L] + x %*% b[-1L]); beta <- b[-1L]
    r <- if (family == "gaussian") eta - y else ifelse(y == 1, -stats::plogis(-eta), stats::plogis(eta))
    smooth <- if (family == "gaussian") mean(r^2)/2 else mean(rs_d5_losses(y, eta))
    g <- drop(crossprod(x, r))/nrow(x)
    l2 <- lambda*(1-alpha)*beta; l1 <- lambda*alpha
    h <- g + l2
    station <- ifelse(beta == 0, pmax(abs(h)-l1, 0), abs(h+l1*sign(beta)))
    scale <- pmax(1, colMeans(abs(x)*abs(r)), abs(g), abs(l2), l1)
    residual <- max(abs(mean(r))/max(1, mean(abs(r))), station/scale)
    objective <- smooth + lambda*(alpha*sum(abs(beta))+(1-alpha)*sum(beta^2)/2)
    list(ok = all(is.finite(c(eta, objective, residual, scale))) && residual <= 2e-6,
         objective = objective, absolute_kkt = max(abs(mean(r)), station), scaled_kkt = residual)
}

rs_en_path <- function(x, y, lambda, alpha, family) {
    stopifnot(alpha > 0, requireNamespace("glmnet", quietly = TRUE))
    x <- rs_d2_matrix(x); rs_d2_lambda(lambda); rs_d2_vector(y, nrow(x), "fitting response")
    if (family == "binomial") y <- rs_d5_binary(y, nrow(x))
    p <- ncol(x); nm <- c("(Intercept)", colnames(x))
    if (is.null(colnames(x))) nm <- c("(Intercept)", paste0("x", seq_len(p)))
    bad <- function(reason, status = "numerical_failure", info = NULL) {
        list(status = status, reason = reason, converged = FALSE, beta = stats::setNames(rep(NA_real_, p+1L), nm),
             objective = NA_real_, gradient_max = NA_real_, scaled_gradient_max = NA_real_,
             iterations = NA_integer_, trace = numeric(), regularization = info)
    }
    pack <- function(fits) {
        b <- vapply(fits, function(f) f$beta, numeric(p+1L)); rownames(b) <- nm
        list(coefficients = b, fits = fits, valid = vapply(fits, function(f) isTRUE(f$converged), logical(1L)))
    }
    if (family == "binomial" && !rs_d5_both(y))
        return(pack(lapply(lambda, function(l) bad("No finite unpenalized intercept for a single-class sample.", "single_class"))))
    certify <- function(b, j, info) {
        b <- stats::setNames(as.numeric(b), nm)
        k <- rs_en_certificate(x, y, b, lambda[j], alpha, family)
        if (!isTRUE(k$ok)) return(bad("Original-unit KKT certificate failed.", "kkt_failure", c(info, list(certificate = k))))
        list(status = "converged", reason = "", converged = TRUE, beta = b,
             objective = k$objective, gradient_max = k$absolute_kkt,
             scaled_gradient_max = k$scaled_kkt, iterations = NA_integer_, trace = numeric(),
             regularization = c(info, list(certificate = k)))
    }
    # Both cases have a known exact solution for positive penalties.
    if ((family == "gaussian" && all(y == y[1L])) ||
        all(vapply(seq_len(p), function(j) all(x[,j] == x[1L,j]), logical(1L)))) {
        a <- if (family == "gaussian") mean(y) else stats::qlogis(mean(y))
        return(pack(lapply(seq_along(lambda), function(j) certify(c(a, rep(0,p)),j,
                    list(backend = "exact_constant_case", alpha = alpha, lambda = lambda[j])))))
    }
    center <- 0; sy <- 1; yy <- y; aa <- alpha; ll <- lambda
    if (family == "gaussian") {
        center <- mean(y); sy <- sqrt(mean((y-center)^2))
        if (!is.finite(sy) || sy <= 0) return(pack(lapply(lambda, function(l) bad("Unsupported Gaussian response scale."))))
        yy <- (y-center)/sy; factor <- (1-alpha)+alpha/sy
        aa <- (alpha/sy)/factor; ll <- lambda*factor
    }
    if (any(!is.finite(c(aa,ll,yy))) || aa <= 0 || aa > 1 ||
        (alpha < 1 && aa == 1) || any(ll <= 0) || anyDuplicated(ll))
        return(pack(lapply(lambda, function(l) bad("Penalty normalization is not representable."))))
    xx <- x
    if (p == 1L) xx <- cbind(x, 0) # glmnet requires >= 2 columns; dummy is uninformative.
    colnames(xx) <- paste0("v", seq_len(ncol(xx)))
    args <- list(x = xx, y = yy, family = family, alpha = aa,
                 lambda = sort(ll, decreasing = TRUE), standardize = FALSE, intercept = TRUE)
    if ("control" %in% names(formals(glmnet::glmnet))) args$control <- list(thresh = 1e-14, maxit = 1000000L)
    else { args$thresh <- 1e-14; args$maxit <- 1000000L }
    warns <- character()
    fit <- tryCatch(withCallingHandlers(do.call(glmnet::glmnet,args), warning = function(w) {
        warns <<- c(warns, conditionMessage(w)); invokeRestart("muffleWarning")
    }), error = function(e) e)
    if (inherits(fit,"error")) return(pack(lapply(lambda,function(l) bad(conditionMessage(fit), info=list(warnings=warns)))))
    if (family == "binomial" && !identical(as.character(fit$classnames),c("0","1")))
        return(pack(lapply(lambda,function(l) bad("Unexpected glmnet event coding."))))
    B <- rbind(as.numeric(fit$a0), as.matrix(fit$beta))
    fits <- lapply(seq_along(lambda), function(j) {
        k <- which(abs(fit$lambda-ll[j]) <= 64*.Machine$double.eps*pmax(abs(fit$lambda),abs(ll[j]),.Machine$double.xmin))
        info <- list(backend="glmnet", alpha=alpha, lambda=lambda[j], alpha_backend=aa, lambda_backend=ll[j],
                     response_center=center, response_scale=sy, warnings=warns, jerr=fit$jerr,
                     returned_penalties=fit$lambda)
        if (length(k)!=1L || (length(fit$jerr)==1L && fit$jerr>0)) return(bad("Requested exact penalty not fitted successfully.", "path_unavailable",info))
        b <- B[seq_len(p+1L),k]*sy; b[1L] <- b[1L]+center
        certify(b,j,info)
    })
    pack(fits)
}
rs_en_gaussian_path <- function(x,y,lambda,alpha=0) {
    if (alpha==0) return(rs_ridge_path(x,y,lambda))
    z <- rs_en_path(x,y,lambda,alpha,"gaussian")
    if (!all(z$valid)) stop("Gaussian path unavailable: ",paste(unique(vapply(z$fits[!z$valid],function(f) f$reason,"")),collapse="; "))
    b <- z$coefficients
    attr(b,"regularization_path") <- lapply(z$fits,function(f) f[c("status","reason","objective","scaled_gradient_max","regularization")])
    b
}
rs_en_binary_fit <- function(x,y,lambda,alpha=0) {
    if (alpha==0) return(rs_d5_fit(x,y,lambda))
    rs_en_path(x,y,lambda,alpha,"binomial")$fits[[1L]]
}
rs_en_gaussian_tune <- function(x,y,lambda,plan,audit,alpha) {
    contract <- rs_q7_q4$validate_plan(plan)
    stopifnot(nrow(x)==plan$n,length(y)==plan$n)
    scores <- numeric(length(lambda)); valid <- rep(TRUE,length(lambda)); n <- 0L
    records <- lapply(plan$splits,function(s) {
        f <- rs_en_path(x[s$train,,drop=FALSE],y[s$train],lambda,alpha,"gaussian")
        pred <- cbind(1,x[s$assess,,drop=FALSE]) %*% f$coefficients
        losses <- (y[s$assess]-pred)^2
        good <- f$valid & apply(losses,2L,function(z) all(is.finite(z)))
        valid <<- valid & good; scores[good] <<- scores[good]+colSums(losses[,good,drop=FALSE]); n <<- n+length(s$assess)
        list(train_ids=plan$ids[s$train],assessment_ids=plan$ids[s$assess],valid=good,
             diagnostics=lapply(f$fits,function(z) z[c("status","reason","objective","scaled_gradient_max","regularization")]),
             losses=if(audit=="full") losses else NULL)
    })
    stopifnot(n==contract$assessed_occurrences)
    scores <- scores/n; scores[!valid] <- NA_real_
    if(!any(valid)) stop("Every Gaussian penalty failed a required tuning fold.")
    list(index=which.min(scores),mse=scores,fold_id=plan$fold_id,valid_penalties=valid,
         records=records,assessed_occurrences=n,aggregation="assessment-occurrence weighted MSE")
}

rs_source_model <- function(model=NULL,coefficients=NULL,intercept=0,predictors=NULL,
    center=NULL,scale=NULL,source_x=NULL,source_y=NULL,predictions=NULL,path=NULL,
    path_lambda=NULL,path_objective=NULL,sufficient=NULL,lambda=NULL,verification_data=NULL,
    provenance="User-supplied source model",family=c("gaussian","binomial"),
    prediction_type=c("link","response"),alpha=0) {
    if(missing(family)) family <- if(inherits(model,c("glm","lognet"))) "binomial" else "gaussian"
    family <- rs_d5_family(family); alpha <- rs_en_alpha(alpha)
    if(alpha==0) return(rs_en_legacy_source(model,coefficients,intercept,predictors,center,scale,
        source_x,source_y,predictions,path,path_lambda,path_objective,sufficient,lambda,verification_data,
        provenance,family,prediction_type))
    stopifnot(requireNamespace("glmnet",quietly=TRUE),is.null(sufficient))
    if(!is.null(lambda)) stopifnot(is.numeric(lambda),length(lambda)==1L,is.finite(lambda),lambda>0)
    historical_alpha <- NA_real_; historical_solver <- "external_or_unspecified"; historical_units <- "unknown"
    external <- inherits(model,"glmnet")
    if(external) {
        stopifnot(is.null(coefficients),is.null(predictions),is.null(center),is.null(scale),
            (is.null(model$jerr)||identical(as.numeric(model$jerr),0)),
            is.numeric(model$call$alpha),length(model$call$alpha)==1L,model$call$alpha==alpha,
            identical(model$call$standardize,FALSE),!isTRUE(model$offset),
            all(vapply(c("weights","offset","penalty.factor","exclude","lower.limits","upper.limits"),
                       function(k) is.null(model$call[[k]]),logical(1L))),
            is.null(model$call$intercept)||identical(model$call$intercept,TRUE),
            length(lambda)==1L,is.numeric(lambda),is.finite(lambda),lambda>0,lambda %in% model$lambda,
            !is.null(verification_data))
        stopifnot(if(family=="gaussian") inherits(model,"elnet") else
                    inherits(model,"lognet") && identical(as.character(model$classnames),c("0","1")))
        k <- match(lambda,model$lambda)
        b <- c("(Intercept)"=unname(model$a0[k]),stats::setNames(as.numeric(model$beta[,k]),rownames(model$beta)))
        if(!is.null(predictors)) stopifnot(identical(predictors,names(b)[-1L]))
        vx <- rs_d2_matrix(verification_data,names(b)[-1L])
        expected <- as.numeric(stats::predict(model,newx=vx,s=lambda,type="link"))
        stopifnot(length(expected)>0L,rs_d2_near(expected,rs_d2_linear(vx,b)))
        coefficients <- b[-1L]; intercept <- b[1L]; predictors <- names(coefficients)
        model <- NULL; verification_data <- NULL
        historical_alpha <- alpha; historical_solver <- "external_glmnet"; historical_units <- "external_glmnet_lambda_not_canonical"
    } else if(!is.null(model)) {
        if(!inherits(model,"lm")) stop("Unsupported source model.")
        historical_solver <- "external_unpenalized_model"
    } else if(is.null(coefficients)&&is.null(predictions)) {
        historical_alpha <- alpha; historical_solver <- "glmnet_backend"; historical_units <- "canonical"
    }
    if(!is.null(path)) stopifnot(is.null(center),is.null(scale))
    z <- rs_en_legacy_source(model,coefficients,intercept,predictors,center,scale,
        source_x,source_y,predictions,NULL,NULL,NULL,NULL,lambda,verification_data,provenance,family,prediction_type)
    z$regularization <- rs_en_config(family,alpha,historical_alpha,historical_solver,historical_units)
    if(external) { z$representation <- "coefficients"; z$verification <- "external_glmnet_predictions_verified";
        z$fitting$objective <- "external_glmnet_objective_not_asserted_equivalent"; z$fitting$selected_lambda <- lambda
        if(family=="gaussian") z$information$original_fitting_objective <- z$fitting$objective }
    if(z$representation=="raw_data") z$fitting$objective <- rs_en_objective(family,alpha)
    z$fitting$regularization <- z$regularization
    if(!is.null(lambda)&&family=="binomial"&&!external) z$fitting$selected_lambda <- lambda
    if(!is.null(path)) {
        rs_d2_lambda(path_lambda)
        stopifnot(!is.null(z$beta),is.matrix(path),is.numeric(path),all(is.finite(path)),
            identical(rownames(path),names(z$beta)),ncol(path)==length(path_lambda),
            identical(path_objective,rs_en_objective(family,alpha)))
        if(!is.null(z$data)) for(j in seq_along(path_lambda))
            stopifnot(isTRUE(rs_en_certificate(z$data$x,z$data$y,path[,j],path_lambda[j],alpha,family)$ok))
        z$path <- path; z$path_lambda <- path_lambda; z$path_objective <- path_objective
        z$capabilities["retune"] <- TRUE
        if(family=="gaussian") z$information$source_path <- if(is.null(z$data)) "externally_declared" else "KKT_verified"
    } else stopifnot(is.null(path_lambda),is.null(path_objective))
    z
}
rs_source_path <- function(object,lambda,adaptation_x=NULL,adaptation_y=NULL,alpha=0) {
    a <- rs_en_resolve(object,alpha,missing(alpha))
    if(a==0) return(rs_en_legacy_path(object,lambda,adaptation_x,adaptation_y))
    rs_d2_lambda(lambda); stopifnot(!xor(is.null(adaptation_x),is.null(adaptation_y)))
    if(!is.null(object$data)) {
        x <- object$data$x; y <- object$data$y
        if(!is.null(adaptation_x)) {
            ax <- rs_d2_design(object,adaptation_x); rs_d2_vector(adaptation_y,nrow(ax),"adaptation response")
            x <- rbind(x,ax); y <- c(y,adaptation_y)
        }
        f <- rs_en_path(x,y,lambda,a,object$family)
        stopifnot(all(f$valid)); b <- f$coefficients
        attr(b,"regularization_path") <- lapply(f$fits,function(z) z[c("status","reason","objective","scaled_gradient_max","regularization")])
        return(b)
    }
    if(is.null(adaptation_x)&&!is.null(object$path)) {
        j <- match(lambda,object$path_lambda); stopifnot(!anyNA(j)); return(object$path[,j,drop=FALSE])
    }
    stop("Required compatible source path or individual source rows unavailable.")
}

rs_en_tag <- function(fit,source,alpha) {
    cfg <- source$regularization; family <- cfg$family
    fit$regularization <- cfg
    available <- if(family=="binomial") fit$eligibility$available else fit$d2$eligibility$available
    tab <- data.frame(candidate=LETTERS[1:5], alpha=c(rep(cfg$historical_alpha,2L),rep(alpha,3L)),
         solver=c(rep(cfg$historical_solver,2L),if(is.null(source$data)) "declared_source_path" else "glmnet_backend",rep("glmnet_backend",2L)),
         penalty_units=c(rep(cfg$historical_penalty_units,2L),rep("canonical",3L)),
         nonzero_slopes=apply(fit$coefficients[-1L,,drop=FALSE],2L,function(b) if(all(is.finite(b))) sum(b!=0) else NA_integer_),
         stringsAsFactors=FALSE,row.names=NULL)
    if(any(!available)) tab[!available,c("alpha","solver","penalty_units","nonzero_slopes")] <- NA
    fit$candidate_regularization <- tab
    if(family=="binomial") {
        fit$objective <- cfg$objective
        for(j in which(available)) {
            id <- LETTERS[j]; m <- fit$candidate_models[[id]]
            m$regularization <- if(j<=2L) cfg else rs_en_config(family,alpha,alpha,
                if(j==3L && is.null(source$data)) "declared_source_path" else "glmnet_backend","canonical")
            if(j==3L && is.null(source$data)) m$verification <- "selected_declared_source_path"
            if(j<=2L && cfg$historical_solver=="external_glmnet") fit$eligibility$penalty_origin[j] <- "inherited_external_glmnet"
            m$fitting$regularization <- m$regularization
            fit$candidate_models[[id]] <- m
        }
    }
    fit
}

rs_en_profile <- function(fits, order, cfg) {
    decisions <- do.call(rbind,lapply(fits,function(f) {
        row <- data.frame(allocation=f$allocation,adaptation_n=length(f$adaptation),validation_n=length(f$validation),
                          rule=c("F","G"),selected=unname(vapply(f$decisions,function(d)d$selected,"")))
        if(!is.null(f$risk)) {
            row$selected_risk <- unname(f$risk$selected_risk); row$oracle_risk <- f$risk$oracle_risk
            row$selection_regret <- unname(f$risk$selection_regret)
            row$risk_difference_vs_retention <- unname(f$risk$risk_difference_vs_retention)
            row$oracle_scope <- paste(f$risk$oracle_scope,collapse=",")
        }
        row
    }))
    candidates <- do.call(rbind,lapply(fits,function(f) {
        q <- summary(f)$candidates; q$allocation <- f$allocation
        if(!is.null(f$risk)) q$target_risk <- q$population_risk
        q
    }))
    structure(list(target_order=order,decisions=decisions,candidates=candidates,fits=fits,
                   regularization=fits[[1L]]$regularization,
                   d2=list(schema=1L,source=fits[[1L]]$d2$source,source_path_reused=TRUE,
                           validation_configuration=cfg)),class=c("ridge_d2_profile","ridge_sensitivity"))
}
rs_en_gaussian_raw <- function(sx,sy,tx,ty,allocations,target_order,lambda,target_parameters,cfg,uncertainty,alpha,profile) {
    # Use the already validated Q7 planner; do not create replacement folds.
    args <- list(source_x=sx,source_y=sy,target_x=tx,target_y=ty,target_order=target_order,lambda=lambda)
    stopifnot(!is.null(colnames(sx)),!is.null(colnames(tx)))
    p <- rs_q7_prepare(args,cfg,allocations)
    if(cfg$partition_mode!="ordinary") {
        plans <- c(list(p$source$configuration),unlist(lapply(p$entries,function(z) list(z$pooled$configuration,z$target$configuration)),recursive=FALSE))
        stopifnot(all(vapply(plans,function(z) identical(z$restriction,cfg$partition_mode),logical(1L))))
    }
    S <- p$source$x; y <- p$source$y
    tune <- rs_en_gaussian_tune(S,y,lambda,p$source$configuration$plan,cfg$audit,alpha)
    full <- rs_en_path(S,y,lambda,alpha,"gaussian")
    selected <- full$fits[[tune$index]]
    if(!selected$converged) selected <- rs_en_path(S,y,lambda[tune$index],alpha,"gaussian")$fits[[1L]]
    if(!selected$converged) stop("Selected historical Gaussian fit failed: ",selected$reason)
    b <- selected$beta
    path <- if(all(full$valid)) full$coefficients else NULL
    path_failure <- if(is.null(path)) "At least one required historical path penalty failed certification." else NULL
    tune$final_fit <- selected
    tune$source_path_diagnostics <- lapply(full$fits,function(f) f[c("status","reason","objective","scaled_gradient_max","regularization")])
    source <- rs_source_model(coefficients=b[-1L],intercept=unname(b[1L]),source_x=S,source_y=y,
        lambda=lambda[tune$index],alpha=alpha,provenance="Internally tuned historical regularized model")
    source$regularization <- rs_en_config("gaussian",alpha,alpha,"glmnet_backend","canonical")
    source$fitting$objective <- source$regularization$objective
    source$fitting$regularization <- source$regularization
    source$information$original_fitting_objective <- source$regularization$objective
    source$verification <- "KKT_verified_internal_source_fit"
    prepared <- list(x=p$args$target_x,y=p$args$target_y,retained=rs_d2_linear(p$args$target_x,b),
                     metadata=p$target_meta,configuration=cfg)
    fits <- lapply(p$entries,function(z) {
        entry <- list(allocation=z$allocation,adaptation=z$adaptation,validation=z$validation,outer=z$outer,
                      pooled_plan=z$pooled$configuration,target_plan=z$target$configuration)
        f <- rs_d2_fit(source,prepared,entry,lambda,path,path_failure,target_parameters,uncertainty,alpha)
        f$tuning$source <- tune; f$d2$source_plan <- p$source$configuration
        f$d2$validation_configuration <- cfg
        rs_en_tag(f,source,alpha)
    })
    if(profile) rs_en_profile(fits,p$args$target_order,cfg) else fits[[1L]]
}
rs_en_run <- function(source_x,source_y,target_x,target_y,allocations,target_order,lambda,
                      target_parameters,validation,uncertainty,family,loss,alpha,profile) {
    stopifnot(requireNamespace("glmnet",quietly=TRUE)); rs_d2_lambda(lambda); stopifnot(length(lambda)>=2L)
    stopifnot(is.numeric(allocations),length(allocations)>0L,!anyDuplicated(allocations),
              all(is.finite(allocations)),all(allocations>0 & allocations<1))
    if(!profile) stopifnot(length(allocations)==1L)
    initial <- rs_q7_get_rng(); success <- FALSE
    on.exit(if(!success) rs_q7_restore_rng(initial),add=TRUE)
    cfg <- if(is.null(validation)) rs_validation() else validation
    stopifnot(inherits(cfg,"ridgeShift_validation"))
    source <- if(inherits(source_x,"ridge_source_model")) {
        stopifnot(is.null(source_y),identical(source_x$family,family)); source_x
    } else NULL
    if(family=="gaussian") {
        if(is.null(source)||source$representation=="raw_data") {
            sx <- if(is.null(source)) source_x else source$data$x
            sy <- if(is.null(source)) source_y else source$data$y
            ans <- rs_en_gaussian_raw(sx,sy,target_x,target_y,allocations,target_order,lambda,target_parameters,cfg,uncertainty,alpha,profile)
        } else {
            ans <- rs_d2_run(source,target_x,target_y,allocations,target_order,lambda,target_parameters,cfg,uncertainty,profile,alpha)
            if(profile) ans <- rs_en_profile(lapply(ans$fits,rs_en_tag,source=source,alpha=alpha),ans$target_order,cfg)
            else ans <- rs_en_tag(ans,source,alpha)
        }
    } else {
        stopifnot(is.null(target_parameters))
        if(is.null(source)) source <- rs_source_model(source_x=source_x,source_y=source_y,family="binomial",alpha=alpha)
        cached_key <- cached_raw <- NULL
        source_cache <- function(object, lambda, plan, loss, alpha) {
            key <- list(object,lambda,plan,loss,alpha)
            if(!identical(key,cached_key)) {
                cached_raw <<- rs_d5_raw_fit(object,lambda,plan,loss,alpha)
                cached_key <<- key
            }
            cached_raw
        }
        fits <- lapply(allocations,function(a) {
            f <- rs_d5_update(source,target_x,target_y,a,target_order,lambda,cfg,loss,uncertainty,alpha,source_cache)
            rs_en_tag(f,source,alpha)
        })
        ans <- if(profile) structure(list(family="binomial",loss=loss,allocations=allocations,fits=fits,
            regularization=source$regularization,decisions=data.frame(allocation=allocations,
            F=vapply(fits,function(f)f$decisions$F$selected,""),G=vapply(fits,function(f)f$decisions$G$selected,""))),
            class="ridge_logistic_profile") else fits[[1L]]
    }
    final <- rs_q7_get_rng()
    add_rng <- function(f) { f$regularization$RNG_initial <- initial; f$regularization$RNG_final <- final; f }
    if(profile) ans$fits <- lapply(ans$fits,add_rng) else ans <- add_rng(ans)
    success <- TRUE; ans
}
rs_update <- function(source_x,source_y=NULL,target_x,target_y,allocation=0.5,target_order=NULL,
    lambda=10^seq(-4,2,length.out=25L),target_parameters=NULL,validation=NULL,uncertainty=NULL,
    family=c("gaussian","binomial"),loss=c("log_loss","brier"),alpha=0) {
    if(missing(family)) family <- if(rs_d5_is_binary(source_x)) "binomial" else "gaussian"
    family <- rs_d5_family(family); a <- rs_en_resolve(source_x,alpha,missing(alpha))
    if(a==0) return(rs_en_legacy_update(source_x,source_y,target_x,target_y,allocation,target_order,
                                      lambda,target_parameters,validation,uncertainty,family,loss))
    rs_en_run(source_x,source_y,target_x,target_y,allocation,target_order,lambda,target_parameters,
              validation,uncertainty,family,match.arg(loss),a,FALSE)
}
rs_sensitivity <- function(source_x,source_y=NULL,target_x,target_y,allocations=c(0.5,0.8),target_order=NULL,
    lambda=10^seq(-4,2,length.out=25L),target_parameters=NULL,validation=NULL,uncertainty=NULL,
    family=c("gaussian","binomial"),loss=c("log_loss","brier"),alpha=0) {
    if(missing(family)) family <- if(rs_d5_is_binary(source_x)) "binomial" else "gaussian"
    family <- rs_d5_family(family); a <- rs_en_resolve(source_x,alpha,missing(alpha))
    if(a==0) return(rs_en_legacy_sensitivity(source_x,source_y,target_x,target_y,allocations,target_order,
                                      lambda,target_parameters,validation,uncertainty,family,loss))
    rs_en_run(source_x,source_y,target_x,target_y,allocations,target_order,lambda,target_parameters,
              validation,uncertainty,family,match.arg(loss),a,TRUE)
}
rs_en_summary <- function(z,object) {
    if(rs_en_active(object)) {
        q <- object$candidate_regularization
        stopifnot(identical(as.character(z$candidates$candidate),q$candidate))
        z$candidates <- cbind(z$candidates,q[,-1L,drop=FALSE]); z$regularization <- object$regularization
    }
    z
}
summary.ridge_d2_fit <- function(object,...) rs_en_summary(rs_en_legacy_summary_g(object,...),object)
summary.ridge_logistic_fit <- function(object,...) rs_en_summary(rs_en_legacy_summary_b(object,...),object)
rs_report <- function(fit=NULL,profile=NULL,comparison=NULL,digits=5L,display=interactive(),plots=interactive(),stability=NULL) {
    ans <- rs_en_legacy_report(fit,profile,comparison,digits,display,plots,stability)
    if(rs_en_active(fit)||rs_en_active(profile)) {
        ans$regularization <- list(fit=if(rs_en_active(fit)) summary(fit) else NULL,
                                    profile=if(rs_en_active(profile)) lapply(profile$fits,summary) else NULL)
    }
    invisible(ans)
}
rs_audit <- function(fit=NULL,profile=NULL,comparison=NULL,seed=NULL,stability=NULL) {
    ans <- rs_en_legacy_audit(fit,profile,comparison,seed,stability)
    rec <- function(f) list(configuration=f$regularization,candidates=f$candidate_regularization,
                           coefficients=f$coefficients,tuning=f$tuning,selected_penalties=f$selected_penalties,
                           validation_losses=f$validation_losses,decisions=f$decisions,
                           validation=if(rs_d5_is_binary(f)) list(configuration=f$configuration,
                               adaptation_ids=f$adaptation_ids,validation_ids=f$validation_ids) else
                               f$d2[c("source_plan","pooled_plan","target_plan","outer_partition","validation_configuration","adaptation_ids","validation_ids")])
    if(rs_en_active(fit)||rs_en_active(profile)) {
        ans$metadata$objective <- "See per-fit regularization objectives and inherited penalty provenance."
        ans$regularization <- list(fit=if(rs_en_active(fit)) rec(fit) else NULL,
                                    profile=if(rs_en_active(profile)) lapply(profile$fits,rec) else NULL)
    }
    ans
}
