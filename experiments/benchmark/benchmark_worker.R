worker <-
function() {
  a <- commandArgs(TRUE); lib <- a[1]; out <- a[2]; mode <- a[3]
  .libPaths(c(lib,.libPaths())); library(ridgeShift)
  stopifnot(as.character(packageVersion('ridgeShift'))=='0.4.2',requireNamespace('glmnet',quietly=TRUE))
  codes <- LETTERS[1:5]
  original <- dirname(out)
  design <- read.csv(file.path(original,'design.csv'),stringsAsFactors=FALSE)
  design <- design[design$family=='gaussian',,drop=FALSE]
  signature <- readRDS(file.path(original,'execution_signature.rds'))
  stopifnot(identical(as.character(packageVersion('glmnet')),signature$glmnet))
  load_fixture <- function(id) {
    d <- design[match(id,design$id),,drop=FALSE]; stopifnot(nrow(d)==1L,!is.na(d$id))
    z <- readRDS(file.path(original,'fixtures',paste0(d$fixture_id,'.rds')))
    g <- 10^seq(-2,1,length.out=25L); z$grid <- if(d$L==8L)g[c(1,4,8,11,15,18,22,25)]else g; z
  }
  internal <- function(n) getFromNamespace(n,'ridgeShift')
  soft <- function(x) pmax(x,0)+log1p(exp(-abs(x)))
  lp <- function(X,B) cbind(1,X)%*%B
  loss <- function(y,eta,family) {
    if(family=='gaussian') return((eta-y)^2)
    soft(eta*(1-2*y))
  }
  gradient <- function(X,y,b,l,family) {
    eta <- drop(lp(X,b)); r <- if(family=='gaussian') eta-y else plogis(eta)-y
    drop(crossprod(cbind(1,X),r))/nrow(X)+c(0,l*b[-1L])
  }
  # Independent unscaled Newton reference; strict gradient certificate and Armijo descent.
  newton <- function(X,y,grid) {
    Z<-cbind(1,X); p<-ncol(X); b<-c(qlogis(mean(y)),rep(0,p)); B<-matrix(NA_real_,p+1,length(grid))
    for(j in order(grid,decreasing=TRUE)) {
      l<-grid[j]; penalty<-c(0,rep(l,p))
      value<-function(b) mean(soft(drop(Z%*%b)*(1-2*y)))+sum(penalty*b^2)/2
      converged<-FALSE
      for(i in 0:150) {
        eta<-drop(Z%*%b); g<-drop(crossprod(Z,plogis(eta)-y))/nrow(Z)+penalty*b
        if(max(abs(g))<=1e-9){converged<-TRUE;break}
        H<-crossprod(Z,Z*(plogis(eta)*plogis(-eta)))/nrow(Z);diag(H)<-diag(H)+penalty
        d<-drop(solve(H,g)); v<-value(b); step<-1
        for(k in 0:50){trial<-b-step*d; v2<-value(trial); if(is.finite(v2)&&v2<=v-1e-4*step*sum(d*g)+1e-15)break;step<-step/2}
        if(!is.finite(v2)||v2>v+1e-14)stop('Independent Newton line search failed')
        b<-trial
      }
      if(!converged)stop('Independent Newton gradient did not converge')
      B[,j]<-b
    };B
  }
  path <- function(X,y,grid,family,method) {
    if(method=='ridgeShift') {
      if(family=='gaussian') return(internal('rs_ridge_path')(X,y,grid))
      z<-internal('rs_d5_path_fit')(X,y,grid);stopifnot(all(z$valid));return(z$coefficients)
    }
    if(method=='glmnet') {
      if(family=='binomial')stopifnot(length(unique(y))==2L)
      center <- 0; scale <- 1; yy <- y
      if(family=='gaussian') {
        center <- mean(y); scale <- sqrt(mean((y-center)^2))
        if(!is.finite(scale)) stop('Nonfinite response scale')
        if(scale==0) return(matrix(rep(c(center,rep(0,ncol(X))),length(grid)),nrow=ncol(X)+1L))
        yy <- (y-center)/scale
      }
      f<-glmnet::glmnet(X,yy,family=family,alpha=0,lambda=sort(grid,decreasing=TRUE),standardize=FALSE,intercept=TRUE,control=list(thresh=1e-13,maxit=1000000L))
      stopifnot(length(f$lambda)==length(grid),max(abs(sort(f$lambda)-sort(grid)))<1e-12)
      B <- scale*as.matrix(coef(f,s=grid)); B[1,] <- B[1,]+center
      return(B)
    }
    if(method=='Newton')return(newton(X,y,grid))
    stopifnot(method=='Cholesky',family=='gaussian')
    xm<-colMeans(X);ym<-mean(y);xc<-sweep(X,2,xm);G<-crossprod(xc);rhs<-crossprod(xc,y-ym)
    vapply(grid,function(l){U<-chol(G+nrow(X)*l*diag(ncol(X)));b<-drop(backsolve(U,forwardsolve(t(U),rhs)));c(ym-sum(xm*b),b)},numeric(ncol(X)+1L))
  }
  make_result<-function(B,pen,z,selected=NULL,actual=NULL) {
    colnames(B)<-codes;names(pen)<-codes
    xv<-z$xt[z$iv,,drop=FALSE];yv<-z$yt[z$iv]
    eta<-lp(xv,B);L<-loss(yv,eta,z$family);v<-colMeans(L)
    F<-which.min(v);j<-which.min(v[-1])+1L;d<-L[,1]-L[,j];G<-if(mean(d)>sd(d)/sqrt(length(d)))j else 1L
    s<-c(F=codes[F],G=codes[G]);if(!is.null(selected))stopifnot(identical(unname(s),unname(selected)))
    e<-lp(z$test,B);pred<-if(z$family=='binomial')plogis(e)else e
    if(!is.null(actual))stopifnot(max(abs(actual-pred[,s,drop=FALSE]))<=1e-8)
    list(B=B,pen=pen,selected=s,loss=v,eta=eta,pred=pred,deployed=pred[,s,drop=FALSE])
  }
  manual <- function(z,method) {
    g<-z$grid; fam<-z$family; xa<-z$xt[z$ia,,drop=FALSE];ya<-z$yt[z$ia]
    tune<-function(X,y,fold){L<-matrix(NA_real_,nrow(X),length(g));for(k in 1:5){i<-which(fold==k);B<-path(X[-i,,drop=FALSE],y[-i],g,fam,method);L[i,]<-loss(y[i],lp(X[i,,drop=FALSE],B),fam)};which.min(colMeans(L))}
    a<-tune(z$xs,z$ys,z$fs);D<-path(z$xs,z$ys,g,fam,method)
    A<-if(fam=='gaussian')D[,a]else drop(path(z$xs,z$ys,g[a],fam,method))
    B<-A;et<-drop(lp(xa,A))
    B[1]<-B[1]+if(fam=='gaussian')mean(ya-et)else uniroot(function(d)mean(plogis(et+d)-ya),c(-max(et)-40,-min(et)+40),tol=1e-12)$root
    cidx<-which.min(colMeans(loss(ya,lp(xa,D),fam)))
    Xp<-rbind(z$xs,xa);yp<-c(z$ys,ya);d<-tune(Xp,yp,z$fp);e<-tune(xa,ya,z$fa)
    Bd<-drop(path(Xp,yp,g[d],fam,method));Be<-drop(path(xa,ya,g[e],fam,method))
    make_result(cbind(A,B,D[,cidx],Bd,Be),g[c(a,a,cidx,d,e)],z)
  }
  pkg <- function(z) {
    cfg<-ridgeShift::rs_validation(source=list(method='explicit',fold_id=z$fs),pooled=list(method='explicit',fold_id=z$fp),target=list(method='explicit',fold_id=z$fa),audit='full')
    f<-ridgeShift::rs_update(z$xs,z$ys,z$xt,z$yt,allocation=.5,target_order=seq_len(nrow(z$xt)),lambda=z$grid,validation=cfg,family=z$family,alpha=0)
    stopifnot(all(is.finite(f$coefficients)))
    s<-vapply(f$decisions[c('F','G')],function(x)x$selected,character(1))
    ap<-sapply(c('F','G'),function(r)as.numeric(predict(f,z$test,rule=r)))
    r<-make_result(f$coefficients[,codes,drop=FALSE],f$selected_penalties[codes],z,s,ap)
    # Compare package's recorded validation losses to the independent loss formula.
    stopifnot(max(abs(colMeans(f$validation_losses[,codes,drop=FALSE])-r$loss))<1e-9)
    r
  }
  run<-function(z,m,w){if(w=='path')path(z$xs,z$ys,z$grid,z$family,m)else if(m=='ridgeShift')pkg(z)else manual(z,m)}
  cert_path<-function(B,z){max(vapply(seq_along(z$grid),function(j)max(abs(gradient(z$xs,z$ys,B[,j],z$grid[j],z$family))),numeric(1)))}
  # Candidate C uses source data; B is an offset-only refit, not a full slope fit.
  cert_work<-function(r,z){xa<-z$xt[z$ia,,drop=FALSE];ya<-z$yt[z$ia];B<-r$B;pen<-r$pen;fam<-z$family
    max(abs(gradient(z$xs,z$ys,B[,'A'],pen['A'],fam)),abs(gradient(z$xs,z$ys,B[,'C'],pen['C'],fam)),abs(gradient(rbind(z$xs,xa),c(z$ys,ya),B[,'D'],pen['D'],fam)),abs(gradient(xa,ya,B[,'E'],pen['E'],fam)),abs(gradient(xa,ya,B[,'B'],0,fam)[1L]),abs(B[-1,'B']-B[-1,'A']))}
  # Predetermined mixed absolute/relative bounds. No post hoc tolerance inflation.
  near<-function(a,b,atol,rtol)all(is.finite(a)&is.finite(b)&abs(a-b)<=atol+rtol*pmax(abs(a),abs(b)))
  compare<-function(r,m,z,w,backend){
    if(w=='path'){
      ce<-max(abs(r-m));pe<-max(abs(lp(z$test,r)-lp(z$test,m)));kp<-cert_path(r,z);km<-cert_path(m,z)
      ok<-near(r,m,2e-5,2e-5)&&near(lp(z$test,r),lp(z$test,m),1e-4,2e-5)&&max(kp,km)<=2e-5
      return(c(coef=ce,pred=pe,loss=NA,penalty_match=NA,decision_match=NA,kkt_pkg=kp,kkt_ref=km,pass=ok))
    }
    # B inherits the source slope penalty; no new penalty is fitted to B.
    pidx<-c('A','C','D','E');pm<-isTRUE(all.equal(unname(r$pen[pidx]),unname(m$pen[pidx]),tolerance=1e-12));dm<-identical(unname(r$selected),unname(m$selected))
    kp<-cert_work(r,z);km<-cert_work(m,z);ce<-max(abs(r$B-m$B));pe<-max(abs(r$pred-m$pred));le<-max(abs(r$loss-m$loss))
    ok<-near(r$B,m$B,2e-5,2e-5)&&near(r$pred,m$pred,1e-4,2e-5)&&near(r$loss,m$loss,1e-5,2e-5)&&pm&&dm&&max(kp,km)<=2e-5
    c(coef=ce,pred=pe,loss=le,penalty_match=pm,decision_match=dm,kkt_pkg=kp,kkt_ref=km,pass=ok)
  }
  # RSS child loads same libraries and only the requested fixture; full process RSS includes initialization.
  if(mode=='rss'){z<-load_fixture(a[4]);invisible(run(z,a[5],a[6]));return(invisible(NULL))}
  stopifnot(mode=='main')
  script<-sub('^--file=','',grep('^--file=',commandArgs(FALSE),value=TRUE)[1]);rs<-file.path(R.home('bin'),'Rscript')
  benchdir<-file.path(out,'checkpoints');dir.create(benchdir,showWarnings=FALSE)
  write_atomic<-function(z,p){tmp<-paste0(p,'.tmp');saveRDS(z,tmp);stopifnot(file.rename(tmp,p))}
  records<-list();total<-nrow(design)*2L;finished<-0L;t0<-proc.time()[3]
  for(id in design$id)for(w in c('path','workflow')){
    file<-file.path(benchdir,paste0(id,'_',w,'.rds'))
    if(file.exists(file)){records[[length(records)+1L]]<-readRDS(file);finished<-finished+1L;cat('REUSED',id,w,'\n');next}
    z<-load_fixture(id);methods<-c('ridgeShift','glmnet')
    status<-list();timing<-list();memory<-list();rss<-list();warnings<-character();errors<-character()
    get<-function(m)tryCatch(withCallingHandlers(run(z,m,w),warning=function(x){warnings<<-c(warnings,paste(m,conditionMessage(x)));invokeRestart('muffleWarning')}),error=function(e){errors<<-c(errors,paste(m,conditionMessage(e)));NULL})
    r<-get('ridgeShift');valid<-character()
    for(m in methods[-1]){
      b<-get(m);v<-if(is.null(r)||is.null(b))c(coef=NA,pred=NA,loss=NA,penalty_match=NA,decision_match=NA,kkt_pkg=NA,kkt_ref=NA,pass=0)else tryCatch(compare(r,b,z,w,m),error=function(e){errors<<-c(errors,paste(m,conditionMessage(e)));c(coef=NA,pred=NA,loss=NA,penalty_match=NA,decision_match=NA,kkt_pkg=NA,kkt_ref=NA,pass=0)})
      status[[length(status)+1L]]<-data.frame(id=id,workload=w,comparator=m,as.list(v),check.names=FALSE)
      if(isTRUE(v['pass']==1))valid<-c(valid,m)
    }
    if(length(valid)){
      valid<-c('ridgeShift',valid);reps<-6L # six balanced blocks, warm-up and batching outside timings
      for(m in valid)invisible(run(z,m,w))
      # Adaptive batch size determined from untimed calibration, common within the fixture/workload.
      cal<-vapply(valid,function(m)system.time(invisible(run(z,m,w)))[['elapsed']],numeric(1));batch<-max(1L,min(30L,ceiling(.12/max(.004,min(cal)))))
      for(i in seq_len(reps)){
        ord<-if(i%%2L==1L)valid else rev(valid)
        for(m in ord){gc(FALSE);elapsed<-system.time(for(k in seq_len(batch))invisible(run(z,m,w)))[['elapsed']];timing[[length(timing)+1L]]<-data.frame(id=id,workload=w,method=m,block=i,batch=batch,seconds=elapsed/batch)}
      }
      for(m in valid)for(i in 1:3){
        if(capabilities('profmem')){tmp<-tempfile();gc(FALSE);Rprofmem(tmp);tryCatch(invisible(run(z,m,w)),finally=Rprofmem(NULL));v<-suppressWarnings(as.numeric(sub(' .*','',readLines(tmp))));unlink(tmp);memory[[length(memory)+1L]]<-data.frame(id=id,workload=w,method=m,repetition=i,R_managed_bytes=sum(v,na.rm=TRUE))}
        if(Sys.info()[['sysname']]=='Darwin'&&file.exists('/usr/bin/time')){
          tmp<-tempfile();rc<-system2('/usr/bin/time',c('-l',shQuote(rs),'--vanilla',shQuote(script),shQuote(lib),shQuote(out),'rss',id,m,w),stdout='/dev/null',stderr=tmp)
          line<-grep('maximum resident set size',readLines(tmp,warn=FALSE),value=TRUE);value<-if(rc==0L&&length(line)==1L)as.numeric(sub(' .*','',trimws(line)))else NA_real_
          if(rc!=0L)errors<-c(errors,paste('RSS',m,paste(readLines(tmp,warn=FALSE),collapse='; ')));unlink(tmp)
          rss[[length(rss)+1L]]<-data.frame(id=id,workload=w,method=m,repetition=i,peak_RSS_bytes=value,exit_code=rc)
        }
      }
    }
    bind<-function(x)if(length(x))do.call(rbind,x)else NULL
    rec<-list(status=bind(status),timing=bind(timing),memory=bind(memory),rss=bind(rss),warnings=warnings,errors=errors)
    write_atomic(rec,file);records[[length(records)+1L]]<-rec;finished<-finished+1L
    cat(sprintf('%d/%d %s %s: %d/%d equivalence gates passed; elapsed %.1f s\n',finished,total,id,w,length(valid)-as.integer(length(valid)>0L),length(methods)-1L,proc.time()[3]-t0));flush.console()
  }
  collect<-function(n){x<-lapply(records,`[[`,n);x<-Filter(Negate(is.null),x);if(length(x))do.call(rbind,x)else NULL}
  for(n in c('status','timing','memory','rss')){v<-collect(n);if(!is.null(v))write.csv(v,file.path(out,paste0(n,'.csv')),row.names=FALSE)}
  warn<-unlist(lapply(records,`[[`,'warnings'));err<-unlist(lapply(records,`[[`,'errors'));writeLines(if(length(warn))warn else 'None',file.path(out,'warnings.txt'));writeLines(if(length(err))err else 'None',file.path(out,'errors.txt'))
  t<-collect('timing');if(!is.null(t)){s<-aggregate(seconds~id+workload+method,t,median);names(s)[4]<-'median_seconds';write.csv(merge(design,s,by='id'),file.path(out,'runtime_summary.csv'),row.names=FALSE)}
  for(n in c('memory','rss')){x<-collect(n);if(!is.null(x)){v<-if(n=='memory')'R_managed_bytes'else'peak_RSS_bytes';s<-aggregate(x[[v]],x[c('id','workload','method')],function(y)if(anyNA(y))NA_real_ else median(y));names(s)[4]<-v;write.csv(merge(design,s,by='id'),file.path(out,paste0(n,'_summary.csv')),row.names=FALSE)}}
  writeLines(capture.output(sessionInfo()),file.path(out,'sessionInfo.txt'))
  print(with(collect('status'),table(workload,pass,useNA='always')))
}

worker()
