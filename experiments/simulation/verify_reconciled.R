verify_computational <-
function(r) {
    b<-file.path(r,base); c<-file.path(b,'gaussian_glmnet_reconciliation');d<-read(file.path(b,'design.csv')); a<-read(file.path(b,'status.csv')); n<-read(file.path(c,'status.csv')); f<-read(file.path(c,'reconciled_status.csv'))
    key<-function(x)paste(x$id,x$workload,x$comparator,sep='|')
    stopifnot(nrow(d)==36L,nrow(a)==144L,sum(a$pass==1L)==108L,nrow(n)==36L,all(n$pass==1L),setequal(key(n),key(a[a$pass==0L,])),!anyDuplicated(key(a)),!anyDuplicated(key(n)),nrow(f)==144L,!anyDuplicated(key(f)),all(f$pass==1L))
    a$attempt<-'original';n$attempt<-'response_scaled';z<-rbind(a[a$pass==1L,],n); j<-match(key(f),key(z));stopifnot(!anyNA(j),identical(names(z),names(f)),isTRUE(all.equal(f,z[j,],check.attributes=FALSE,tolerance=1e-12)))
    gates<-merge(f,d,by='id');stopifnot(all(gates$family[gates$attempt=='response_scaled']=='gaussian'),all(gates$comparator[gates$attempt=='response_scaled']=='glmnet'),all(table(gates$family,gates$workload)==36L))
    for(spec in list(c('timing.csv','seconds','runtime_summary.csv','median_seconds','reconciled_runtime_ratios.csv'),c('memory.csv','R_managed_bytes','memory_summary.csv','R_managed_bytes','reconciled_R_allocation_ratios.csv'),c('rss.csv','peak_RSS_bytes','rss_summary.csv','peak_RSS_bytes','reconciled_RSS_ratios.csv'))){
      rebuild<-function(dir,attempt){
        raw<-read(file.path(dir,spec[1])); v<-raw[[spec[2]]];stopifnot(length(v)==nrow(raw),all(is.finite(v)),all(v>=0));if('exit_code'%in%names(raw))stopifnot(all(raw$exit_code==0L));s<-aggregate(v,raw[c('id','workload','method')],median);names(s)[4]<-spec[4]; ref<-read(file.path(dir,spec[3])); k<-function(x)paste(x$id,x$workload,x$method,sep='|');i<-match(k(ref),k(s));stopifnot(nrow(s)==nrow(ref),!anyNA(i),isTRUE(all.equal(ref[[spec[4]]],s[[spec[4]]][i],tolerance=1e-10)))
        r0<-s[s$method=='ridgeShift',c('id','workload',spec[4])];names(r0)[3]<-'ridgeShift_value';t<-merge(s[s$method!='ridgeShift',],r0,by=c('id','workload'));t$comparator_to_ridgeShift<-t[[spec[4]]]/t$ridgeShift_value;t$attempt<-attempt;t$comparator<-t$method;t
      }
      z<-rbind(rebuild(b,'original'),rebuild(c,'response_scaled'));k<-function(x)paste(key(x),x$attempt,sep='|');z<-z[k(z)%in%k(f),]; ref<-read(file.path(c,spec[5]));ref$comparator<-ref$method;i<-match(k(ref),k(z));stopifnot(nrow(ref)==144L,nrow(z)==144L,!anyDuplicated(k(ref)),!anyNA(i),all(ref$pass==1L),all(is.finite(ref$comparator_to_ridgeShift)),all(ref$comparator_to_ridgeShift>0),isTRUE(all.equal(ref$comparator_to_ridgeShift,z$comparator_to_ridgeShift[i],tolerance=1e-10)))
      cat('PASS: reconstructed ',spec[5],' from raw measurements and same-attempt medians.\n',sep='')
    }
    cat('PASS: all 144 gates reconstructed, 108 original accepted + 36 corrected.\n'); invisible(TRUE)
  }

base <- "publication/ridgeShift_v042_publication_closure"
read <- function(p) read.csv(p,stringsAsFactors=FALSE,check.names=FALSE)
verify_computational(normalizePath(commandArgs(TRUE)[1L],mustWork=TRUE))
