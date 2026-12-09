verify_secondary <-
function(root) {
  res<-file.path(root,'experiments/rjournal_v042_revision_20261203/track1_gaussian/results')
  out<-file.path(root,'publication/ridgeShift_v042_secondary_analysis')
  tol<-1e-9;codes<-LETTERS[1:5];grid<-c(.5,2/3,.8)
  near<-function(a,b){stopifnot(length(a)==length(b),identical(is.na(a),is.na(b)));i<-!is.na(a);all(is.finite(a[i])&is.finite(b[i])&abs(a[i]-b[i])<=tol*pmax(1,abs(a[i]),abs(b[i])))}
  slot<-function(x){z<-suppressWarnings(as.numeric(as.character(x)));m<-c(adapt_050=.5,adapt_067=2/3,adapt_080=.8);z[is.na(z)]<-unname(m[as.character(x)[is.na(z)]]);stopifnot(all(is.finite(z)));d<-abs(outer(z,grid,'-'));j<-max.col(-d,ties.method='first');stopifnot(all(d[cbind(seq_along(j),j)]<1e-6));j}
  label<-function(x){m<-c(a='A',b='B',c='C',d='D',e='E',retain='A',recalibrate='B',retune='C',pooled='D',target_only='E','retain source model'='A','retain source'='A','recalibrate intercept'='B','retune source penalty'='C','fit pooled ridge'='D','pooled ridge'='D','fit target-only ridge'='E','target-only ridge'='E');z<-unname(m[tolower(trimws(as.character(x)))]);stopifnot(!anyNA(z));z}
  norm<-function(x){if('selected_model'%in%names(x))names(x)[match('selected_model',names(x))]<-'selected';if('chosen_allocation'%in%names(x))names(x)[match('chosen_allocation',names(x))]<-'allocation';x$allocation<-grid[slot(x$allocation)];if('selected'%in%names(x))x$selected<-label(x$selected);if('candidate'%in%names(x))x$candidate<-label(x$candidate);if('rule'%in%names(x)){x$rule<-unname(c(f='F',g='G',minimum_mse='F',conservative='G')[tolower(as.character(x$rule))]);stopifnot(!anyNA(x$rule))};x}
  k<-function(x,fields)do.call(paste,c(unname(x[fields]),sep='|'))
  eqtable<-function(a,b,keys,columns){ka<-k(a,keys);kb<-k(b,keys);stopifnot(length(ka)==length(kb),!anyDuplicated(ka),!anyDuplicated(kb),setequal(ka,kb));b<-b[match(ka,kb),,drop=FALSE];for(n in columns){stopifnot(n%in%names(a),n%in%names(b));ok<-if(is.numeric(a[[n]]))near(a[[n]],b[[n]])else identical(as.character(a[[n]]),as.character(b[[n]]));if(!ok)stop('Independent summary comparison failed: ',n)};invisible(TRUE)}
  p<-list();tails<-list();freq<-list();harms<-list();oracles<-list()
  for(tr in c('fixed','adaptive')){
    fixed<-tr=='fixed';N<-if(fixed)3500L else 1000L;M<-if(fixed)27L else 9L
    obj<-readRDS(file.path(res,paste0(tr,'_complete.rds')));d<-norm(obj[['decisions']]);c0<-norm(obj[['candidates']]);dd<-norm(read.csv(file.path(res,paste0(tr,'_decisions.csv'))));cc<-norm(read.csv(file.path(res,paste0(tr,'_candidates.csv'))))
    base<-c('cell_id','scenario','budget','replication');ck<-c(base,'allocation');dk<-c(base,if(fixed)'allocation','rule')
    stopifnot(nrow(d)==N*M*2L,nrow(c0)==N*9L*3L*5L)
    eqtable(d,dd,dk,c('allocation','selected','selected_risk','selection_regret','allocation_regret','global_oracle_risk','total_regret',if(fixed)'oracle_risk'else'outer_cv_score'))
    eqtable(c0,cc,c(ck,'candidate'),'exact_risk');rm(dd,cc,obj)
    uk<-unique(k(c0,ck));kc<-k(c0,c(ck,'candidate'));stopifnot(length(uk)==9L*N*3L,!anyDuplicated(kc))
    R<-vapply(codes,function(c){i<-match(paste(uk,c,sep='|'),kc);stopifnot(!anyNA(i));c0$exact_risk[i]},numeric(length(uk)));colnames(R)<-codes
    o<-do.call(pmin,as.data.frame(R));grp<-k(c0[match(uk,k(c0,ck)),,drop=FALSE],base);go<-ave(o,grp,FUN=min)
    j<-match(k(d,ck),uk);stopifnot(!anyNA(j));Q<-R[j,,drop=FALSE];sel<-Q[cbind(seq_len(nrow(d)),match(d$selected,codes))]
    stopifnot(near(sel,d$selected_risk),near(sel-o[j],d$selection_regret),near(o[j]-go[j],d$allocation_regret),near(go[j],d$global_oracle_risk),near(sel-go[j],d$total_regret))
    if(fixed)stopifnot(near(o[j],d$oracle_risk))
    d$harm<-d$selected!='A'&sel-Q[,'A']>tol;d$miss<-d$selected=='A'&Q[,'A']-o[j]>tol
    d$cell<-k(d,c('scenario','budget',if(fixed)'allocation'));cells<-split(seq_len(nrow(d)),d$cell);stopifnot(length(cells)==M)
    for(cell in names(cells)){
      ii<-cells[[cell]];f<-ii[d$rule[ii]=='F'];g<-ii[d$rule[ii]=='G'];stopifnot(length(f)==N,length(g)==N,!anyDuplicated(d$replication[f]),!anyDuplicated(d$replication[g]),setequal(d$replication[f],d$replication[g]));g<-g[match(d$replication[f],d$replication[g])]
      stopifnot(near(d$global_oracle_risk[f],d$global_oracle_risk[g]))
      dif<-sel[g]-sel[f];ds<-d$selection_regret[g]-d$selection_regret[f];da<-d$allocation_regret[g]-d$allocation_regret[f];stopifnot(near(dif,ds+da));se<-sd(dif)/sqrt(N);mu<-mean(dif);crit<-qt(1-.05/(2*M),N-1);pv<-if(se==0)if(mu==0)1 else 0 else 2*pt(-abs(mu/se),N-1)
      p[[length(p)+1L]]<-data.frame(track=tr,cell=cell,n=N,mean_G_minus_F=mu,paired_sd=sd(dif),MCSE=se,lower=mu-crit*se,upper=mu+crit*se,p=pv,mean_selection_delta=mean(ds),mean_allocation_delta=mean(da),G_lower_fraction=mean(dif< -tol),F_lower_fraction=mean(dif>tol),tie_fraction=mean(abs(dif)<=tol))
      for(rule in c('F','G')){
        h<-if(rule=='F')f else g;sr<-d$selection_regret[h];qu<-quantile(sr,c(.5,.9,.95,.99),type=7,names=FALSE);top<-ceiling(.05*N);nup<-sum(d$selected[h]!='A');nr<-N-nup
        tails[[length(tails)+1L]]<-data.frame(track=tr,cell=cell,rule=rule,n=N,mean=mean(sr),MCSE=sd(sr)/sqrt(N),median=qu[1],q90=qu[2],q95=qu[3],q99=qu[4],worst_5pct_mean=mean(sort(sr,decreasing=TRUE)[seq_len(top)]),tail_n=top,maximum=max(sr),oracle_hit_count=sum(abs(sr)<=tol),oracle_hit_fraction=mean(abs(sr)<=tol))
        count<-as.integer(table(factor(d$selected[h],levels=codes)));freq[[length(freq)+1L]]<-data.frame(track=tr,cell=cell,rule=rule,candidate=codes,count=count,denominator=N,fraction=count/N)
        alloc<-if(fixed)d$allocation[h[1]]else NA_real_;meta<-data.frame(track=tr,scenario=d$scenario[h[1]],budget=d$budget[h[1]],allocation=alloc,rule=rule,n=N)
        harms[[length(harms)+1L]]<-cbind(meta,updates=nup,retentions=nr,harmful_updates=sum(d$harm[h]),missed_benefits=sum(d$miss[h]),harmful_unconditional=mean(d$harm[h]),missed_unconditional=mean(d$miss[h]),harmful_given_update=if(nup)sum(d$harm[h])/nup else NA_real_,missed_given_retention=if(nr)sum(d$miss[h])/nr else NA_real_)
        if(!fixed){mem<-abs(Q[h,,drop=FALSE]-o[j[h]])<=tol;frac<-mem/rowSums(mem);oracles[[length(oracles)+1L]]<-data.frame(track=tr,scenario=d$scenario[h[1]],budget=d$budget[h[1]],allocation=NA_real_,rule=rule,candidate=codes,denominator=N,oracle_member=colSums(mem),oracle_membership_fraction=colMeans(mem),fractional_oracle_share=colMeans(frac))}
      }
    }
    if(fixed){ix<-match(uk,k(c0,ck));z<-c0[ix,c('scenario','budget','allocation')];mem<-abs(R-o)<=tol;frac<-mem/rowSums(mem);v<-do.call(rbind,lapply(seq_along(codes),function(i)cbind(z,candidate=codes[i],oracle_member=as.numeric(mem[,i]),oracle_fractional=frac[,i])));v<-aggregate(cbind(oracle_member,oracle_fractional)~scenario+budget+allocation+candidate,v,sum);v$denominator<-N;v$oracle_membership_fraction<-v$oracle_member/N;v$fractional_oracle_share<-v$oracle_fractional/N;eqtable(v,read.csv(file.path(out,'fixed_oracle_candidate_frequencies.csv')),c('scenario','budget','allocation','candidate'),c('denominator','oracle_member','oracle_fractional','oracle_membership_fraction','fractional_oracle_share'))}
    cat('PASS: independently reconstructed',tr,'candidate and decision records.\n')
  }
  p<-do.call(rbind,p);p$holm<-NA_real_;for(tr in c('fixed','adaptive')){i<-p$track==tr;p$holm[i]<-p.adjust(p$p[i],'holm')};p$direction<-ifelse(p$upper<0,'G',ifelse(p$lower>0,'F','inconclusive'))
  check<-function(z,n,keys){eqtable(z,read.csv(file.path(out,paste0(n,'.csv'))),keys,setdiff(names(z),keys))}
  check(p,'FG_paired_risk',c('track','cell'));check(do.call(rbind,tails),'selection_regret_tails',c('track','cell','rule'));check(do.call(rbind,freq),'candidate_selection_frequencies',c('track','cell','rule','candidate'))
  h<-do.call(rbind,harms);for(tr in c('fixed','adaptive'))check(h[h$track==tr,],paste0(tr,'_harmful_update_and_missed_benefit'),c('track','scenario','budget','allocation','rule'))
  check(do.call(rbind,oracles),'adaptive_oracle_candidate_frequencies',c('track','scenario','budget','allocation','rule','candidate'))
  cat('PASS: archived paired calculations, tail summaries, selection frequencies, harmful decisions and oracle memberships reproduced from raw records; historical pairing provenance is still provisional.\n')
  invisible(TRUE)
}

verify_secondary(commandArgs(TRUE)[1L])
