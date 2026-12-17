.libPaths(c('/mnt/d/wsl/2026-09-06/target-nature-e-cfc-stroke-you/work/Rlib_stage2',.libPaths()))
suppressPackageStartupMessages({library(coloc);library(susieR);library(data.table);library(jsonlite)})
args<-commandArgs(trailingOnly=TRUE);folder<-args[1];config<-fromJSON(file.path(folder,'config.json'))
traits<-c('X','ApoB','TG','Y');allCS<-list();allSignals<-list();allFits<-list();allStatuses<-list();allChecks<-list();allQC<-list()
for(window in config$windows_bp){
 path<-file.path(folder,paste0('w',window));coverage<-fromJSON(file.path(path,'coverage.json'))
 if(!isTRUE(coverage$eligible_for_model)){allQC[[length(allQC)+1]]<-data.table(window=window,trait=traits,diagnostic_gate_pass=FALSE,reason=coverage$reason);next}
 d<-fread(file.path(path,'aligned.csv'));R<-as.matrix(fread(file.path(path,'LD.csv'),header=FALSE))
 stopifnot(nrow(d)>=200,nrow(d)<10000,nrow(R)==nrow(d),max(abs(R-t(R)))<1e-8,max(abs(diag(R)-1))<1e-8,!anyDuplicated(d$key))
 dimnames(R)<-list(d$key,d$key);eig<-eigen(R,symmetric=TRUE);stopifnot(min(eig$values)>-1e-7);attr(R,'eigen')<-eig
 G<-as.matrix(fread(file.path(path,'spot_genotypes.csv'),header=FALSE));expectedLD<-as.matrix(fread(file.path(path,'spot_LD.csv'),header=FALSE))
 ldError<-max(abs(cor(t(G))-expectedLD));stopifnot(ldError<1e-8)
 expectedABF<-fread(file.path(path,'ABF_python.csv'))
 for(t in traits[1:3])for(prior in config$p12){
  fit<-coloc.abf(list(beta=d[[paste0('b_',t)]],varbeta=d[[paste0('s_',t)]]^2,type='quant',sdY=1,snp=d$key),list(beta=d$b_Y,varbeta=d$s_Y^2,type='cc',snp=d$key),p1=1e-4,p2=1e-4,p12=prior)
  ref<-expectedABF[trait==t & p12==prior];stopifnot(nrow(ref)==1)
  error<-max(abs(as.numeric(ref[,paste0('PP',0:4),with=FALSE])-as.numeric(fit$summary[paste0('PP.H',0:4,'.abf')])))
  stopifnot(error<1e-7);allChecks[[length(allChecks)+1]]<-data.table(window=window,trait=t,p12=prior,ABF_error=error,LD_error=ldError)
 }
 diagnostic<-list()
 for(t in traits){
  z<-d[[paste0('b_',t)]]/d[[paste0('s_',t)]];n<-coverage$sample_size[[t]]
  stopifnot(all(is.finite(z)),is.finite(n),n>2)
  attempt<-tryCatch({
   s<-estimate_s_rss(z,R,n=n,r_tol=1e-7)
   k<-as.data.table(kriging_rss(z,R,n=n,r_tol=1e-7,s=s)$conditional_dist)
   stopifnot('logLR'%in%names(k),nrow(k)==nrow(d));flag<-k$logLR>2 & abs(z)>2
   fullLead<-isTRUE(coverage$full_lead_retained[[t]])
   pass<-is.finite(s) && s<=.2 && sum(flag)<=floor(.01*nrow(d)) && !any(flag & abs(z)>6) && fullLead && isTRUE(coverage$anchor_retained)
   k[,`:=`(key=d$key,observed_z=z,suspect=flag)];fwrite(k,file.path(path,paste0('RSS_',t,'.csv')))
   list(pass=pass,s=s,flag=sum(flag),strong=sum(flag & abs(z)>6),reason=if(pass)'passed_heuristic_gate' else 'failed_heuristic_gate')
  },error=function(e)list(pass=FALSE,s=NA_real_,flag=NA_integer_,strong=NA_integer_,reason=paste('RSS_uninformative',conditionMessage(e))))
  diagnostic[[t]]<-attempt
  allQC[[length(allQC)+1]]<-data.table(window=window,trait=t,n_snps=nrow(d),rss_s=attempt$s,suspects=attempt$flag,strong_suspects=attempt$strong,diagnostic_gate_pass=attempt$pass,reason=attempt$reason)
 }
 models<-list()
 for(ridge in config$ridge){
  ld<-(1-ridge)*R+ridge*diag(nrow(R));ee<-eig;ee$values<-(1-ridge)*eig$values+ridge;attr(ld,'eigen')<-ee;dimnames(ld)<-list(d$key,d$key)
  stopifnot(!inherits(try(chol(ld),silent=TRUE),'try-error'))
  for(L in config$L)for(t in traits){
   tag<-paste(t,L,ridge,sep='_')
   if(!diagnostic[[t]]$pass){allFits[[length(allFits)+1]]<-data.table(window=window,trait=t,L=L,ridge=ridge,status='skipped_failed_diagnostic',n_cs=NA_integer_,converged=NA,at_capacity=NA);next}
   z<-d[[paste0('b_',t)]]/d[[paste0('s_',t)]];names(z)<-d$key
   fit<-susie_rss(z=z,R=ld,n=coverage$sample_size[[t]],L=L,estimate_residual_variance=FALSE,max_iter=400,tol=.001,coverage=.95,min_abs_corr=.5)
   retried<-FALSE
   if(!isTRUE(fit$converged)){retried<-TRUE;fit<-susie_rss(z=z,R=ld,n=coverage$sample_size[[t]],L=L,estimate_residual_variance=FALSE,max_iter=1000,tol=.001,coverage=.95,min_abs_corr=.5)}
   if(!isTRUE(fit$converged)){allFits[[length(allFits)+1]]<-data.table(window=window,trait=t,L=L,ridge=ridge,status='nonconverged_after_retry',n_cs=NA_integer_,converged=FALSE,at_capacity=NA);next}
   stopifnot(all(is.finite(fit$pip)),all(fit$pip>=0),all(fit$pip<=1+1e-8),max(abs(rowSums(fit$alpha)-1))<1e-6)
   colnames(fit$alpha)<-d$key;colnames(fit$lbf_variable)<-d$key;names(fit$pip)<-d$key;models[[tag]]<-fit
   saveRDS(fit,file.path(path,paste0('susie_',tag,'.rds')))
   ncs<-length(fit$sets$cs);allFits[[length(allFits)+1]]<-data.table(window=window,trait=t,L=L,ridge=ridge,status=if(ncs==0)'uninformative_no_CS' else 'computed',n_cs=ncs,converged=TRUE,at_capacity=ncs>=L,retried=retried)
   stopifnot(length(fit$sets$cs)==length(fit$sets$cs_index))
   for(j in seq_along(fit$sets$cs)){
    component<-fit$sets$cs_index[j];members<-fit$sets$cs[[j]];mass<-sum(fit$alpha[component,members]);stopifnot(mass>=.95-1e-6,mass<=1+1e-6)
    allCS[[length(allCS)+1]]<-list(window=window,trait=t,L=L,ridge=ridge,component=component,members=as.list(d$key[members]),mass=mass,hit=d$key[which.max(fit$lbf_variable[component,])])
   }
  }
  for(L in config$L)for(t in traits[1:3]){
   x<-models[[paste(t,L,ridge,sep='_')]];y<-models[[paste('Y',L,ridge,sep='_')]]
   status<-if(is.null(x)||is.null(y))'failed_diagnostic_or_nonconverged' else if(!length(x$sets$cs)||!length(y$sets$cs))'uninformative_no_CS' else if(length(x$sets$cs)>=L||length(y$sets$cs)>=L)'capacity_sensitivity_only' else 'computed'
   for(prior in config$p12){
    allStatuses[[length(allStatuses)+1]]<-data.table(window=window,trait=t,L=L,ridge=ridge,p12=prior,status=status,inference_eligible=status=='computed')
    if(is.null(x)||is.null(y)||!length(x$sets$cs)||!length(y$sets$cs))next
    answer<-coloc.susie(x,y,p1=1e-4,p2=1e-4,p12=prior)
    if(!is.null(answer$summary)&&nrow(answer$summary)){
     ss<-as.data.table(answer$summary);pp<-as.matrix(ss[,paste0('PP.H',0:4,'.abf'),with=FALSE]);stopifnot(all(is.finite(pp)),all(pp>=0),all(pp<=1+1e-8),max(abs(rowSums(pp)-1))<1e-7)
     ss[,`:=`(window=window,trait=t,L=L,ridge=ridge,p12=prior,status=status,inference_eligible=status=='computed')];allSignals[[length(allSignals)+1]]<-ss
    }
   }
  }
 }
 cat('REGIONAL_WINDOW_FINISHED',window,nrow(d),'\n')
}
fwrite(rbindlist(allQC,fill=TRUE),file.path(folder,'RSS_diagnostics.csv'))
fwrite(rbindlist(allChecks,fill=TRUE),file.path(folder,'independent_crosschecks.csv'))
fwrite(rbindlist(allFits,fill=TRUE),file.path(folder,'fit_diagnostics.csv'))
fwrite(rbindlist(allStatuses,fill=TRUE),file.path(folder,'pair_statuses.csv'))
if(length(allSignals)){
 fwrite(rbindlist(allSignals,fill=TRUE),file.path(folder,'all_signal_pairs.csv'))
} else {
 fwrite(data.table(window=numeric(),trait=character(),L=integer(),ridge=numeric(),p12=numeric(),idx1=integer(),idx2=integer(),PP.H4.abf=numeric(),inference_eligible=logical()),file.path(folder,'all_signal_pairs.csv'))
}
write_json(allCS,file.path(folder,'credible_sets.json'),auto_unbox=TRUE,pretty=TRUE)
writeLines(capture.output(sessionInfo()),file.path(folder,'session_info.txt'));writeLines('PASS',file.path(folder,'TECHNICAL_PASS'))
