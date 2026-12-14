args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==2L,!file.exists(args[2]))
.libPaths(c('/mnt/d/wsl/2026-09-06/target-nature-e-cfc-stroke-you/work/Rlib_stage2',.libPaths()))
stopifnot(requireNamespace('jsonlite',quietly=TRUE))
alljobs<-jsonlite::fromJSON(args[1],simplifyVector=FALSE)$jobs
root<-'/mnt/h/卒中血液代谢/StrokeMetis_Contrast_20261202/43_CKB_I63_candidate_MR_20261209'
previous<-unlist(lapply(c('01','02','03'),function(i) jsonlite::fromJSON(file.path(root,'batches',paste0('batch_',i,'_results.json')),simplifyVector=FALSE)$jobs),recursive=FALSE)
names(previous)<-vapply(previous,function(x)x$job_id,character(1))
stopifnot(length(alljobs)==27,length(previous)==27,!anyDuplicated(names(previous)))
results<-vector('list',length(alljobs))
for (i in seq_along(alljobs)){
 j<-alljobs[[i]]; tm<-proc.time()[['elapsed']]
 results[[i]]<-tryCatch({
  d<-read.csv(j$input_csv,check.names=FALSE); bx<-grep('^bx_',names(d),value=TRUE); sx<-sub('^bx_','sx_',bx); x<-as.matrix(d[,bx,drop=FALSE]); s<-as.matrix(d[,sx,drop=FALSE]); y<-d$by; sy<-d$sy
  pcor<-do.call(rbind,lapply(j$pcor,function(z)as.numeric(unlist(z))))
  k<-ncol(x); n<-nrow(x); target<-n-k
  covlist<-lapply(seq_len(n),function(l)pcor*outer(s[l,],s[l,]))
  qstat<-function(b,tau2){w<-sy^2+vapply(covlist,function(cv)drop(t(b)%*%cv%*%b),numeric(1))+tau2;sum((1/w)*((y-x%*%b)^2))}
  ivw<-stats::lm.wfit(x,y,1/sy^2)$coefficients
  starts<-list(ivw=ivw,zero=rep(0,k),negative_ivw=-ivw,half_ivw=ivw/2,double_ivw=ivw*2)
  attempts<-lapply(names(starts),function(label){
   bstart<-starts[[label]]; trace<-list(); optfn<-function(tau){
    fit<-stats::optim(bstart,qstat,tau2=tau,method='BFGS',control=list(reltol=1e-12))
    trace[[length(trace)+1L]]<<-list(tau2=tau,objective=fit$value,convergence=fit$convergence,counts=as.list(fit$counts),message=fit$message,par=unname(fit$par))
    fit
   }
   tryCatch({
    q0<-optfn(0); tau<-0; root_result<-NULL
    if(q0$value>target){
      upper<-median(sy^2); bound_steps<-0L
      while(optfn(upper)$value>target){upper<-upper*10;bound_steps<-bound_steps+1L;if(bound_steps>20L)stop('cannot bracket tau2')}
      root_result<-stats::uniroot(function(z)optfn(z)$value-target,interval=c(0,upper),tol=upper*1e-8)
      tau<-root_result$root
    }
    fit<-optfn(tau)
    list(start_label=label,start=unname(bstart),status='completed',tau2=tau,objective=fit$value,coefficient=unname(fit$par),final_convergence=fit$convergence,all_optimizer_calls_converged=all(vapply(trace,function(t)t$convergence==0L,logical(1))),calls=trace,root_result=root_result)
   },error=function(e)list(start_label=label,start=unname(bstart),status='failed',error=conditionMessage(e),calls=trace))
  })
  orig<-previous[[j$job_id]]; stopifnot(!is.null(orig),length(orig$result)==k)
  prior<-vapply(orig$result,function(t)as.numeric(t$beta),numeric(1))
  stopifnot(identical(as.character(unlist(j$pcor_traits)),sub('^bx_','',bx)))
  list(job_id=j$job_id,n=n,traits=as.character(unlist(j$pcor_traits)),target_Q=target,original_beta=prior,attempts=attempts,elapsed_s=proc.time()[['elapsed']]-tm)
 },error=function(e)list(job_id=j$job_id,status='failed',error=conditionMessage(e),elapsed_s=proc.time()[['elapsed']]-tm))
 cat('JOB',i,'/',length(alljobs),j$job_id,if(is.null(results[[i]]$status)) 'completed' else results[[i]]$status,'elapsed_s',results[[i]]$elapsed_s,'\n');flush.console()
}
jsonlite::write_json(list(description='Exploratory fixed-start convergence diagnostics of Q-het point estimates; no changes to frozen original results or jackknife intervals', starts=c('ivw','zero','negative_ivw','half_ivw','double_ivw'),method='BFGS reltol=1e-12; original Q and tau2 root search',jobs=results),args[2],auto_unbox=TRUE,pretty=TRUE,digits=16,na='null')
