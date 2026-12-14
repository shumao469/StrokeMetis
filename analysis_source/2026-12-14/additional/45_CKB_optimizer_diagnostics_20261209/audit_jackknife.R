args<-commandArgs(trailingOnly=TRUE);stopifnot(length(args)==2L)
.libPaths(c('/mnt/d/wsl/2026-09-06/target-nature-e-cfc-stroke-you/work/Rlib_stage2',.libPaths()))
root<-'/mnt/h/卒中血液代谢/StrokeMetis_Contrast_20261202/43_CKB_I63_candidate_MR_20261209'
out<-args[2]; jobs<-jsonlite::fromJSON(args[1],simplifyVector=FALSE)$jobs
prior<-unlist(lapply(c('01','02','03'),function(i)jsonlite::fromJSON(file.path(root,'batches',paste0('batch_',i,'_results.json')),simplifyVector=FALSE)$jobs),recursive=FALSE);names(prior)<-vapply(prior,function(z)z$job_id,character(1))
for(i in seq_along(jobs)){
 j<-jobs[[i]]; destination<-file.path(out,sprintf('jackknife_%02d.json',i));stopifnot(!file.exists(destination));tm<-proc.time()[['elapsed']]
 record<-tryCatch({
  d<-read.csv(j$input_csv,check.names=FALSE);bx<-grep('^bx_',names(d),value=TRUE);sx<-sub('^bx_','sx_',bx)
  x<-as.matrix(d[,bx,drop=FALSE]);s<-as.matrix(d[,sx,drop=FALSE]);y<-d$by;sy<-d$sy; n<-nrow(x);k<-ncol(x);pcor<-do.call(rbind,lapply(j$pcor,function(z)as.numeric(unlist(z))))
  calculate<-function(l){
   xj<-x[-l,,drop=FALSE];sj<-s[-l,,drop=FALSE];yj<-y[-l];se<-sy[-l];cv<-lapply(seq_len(n-1),function(z)pcor*outer(sj[z,],sj[z,]));target<-n-1-k
   q<-function(b,tau2){w<-se^2+vapply(cv,function(v)drop(t(b)%*%v%*%b),numeric(1))+tau2;sum((1/w)*((yj-xj%*%b)^2))}
   initial<-stats::lm.wfit(xj,yj,1/se^2)$coefficients;calls<-0L;nonzero<-0L
   opt<-function(tau){fit<-stats::optim(initial,q,tau2=tau,method='BFGS',control=list(reltol=1e-12));calls<<-calls+1L;nonzero<<-nonzero+as.integer(fit$convergence!=0);fit}
   f0<-opt(0);tau<-0
   if(f0$value>target){upper<-median(se^2);step<-0L;while(opt(upper)$value>target){upper<-upper*10;step<-step+1L;if(step>20L)stop('cannot bracket tau2')};tau<-stats::uniroot(function(z)opt(z)$value-target,interval=c(0,upper),tol=upper*1e-8)$root}
   f<-opt(tau)
   list(snp_index=l,coefficient=unname(f$par),final_convergence=f$convergence,nonzero_optimizer_calls=nonzero,optimizer_calls=calls,tau2=tau,objective=f$value)
  }
  outrows<-lapply(seq_len(n),function(l)tryCatch(calculate(l),error=function(e)list(snp_index=l,status='failed',error=conditionMessage(e))))
  failed<-vapply(outrows,function(z)!is.null(z$status)&&z$status=='failed',logical(1));se<-NULL;se_original<-vapply(prior[[j$job_id]]$result,function(z)as.numeric(z$se),numeric(1))
  if(!any(failed)){jack<-do.call(rbind,lapply(outrows,function(z)z$coefficient));se<-sqrt((n-1)/n*colSums(sweep(jack,2,colMeans(jack))^2))}
  list(job_id=j$job_id,n=n,traits=as.character(unlist(j$pcor_traits)),rows=outrows,any_failed=any(failed),recreated_jackknife_se=se,original_jackknife_se=se_original,max_abs_se_difference=if(is.null(se))NULL else max(abs(se-se_original)),elapsed_s=proc.time()[['elapsed']]-tm)
 },error=function(e)list(job_id=j$job_id,status='failed',error=conditionMessage(e),elapsed_s=proc.time()[['elapsed']]-tm))
 jsonlite::write_json(record,destination,auto_unbox=TRUE,pretty=TRUE,digits=16,na='null')
 cat('JACKKNIFE',i,'/',length(jobs),j$job_id,if(is.null(record$status))paste0('any_failed=',record$any_failed,' max_diff=',record$max_abs_se_difference) else paste('failed',record$error),'elapsed=',record$elapsed_s,'\n');flush.console()
}
