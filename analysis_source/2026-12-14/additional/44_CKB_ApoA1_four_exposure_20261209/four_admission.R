.libPaths(c('/mnt/d/wsl/2026-09-06/target-nature-e-cfc-stroke-you/work/Rlib_stage2',.libPaths()))
library(jsonlite)
base <- '/mnt/h/卒中血液代谢/机制深化_20261102/协方差受控恢复_20261105/followon/code/official_MVMR_0.4.9/R'
for (f in c('format_function.R','strength_mvmr.R','phenocov_mvmr.R')) source(file.path(base,f))
root <- '/mnt/h/卒中血液代谢/StrokeMetis_Contrast_20261202/44_CKB_ApoA1_four_exposure_20261209'
cov <- jsonlite::fromJSON('/mnt/h/卒中血液代谢/StrokeMetis_ApoA1_20261209/apoa1_42_estimates_30_matrices.json',simplifyVector=FALSE)
traits <- c('HDL_C','M_HDL_C','M_HDL_CE','M_HDL_L','S_HDL_PL_pct')
rows <- list()
for(t in traits){
 d <- read.csv(file.path(root,'inputs',paste0(t,'_matched_four.csv')),check.names=FALSE)
 terms <- c(t,'ApoB','Total_TG','ApoA1'); bx<-paste0('bx_',terms); sx<-paste0('sx_',terms)
 x<-as.matrix(d[,bx]); s<-as.matrix(d[,sx]); stopifnot(nrow(x)>5,all(is.finite(x)),all(is.finite(s)),all(s>0),qr(x)$rank==4,all(is.finite(d$by)),all(d$sy>0))
 for(cut in c(.25,.5,1)){
  hits<-Filter(function(z)identical(z$cohort,'EstBB')&&identical(z$target,t)&&abs(as.numeric(z$cut)-cut)<1e-9,cov$matrices)
  stopifnot(length(hits)==1,identical(unlist(hits[[1]]$traits),terms))
  m<-do.call(rbind,lapply(hits[[1]]$matrix,unlist)); stopifnot(identical(dim(m),c(4L,4L)),all(is.finite(m)),max(abs(m-t(m)))<1e-10,max(abs(diag(m)-1))<1e-10); ev<-eigen(m,symmetric=TRUE,only.values=TRUE)$values
  if(min(ev)<=1e-10){rows[[length(rows)+1]]<-list(trait=t,cut=cut,n=nrow(x),min_eigen=min(ev),state='nonpositive_covariance_skip',F=NULL); next}
  inp<-format_mvmr(x,d$by,s,d$sy,RSID=seq_len(nrow(x))); cv<-phenocov_mvmr(m,s)
  invisible(capture.output(F<-strength_mvmr(inp,gencov=cv)))
  v<-as.numeric(F[1,]); stopifnot(length(v)==4,all(is.finite(v)))
  rows[[length(rows)+1]]<-list(trait=t,cut=cut,n=nrow(x),min_eigen=min(ev),state=if(min(v)<10)'weak_conditional_F' else 'conditionally_strong_F',F=setNames(as.list(v),terms))
 }
}
jsonlite::write_json(list(scope='four-exposure technical and conditional-F admission, EAS LD pending',rows=rows),file.path(root,'four_exposure_admission.json'),pretty=TRUE,auto_unbox=TRUE,digits=16)
cat('admission rows=',length(rows),'\n')


