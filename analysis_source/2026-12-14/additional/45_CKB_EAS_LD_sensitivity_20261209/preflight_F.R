.libPaths(c('/mnt/d/wsl/2026-09-06/target-nature-e-cfc-stroke-you/work/Rlib_stage2',.libPaths()))
base <- '/mnt/h/卒中血液代谢/机制深化_20261102/协方差受控恢复_20261105/followon/code/official_MVMR_0.4.9/R'
for (f in c('format_function.R','strength_mvmr.R','phenocov_mvmr.R')) source(file.path(base,f))
root <- '/mnt/h/卒中血液代谢/StrokeMetis_Contrast_20261202/45_CKB_EAS_LD_sensitivity_20261209'
jobs <- jsonlite::fromJSON(file.path(root,'jobs_all.json'),simplifyVector=FALSE)$jobs
rows <- list()
for(j in jobs){
 d<-read.csv(j$input_csv,check.names=FALSE); terms<-unlist(j$pcor_traits); x<-as.matrix(d[,paste0('bx_',terms),drop=FALSE]); s<-as.matrix(d[,paste0('sx_',terms),drop=FALSE]);m<-do.call(rbind,lapply(j$pcor,unlist));
 stopifnot(qr(x)$rank==length(terms),min(eigen(m,symmetric=TRUE,only.values=TRUE)$values)>1e-10)
 inp<-format_mvmr(x,d$by,s,d$sy,RSID=seq_len(nrow(x)));cv<-phenocov_mvmr(m,s);invisible(capture.output(F<-strength_mvmr(inp,gencov=cv)));v<-as.numeric(F[1,]); stopifnot(length(v)==length(terms),all(is.finite(v)))
 rows[[length(rows)+1]]<-list(job_id=j$job_id,n=nrow(x),terms=terms,F=setNames(as.list(v),terms),min_F=min(v),weak=min(v)<10)
}
jsonlite::write_json(list(status='recomputed_all_conditional_F',n_jobs=length(rows),rows=rows),file.path(root,'admission_F.json'),pretty=TRUE,auto_unbox=TRUE,digits=16)
cat('computed F for',length(rows),'slots\n')
