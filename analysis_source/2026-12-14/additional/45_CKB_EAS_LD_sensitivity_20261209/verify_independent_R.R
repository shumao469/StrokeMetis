root<-'/mnt/h/卒中血液代谢/StrokeMetis_Contrast_20261202/45_CKB_EAS_LD_sensitivity_20261209'
src<-'/mnt/h/卒中血液代谢/StrokeMetis_Contrast_20261202/44_CKB_EAS_LD_audit_20261209/EAS_r2_0p01_exposure_priority'
tab<-read.csv(file.path(root,'matched_ivw_comparison.csv'),check.names=FALSE)
for(i in seq_len(nrow(tab))){
 g<-strsplit(tab$group[i],':',fixed=TRUE)[[1]];kind<-g[1];trait<-g[2];d<-read.csv(file.path(src,paste0(kind,'__',trait,'.csv')),check.names=FALSE);names<-c(trait,'ApoB','Total_TG',if(kind=='four')'ApoA1');X<-as.matrix(d[,paste0('bx_',names)]);y<-d$by;w<-1/d$sy^2
 for(k in c(1,ncol(X))){xx<-X[,seq_len(k),drop=FALSE];f<-lm.wfit(xx,y,w);Q<-sum(w*f$residuals^2);se<-sqrt(diag(solve(crossprod(xx,w*xx))*max(1,Q/(nrow(xx)-k))))[1]; refb<-if(k==1)tab$univ_beta[i] else tab$adjusted_beta[i];refs<-if(k==1)tab$univ_se[i] else tab$adjusted_se[i];stopifnot(abs(refb-f$coefficients[1])<1e-10,abs(refs-se)<1e-10)}
}
writeLines(c(paste('PASS independent R lm.wfit coefficients and SE for',2*nrow(tab),'models'),R.version.string),file.path(root,'independent_R_verification.txt'))
