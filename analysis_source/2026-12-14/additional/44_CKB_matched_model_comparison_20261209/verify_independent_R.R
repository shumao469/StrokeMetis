root <- '/mnt/h/卒中血液代谢/StrokeMetis_Contrast_20261202/43_CKB_I63_candidate_MR_20261209'
out <- '/mnt/h/卒中血液代谢/StrokeMetis_Contrast_20261202/44_CKB_matched_model_comparison_20261209'
tab <- read.csv(file.path(out,'matched_univ_mvivw_qhet.csv'), check.names=FALSE)
for (i in seq_len(nrow(tab))) {
 trait <- tab$trait[i]
 d <- read.csv(file.path(root,'inputs',paste0(trait,'_EstBB_to_CKB_I63.csv')),check.names=FALSE)
 X <- as.matrix(d[,paste0('bx_',c(trait,'ApoB','Total_TG'))]); y <- d$by; w <- 1/d$sy^2
 for (k in c(1,3)) {
  xx <- X[,seq_len(k),drop=FALSE]; f <- lm.wfit(xx,y,w); q <- sum(w*f$residuals^2); v <- solve(crossprod(xx,w*xx))*max(1,q/(nrow(xx)-k)); se <- sqrt(diag(v))[1]; beta <- f$coefficients[1]
  reference_beta <- if(k==1) tab$univ_ivw_beta[i] else tab$mvivw_beta[i]
  reference_se <- if(k==1) tab$univ_ivw_se[i] else tab$mvivw_se[i]
  if(abs(beta-reference_beta)>1e-10 || abs(se-reference_se)>1e-10)stop(paste('R independent check failed',trait,k))
 }
}
writeLines(c('PASS: independent R lm.wfit coefficients and multiplicative random-effects SE match Python for all 18 models.',paste('R version:',R.version.string)),file.path(out,'independent_R_verification.txt'))
cat('PASS 18 model coefficients and SE\n')
