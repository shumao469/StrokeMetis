args<-commandArgs(trailingOnly=TRUE);folder<-args[1]
d<-read.csv(file.path(folder,'R_input.csv'));e<-read.csv(file.path(folder,'estimate.csv'))
stopifnot(nrow(d)>0,all(is.finite(as.matrix(d))),all(d$sy>0))
w<-1/d$sy^2
fit<-lm(by~0+bx,data=d,weights=w)
b<-unname(coef(fit)[1]);Q<-sum(w*resid(fit)^2)
scale<-if(nrow(d)>1)max(1,Q/(nrow(d)-1)) else 1
se<-sqrt(scale/sum(w*d$bx^2));p<-2*pnorm(-abs(b/se))
err<-max(abs(c(b,se,p)-c(e$beta,e$se,e$p)))
stopifnot(err<1e-7)
write.csv(data.frame(n_iv=nrow(d),beta_R=b,se_R=se,p_R=p,max_error=err),file.path(folder,'R_crosscheck.csv'),row.names=FALSE)
cat('INDEPENDENT_R_IVW_PASS',nrow(d),err,'\n')
