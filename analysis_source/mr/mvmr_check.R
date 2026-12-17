args<-commandArgs(trailingOnly=TRUE);folder<-args[1]
e<-read.csv(file.path(folder,'expected.csv'));checks<-list()
for(id in unique(e$id)){
 d<-read.csv(file.path(folder,paste0(id,'.csv')));X<-as.matrix(d[,grep('^bx_',names(d)),drop=FALSE]);S<-as.matrix(d[,grep('^sx_',names(d)),drop=FALSE]);w<-1/d$sy^2
 b<-lm.wfit(X,d$by,w)$coefficients;Q<-sum(w*(d$by-X%*%b)^2)
 covariance<-solve(crossprod(X,X*w));scale<-max(1,Q/(nrow(X)-ncol(X)));se<-sqrt(diag(covariance)*scale)
 F0<-sapply(seq_len(ncol(X)),function(j){
  if(ncol(X)==1)return(mean((X[,j]/S[,j])^2))
  other<-setdiff(seq_len(ncol(X)),j);delta<-qr.solve(X[,other,drop=FALSE],X[,j]);contrast<-rep(0,ncol(X));contrast[j]<--1;contrast[other]<-delta
  mean((X[,j]-X[,other,drop=FALSE]%*%delta)^2/rowSums((S*rep(contrast,each=nrow(S)))^2))
 })
 z<-e[e$id==id,];z<-z[match(sub('^bx_','',colnames(X)),z$term),]
 err<-max(abs(c(b,se,F0)-c(z$beta,z$se,z$F0)));stopifnot(is.finite(err),err<1e-7)
 checks[[length(checks)+1]]<-data.frame(id=id,max_error=err)
}
write.csv(do.call(rbind,checks),file.path(folder,'R_crosschecks.csv'),row.names=FALSE)
cat('MVMR_AND_CONDITIONAL_F_R_PASS',length(checks),'\n')
