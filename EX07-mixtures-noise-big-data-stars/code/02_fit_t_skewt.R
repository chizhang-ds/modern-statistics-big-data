suppressMessages({library(teigen);library(mixture);library(mixsmsn)})
x <- read.table("stars5000.dat",header=TRUE); z <- scale(x,apply(x,2,median),apply(x,2,mad)); z<-matrix(z,5000,6,dimnames=list(NULL,names(x)))
a<-commandArgs(TRUE); m<-a[1]; G<-as.integer(a[2]); s<-a[3]; cl<-readRDS("work/starts.rds")[[G]][[s]]; n<-5000
out<-sprintf("work/fit/%s_%d_%s.rds",m,G,s); if(file.exists(out)) quit()
ini<-list(); ini[[G]]<-cl
tm<-system.time(f<-try(switch(m,
 t=teigen(z,Gs=G,models="UUUU",init=ini,scale=FALSE,verbose=FALSE),
 tc=teigen(z,Gs=G,models="UUUC",init=ini,scale=FALSE,verbose=FALSE),
 st=stpcm(z,G=G,mnames="VVV",start=diag(G)[cl,,drop=FALSE],nmax=1000),
 sn=smsn.mmix(z,nu=3,mu=lapply(1:G,function(k)colMeans(z[cl==k,,drop=FALSE])),Sigma=lapply(1:G,function(k)cov(z[cl==k,,drop=FALSE])),shape=lapply(1:G,function(k)sign(apply(z[cl==k,],2,function(v)mean((v-mean(v))^3)))),pii=as.numeric(table(cl)/n),g=G,get.init=FALSE,group=TRUE,family="Skew.normal",error=1e-4,iter.max=100)),silent=TRUE))[3]
if(inherits(f,"try-error")) {cat(m,G,s,"FAIL",tm,substr(f,1,90),"\n");quit()}
r<-switch(m,t=,tc=c(f$bic,f$logl,f$iter),st=c(f$best_model$BIC,tail(f$best_model$loglik,1),length(f$best_model$loglik),f$best_model$status),sn=c(-f$bic,f$logLik,f$iter))
cc<-switch(m,t=,tc=f$classification,st=f$map,sn=f$group)
df<-try(round(unlist(f$parameters$df),1),silent=TRUE)
cat(m,G,s,round(tm,1),unlist(r),"| sizes",tabulate(cc,G),if(m=="t")c("df",df),"\n")
saveRDS(list(f=f,time=tm,cl=cc,bic=as.numeric(r[1]),ll=as.numeric(r[2])),out)
