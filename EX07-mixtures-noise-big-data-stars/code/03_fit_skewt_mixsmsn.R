suppressMessages(library(mixsmsn))
x <- read.table("stars5000.dat",header=TRUE); z <- scale(x,apply(x,2,median),apply(x,2,mad)); z<-matrix(z,5000,6,dimnames=list(NULL,names(x)))
a<-commandArgs(TRUE); G<-as.integer(a[1]); s<-a[2]; cl<-readRDS("work/starts.rds")[[G]][[s]]
tm<-system.time(f<-try(smsn.mmix(z,nu=4,mu=lapply(1:G,function(k)colMeans(z[cl==k,])),Sigma=lapply(1:G,function(k)cov(z[cl==k,])),shape=lapply(1:G,function(k)sign(apply(z[cl==k,],2,function(v)mean((v-mean(v))^3)))),pii={p<-as.numeric(table(cl)/5000);c(p[-G],1-sum(p[-G]))},g=G,get.init=FALSE,group=TRUE,family="Skew.t",error=2e-5,iter.max=200),silent=TRUE))
if(inherits(f,"try-error")) {cat("mst",G,s,"FAIL",tm[1],substr(f,1,90),"\n");quit()}
cat("mst",G,s,round(tm[c(1,3)],0),-f$bic,f$logLik,f$iter,f$nu,"| sizes",tabulate(f$group,G),"\n")
saveRDS(list(f=f,time=tm[3],cl=f$group,bic=-f$bic,ll=f$logLik),sprintf("work/fit/mst_%d_%s.rds",G,s))
