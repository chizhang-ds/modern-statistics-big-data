library(mclust);library(prabclus)
x <- read.table("stars5000.dat",header=TRUE); z <- as.matrix(scale(x,apply(x,2,median),apply(x,2,mad)))
V<-hypvol(z,reciprocal=TRUE); o<-list(); n<-5000; st<-readRDS("work/starts.rds")
for(k in c(10,20)){ nz<-NNclean(z,k)$z==0|sqrt(rowSums(z^2))>100; y<-z[!nz,]
 cat("== k",k,"init",sum(nz),"\n"); print(round(apply(abs(z[nz,]),2,median),2))
 for(G in 2:13) for(s in c("km","gm","mc")){
  set.seed(50+G); cl<-switch(s,km=kmeans(y,G,nstart=30,iter.max=200)$cluster, gm=as.integer(factor(st[[G]]$gm[!nz])),
    mc={m<-suppressWarnings(Mclust(y,G=G,modelNames="VVV",verbose=FALSE)); if(is.null(m)) NULL else m$classification})
  if(is.null(cl)||max(cl)<G) next
  Z<-matrix(0,n,G+1); Z[nz,G+1]<-1; Z[cbind(which(!nz),cl)]<-1
  f<-try(suppressWarnings(me(z,"VVV",Z,Vinv=V,control=emControl(tol=c(1e-5,1e-5)))),silent=TRUE)
  if(inherits(f,"try-error")||is.na(f$loglik)){cat(G,s,"NA\n");next}
  f$bic<-bic("VVV",f$loglik,n,6,G,noise=TRUE); m<-map(f$z)
  cat(G,s,round(f$bic),round(f$loglik),"pro0",round(f$parameters$pro[G+1],4),"nn",sum(m==G+1),"sizes",tabulate(m,G),"\n"); o[[paste(k,G,s)]]<-f}
}
saveRDS(o,"work/noise.rds")
