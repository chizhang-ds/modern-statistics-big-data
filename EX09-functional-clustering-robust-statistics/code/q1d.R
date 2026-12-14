suppressMessages({library(fda);library(funFEM);library(mclust);library(cluster)}); load("work/fd.RData"); load("work/fem.RData")
phonemes1000 <- read.table("phonemes1000.dat",header=TRUE); cl <- phonemes1000[,257]
for(m in c("DkBk","AkjBk")){r<-best[[m]]; cat("==",m,"K",r$K,"bic",r$bic,"nbprm",r$nbprm,"ARI",adjustedRandIndex(r$cls,cl),"\n"); print(table(r$cls,cl)); cat("max post <.9:",mean(apply(r$P,1,max)<.9),"\n")}
# forced K=5 with the best model types
for(m in c("AkjBk","DkBk")){ bb<-NULL; nf<-0; for(s in 1:10){set.seed(s); r<-try(funFEM(fdph,model=m,K=5),silent=TRUE); if(inherits(r,"try-error")) nf<-nf+1; if(!inherits(r,"try-error")&&(is.null(bb)||r$bic>bb$bic)) bb<-r}; cat("fails",nf,"\n"); if(is.null(bb)) next; cat("== K=5",m,"bic",bb$bic,"ARI",adjustedRandIndex(bb$cls,cl),"\n"); print(table(bb$cls,cl)); assign(paste0("k5",m),bb)}
# Alternative: Gaussian mixture on FPC scores
sc<-pc$scores
for(J in c(3,5,10)){ set.seed(1); m<-Mclust(sc[,1:J],G=1:10,verbose=FALSE); cat("Mclust J",J,m$modelName,m$G,"ARI",round(adjustedRandIndex(m$classification,cl),3),"\n"); m5<-Mclust(sc[,1:J],G=5,verbose=FALSE); cat("   G=5",m5$modelName,"ARI",round(adjustedRandIndex(m5$classification,cl),3),"\n")}
set.seed(1); km<-kmeans(sc[,1:5],5,nstart=50); cat("kmeans5 on 5 PCs ARI",adjustedRandIndex(km$cluster,cl),"\n")
save(list=ls(pattern="^k5"),file="work/k5.RData")
