suppressMessages({library(fda);library(funFEM);library(mclust)})
phonemes1000 <- read.table("phonemes1000.dat",header=TRUE); phonemes256 <- as.matrix(phonemes1000[,1:256]); cl <- phonemes1000[,257]
b<-create.bspline.basis(c(1,256),nbasis=40); fdph<-Data2fd(1:256,t(phonemes256),basisobj=b)
pc<-pca.fd(fdph,nharm=10); print(round(pc$varprop,3)); print(round(cumsum(pc$varprop),3))
set.seed(1); t1<-system.time(r<-funFEM(fdph,K=5,model="AkjBk")); print(t1); print(c(r$K,r$bic)); print(table(r$cls,cl))
set.seed(1); t2<-system.time(r2<-funFEM(fdph,K=2:8,model="AkjBk")); print(t2); print(round(r2$allCriterions,1)); print(r2$K)
save(fdph,pc,b,file="work/fd.RData")
