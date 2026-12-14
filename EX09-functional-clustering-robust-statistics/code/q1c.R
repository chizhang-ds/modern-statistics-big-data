suppressMessages({library(fda);library(funFEM);library(mclust)}); phonemes1000 <- read.table("phonemes1000.dat",header=TRUE); b<-create.bspline.basis(c(1,256),nbasis=40); fdph<-Data2fd(1:256,t(as.matrix(phonemes1000[,1:256])),basisobj=b); pc<-pca.fd(fdph,nharm=10); save(fdph,pc,b,file="work/fd.RData")
phonemes1000 <- read.table("phonemes1000.dat",header=TRUE); cl <- phonemes1000[,257]
femmodels <- c("DkBk","DkB","DBk","DB","AkjBk","AkjB","AkBk","AkB","AjBk","AjB","ABk","AB")
K<-2:10; bic<-array(NA,c(12,10,3),dimnames=list(femmodels,1:10,1:3)); best<-list()
t0<-proc.time()
for(i in 1:12) for(s in 1:3){ set.seed(100*i+s); r<-try(funFEM(fdph,model=femmodels[i],K=K),silent=TRUE); if(inherits(r,"try-error")) next
 a<-r$allCriterions; bic[i,a$K,s]<-a$bic
 if(is.null(best[[femmodels[i]]])||r$bic>best[[femmodels[i]]]$bic) best[[femmodels[i]]]<-r }
print(proc.time()-t0)
mb<-apply(bic,c(1,2),max,na.rm=TRUE); mb[!is.finite(mb)]<-NA; print(round(mb[,2:10]))
bb<-sapply(best,function(r)c(K=r$K,bic=round(r$bic))); print(bb)
save(bic,best,femmodels,file="work/fem.RData")
