suppressMessages(library(fda))
phonemes1000 <- read.table("phonemes1000.dat",header=TRUE); phonemes256 <- as.matrix(phonemes1000[,1:256]); cl <- phonemes1000[,257]
tt <- 1:256
for(p in c(10,15,20,25,30,40,50,60,80,100,150)){ b<-create.bspline.basis(c(1,256),nbasis=p); fd<-Data2fd(tt,t(phonemes256),basisobj=b); R<-t(phonemes256)-eval.fd(tt,fd)
 cat(p,"RMS",round(sqrt(mean(R^2)),3)," RMS first 40 freq",round(sqrt(mean(R[1:40,]^2)),3)," lag1 acf of resid",round(mean(sapply(1:1000,function(i)cor(R[-1,i],R[-256,i]))),3),"\n")}
cat("sd of data",sd(phonemes256),"\n"); cat("first-difference sd (noise proxy)",sd(diff(t(phonemes256)))/sqrt(2),"\n")
print(tapply(1:1000,cl,function(i) i[1:3]))
