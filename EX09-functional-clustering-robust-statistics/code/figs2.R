suppressMessages({library(fda);library(funFEM);library(mclust);library(robustbase)}); load("work/fd.RData"); load("work/fem.RData"); m3<-readRDS("work/m3.rds")
phonemes1000 <- read.table("phonemes1000.dat",header=TRUE); X<-as.matrix(phonemes1000[,1:256]); cl<-phonemes1000[,257]
pal<-c("#1f77a4","#d95f32","#3a9c6a","#8d62a8","#c9a227","#555555","#c2417c","#5fb3c9")
b15<-create.bspline.basis(c(1,256),nbasis=15); fd15<-Data2fd(1:256,t(X),basisobj=b15)
f4<-best[["AkjBk"]]; tc<-as.integer(factor(cl,levels=c("aa","ao","dcl","iy","sh"))); mapc<-function(c){tb<-table(c,tc);co<-rep(NA,nrow(tb));while(sum(!is.na(co))<min(nrow(tb),5)){w<-which(tb==max(tb),arr.ind=TRUE)[1,];co[w[1]]<-w[2];tb[w[1],]<- -1;tb[,w[2]]<- -1};co[is.na(co)]<-5+seq_len(sum(is.na(co)));co[c]}; cf<-mapc(f4$cls)
# Fig 4: cluster mean curves funFEM vs true class means
png("fig_means.png",2100,680,res=200); par(mfrow=c(1,2),mar=c(3.6,3.6,2,.5),mgp=c(2.2,.7,0))
matplot(1:256,(sapply(1:4,function(k)colMeans(X[f4$cls==k,]))),type="l",lty=1,lwd=2,col=pal[sapply(1:4,function(k) cf[f4$cls==k][1])],xlab="Frequency",ylab="Mean log periodogram",main="funFEM cluster means",cex.main=1)
matplot(1:256,(sapply(1:5,function(k)colMeans(X[tc==k,]))),type="l",lty=1,lwd=2,col=pal[1:5],xlab="Frequency",ylab="Mean log periodogram",main="True phoneme means",cex.main=1); legend("topright",c("aa","ao","dcl","iy","sh"),col=pal[1:5],lwd=2,bty="n",cex=.9); dev.off()
# Fig 5: BIC funFEM
mb<-apply(bic,c(1,2),max,na.rm=TRUE); mb[!is.finite(mb)|mb< -2e5]<-NA
pdf("fig_fembic.pdf",6.5,3); par(mar=c(3.6,4.2,.6,.6),mgp=c(2.3,.7,0),las=1,cex=.8); sel<-c("DkBk","AkjBk","AkBk","DBk","AjBk","ABk")
matplot(2:10,t(mb[sel,2:10])/1000,type="b",pch=1:6,lty=1,col=pal[1:6],xlab="Number of clusters K",ylab="BIC / 1000"); legend("bottomright",sel,col=pal[1:6],pch=1:6,lty=1,bty="n",ncol=2); dev.off()
# Fig 6: aircraft diagnostics
data(aircraft); a<-aircraft; set.seed(1); r1<-lmrob(Y~.,data=a); a$lY<-log(a$Y);a$lX3<-log(a$X3);a$lX4<-log(a$X4); set.seed(1); r2<-lmrob(lY~X1+X2+lX3+lX4,data=a)
set.seed(1); mcx<-covMcd(a[,1:4]); rd1<-sqrt(mahalanobis(a[,1:4],mcx$center,mcx$cov)); Z<-cbind(a$X1,a$X2,a$lX3,a$lX4); set.seed(1); mcz<-covMcd(Z); rd2<-sqrt(mahalanobis(Z,mcz$center,mcz$cov))
cat("RD log scale >cut:",which(rd2>sqrt(qchisq(.975,4))),"\n"); print(round(rd2,2))
pdf("fig_air.pdf",7.5,3.3); par(mfrow=c(1,2),mar=c(3.6,3.6,2,.5),mgp=c(2.2,.7,0),cex=.8)
for(k in 1:2){rd<-list(rd1,rd2)[[k]]; r<-list(r1,r2)[[k]]; res<-residuals(r)/r$scale; plot(rd,res,pch=20,xlab="Robust distance of x (MCD)",ylab="Standardised MM residual",xlim=c(0,max(rd)*1.08),main=c("Cost on X1-X4","log cost on X1, X2, log X3, log X4")[k],cex.main=1,ylim=range(c(res,-3,3)))
 abline(h=c(-2.5,2.5),lty=2,col="grey50"); abline(v=sqrt(qchisq(.975,4)),lty=2,col="grey50"); lab<-which(abs(res)>2.5|rd>sqrt(qchisq(.975,4))); text(rd[lab],res[lab],lab,pos=c(4),cex=.85)}
dev.off()
