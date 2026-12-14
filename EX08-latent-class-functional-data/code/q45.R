library(splines); library(fda)
# Q3
cat("Q3a",2^5*3^3*5^2-1," Q3b",3+4*(5*1+3*2+2*4),"\n")
# Q4 check against splineDesign
B<-function(x) ifelse(x<=1|x>=4,0,ifelse(x<2,2/3*(x-1)^2,ifelse(x<3,1-4/3*(x-2.5)^2,2/3*(4-x)^2)))
xx<-seq(0.5,4.5,by=.001); sd<-splineDesign(knots=1:4,x=xx,ord=3,outer.ok=TRUE)[,1]
cat("max diff to splineDesign*4/3",max(abs(B(xx)-4/3*sd)),"max",max(B(xx)),xx[which.max(B(xx))],"\n")
d<-function(f,x,h=1e-6)(f(x+h)-f(x-h))/(2*h); cat("deriv at knots",d(B,1+1e-4),d(B,2-1e-5),d(B,2+1e-5),d(B,3-1e-5),d(B,3+1e-5),d(B,4-1e-4),"\n")
pdf("fig_bspline.pdf",6,2.1); par(mar=c(3.5,3.5,.5,.5),mgp=c(2.2,.7,0),cex=.85); x<-seq(0,5,by=.01); plot(x,B(x),type="l",lwd=2,xlab="x",ylab="B(x)"); abline(v=1:4,lty=3,col="grey50"); dev.off()
# Q5
covid21 <- read.table("covid2021.dat"); covid21v <- as.matrix(covid21[,5:559]); print(covid21[c(79,69,164),1:2])
bbasis <- create.bspline.basis(c(1,555),nbasis=100)
fdcovid <- Data2fd(1:555,y=t(covid21v),basisobj=bbasis); mcovid<-mean.fd(fdcovid)
covidpca <- pca.fd(fdcovid, nharm = 5); print(round(covidpca$varprop,3))
covidpcaapprox <- covidpca$harmonics
covidpcaapprox$coefs <- sapply(1:179,function(i) covidpca$harmonics$coefs %*% covidpca$scores[i,]+mcovid$coefs)
fit1<-eval.fd(1:555,fdcovid); fit2<-eval.fd(1:555,covidpcaapprox)
R1<-t(covid21v)-fit1; R2<-t(covid21v)-fit2
ids<-c(79,69,164); nm<-c("Italy","Haiti","USA")
for(k in 1:3){i<-ids[k]; y<-covid21v[i,]; cat(nm[k],"maxY",round(max(y),3),"RMS1",round(sqrt(mean(R1[,i]^2)),4),"RMS2",round(sqrt(mean(R2[,i]^2)),4),"lag1 acf1",round(acf(R1[,i],plot=FALSE)$acf[2],2),"acf2",round(acf(R2[,i],plot=FALSE)$acf[2],2),"lag7 acf1",round(acf(R1[,i],plot=FALSE,lag.max=8)$acf[8],2),
 "cor(|r1|,fit)",round(cor(abs(R1[,i]),fit1[,i]),2),"cor(|r2|,y)",round(cor(abs(R2[,i]),y),2),"min fit2",round(min(fit2[,i]),3),"negfit2 days",sum(fit2[,i]<0),"zeros",sum(y==0),"range r1",round(range(R1[,i]),3),"range r2",round(range(R2[,i]),3),"\n")}
# where are biggest residuals for each
for(k in 1:3){i<-ids[k]; cat(nm[k],"top|r1| days",order(-abs(R1[,i]))[1:5],"  top|r2| days",order(-abs(R2[,i]))[1:5],"\n")}
dates<-seq(as.Date("2020-04-01"),by="day",length.out=555)
png("fig_resid.png",2100,1300,res=210); par(mfrow=c(2,3),mar=c(3.4,3.6,2,.5),mgp=c(2.2,.7,0))
for(m in 1:2) for(k in 1:3){i<-ids[k]; r<-list(R1,R2)[[m]][,i]; plot(1:555,r,pch=20,cex=.35,xlab="Day (1 = 1 April 2020)",ylab="Residual",main=paste0(nm[k],c(", B-splines p = 100",", 5 PCs")[m]),cex.main=1); abline(h=0,col="grey50")}
dev.off()
png("fig_fit.png",2100,700,res=210); par(mfrow=c(1,3),mar=c(3.4,3.6,2,.5),mgp=c(2.2,.7,0))
for(k in 1:3){i<-ids[k]; plot(1:555,covid21v[i,],pch=20,cex=.3,col="grey40",xlab="Day",ylab="New cases per week / 1000",main=nm[k],cex.main=1); lines(1:555,fit1[,i],col="#1f77a4",lwd=1.2); lines(1:555,fit2[,i],col="#d95f32",lwd=1.2)}; legend("topleft",c("B-splines","5 PCs"),col=c("#1f77a4","#d95f32"),lwd=1.5,bty="n"); dev.off()
cat("Haiti weekly structure: sd of y",sd(covid21v[69,]),"\n"); print(round(covid21v[69,200:230],3))
