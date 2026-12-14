suppressMessages({library(fpc)}); load("work/q1.RData")
pal<-c("#1f77a4","#d95f32","#3a9c6a","#8d62a8","#c9a227","#555555","#c2417c","#5fb3c9")
ref<-L$polca; mc<-function(cl){tb<-table(cl,ref); co<-rep(NA,nrow(tb)); while(sum(!is.na(co))<min(3,nrow(tb))){w<-which(tb==max(tb),arr.ind=TRUE)[1,];co[w[1]]<-w[2];tb[w[1],]<- -1;tb[,w[2]]<- -1}; co[is.na(co)]<-3+seq_len(sum(is.na(co))); co[cl]}
X<-mds$points; set.seed(1); o<-sample(nrow(X)); X<-X+matrix(rnorm(length(X),0,.004),ncol=2)
tt<-c(polca="(a) poLCA, K = 3",flex3="(b) flexmixedruns, K = 3",pamSM="(c) PAM, simple matching",pamGower="(c) PAM, Gower (ordinal)",flexBIC="(d) flexmixedruns, BIC: K = 8",flex14="(e) with AGE, EDUC, BIC: K = 7")
png("fig_mds.png",2100,1400,res=210); par(mfrow=c(2,3),mar=c(3.4,3.4,2,.5),mgp=c(2.1,.7,0))
for(n in names(L)){co<-mc(L[[n]]); plot(X[o,],col=pal[co[o]],pch=20,cex=.35,xlab="MDS 1",ylab="MDS 2",main=tt[n],cex.main=1,asp=1)}; dev.off()
