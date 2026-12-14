suppressMessages(library(mclust))
x <- read.table("stars5000.dat",header=TRUE); z <- scale(x,apply(x,2,median),apply(x,2,mad))
load("work/gauss.RData"); rd<-function(n) readRDS(paste0("work/fit/",n,".rds"))
t9<-rd("t_9_gm")$cl; s7<-rd("mg_7_km")$cl; nm<-readRDS("work/noise_m.rds")$m
pal<-c("#1f77a4","#3a9c6a","#d95f32","#8d62a8","#c9a227","#555555","#c2417c","#5fb3c9","#7a4b2a","#9bbf3b","#e28fb0","#2b4c9b","#b0b0b0","#f2a37e","#1b5e3f","#e0cf4f")
# colours of other clusterings follow the skew-t cluster they overlap most with (one to one)
match_col<-function(cl){tb<-table(cl,s7); co<-rep(NA,nrow(tb)); while(any(tb>=0)&&sum(!is.na(co))<7){w<-which(tb==max(tb),arr.ind=TRUE)[1,]; co[w[1]]<-w[2]; tb[w[1],]<- -1; tb[,w[2]]<- -1}; co[is.na(co)]<-7+seq_len(sum(is.na(co))); pal[co]}
png("fig_pairs.png",1500,1500,res=170); ok<-apply(abs(z),1,max)<8; pairs(z[ok,],pch=20,cex=.1,gap=.3,cex.axis=.8); dev.off()
b<-read.csv("work/best.csv"); gb<-pmax(gm$BIC[1:14,"VVV"],g16$BIC[1:14,1])
f<-list.files("work/fit","^mg_[0-9]+_(gm|hc|km)",full.names=TRUE); M<-do.call(rbind,lapply(f,function(q){o<-readRDS(q);G<-length(o$f$df); e<-if(G<2) 1 else min(sapply(1:G,function(j)min(eigen(o$f$Sigma[,,j])$values))); data.frame(G=G,bic=o$bic,e=e)})); M<-M[M$G>1,]
best<-sapply(split(M,M$G),function(q)max(q$bic)); sg<-sapply(split(M,M$G),function(q)q$e[which.max(q$bic)]<2e-5); ok2<-sapply(split(M,M$G),function(q)max(c(-Inf,q$bic[q$e>=2e-5])))
print(rbind(best,ok2)); tt<-sapply(2:12,function(G) max(b$bic[b$m%in%c("t","tc")&b$G==G]))
print(round(tt))
pdf("fig_bic.pdf",7,3.1); par(mar=c(4,4.2,.6,.6),las=1,cex=.85); plot(2:14,gb[2:14]/1000,type="b",pch=20,col=pal[1],xlab="Number of components G",ylab="BIC / 1000",ylim=c(-62,-51.3),xlim=c(2,14))
lines(2:12,tt/1000,type="b",pch=17,col=pal[3]); G<-as.integer(names(best)); lines(G,best/1000,type="l",col=pal[2]); points(G,best/1000,col=pal[2],pch=ifelse(sg,0,15))
q<-b[b$m=="mst",]; lines(q$G,q$bic/1000,type="b",pch=4,lty=2,col=pal[4])
legend("bottomright",c("Gaussian VVV","t (teigen)","skew-t (MGHM)","skew-t (MGHM), nearly singular component","skew-t (mixsmsn)"),col=pal[c(1,3,2,2,4)],pch=c(20,17,15,0,4),lty=c(1,1,1,0,2),bty="n"); dev.off()
cg<-match_col(gm$classification); ct<-match_col(t9); cs<-pal[1:7]
png("fig_compare.png",2100,1350,res=220); par(mfrow=c(2,3),mar=c(3.6,3.6,2,.6),mgp=c(2.2,.7,0)); set.seed(1); o<-sample(5000)
for(a in list(c(5,3),c(6,3))) for(k in 1:3){cl<-list(gm$classification,t9,s7)[[k]];co<-list(cg,ct,cs)[[k]]; plot(z[o,a[1]],z[o,a[2]],pch=20,cex=.25,col=co[cl[o]],xlim=c(-3,3),ylim=c(-3,3),xlab=colnames(z)[a[1]],ylab=colnames(z)[a[2]],main=c("Gaussian mixture, G = 14","t mixture, G = 9","Skew-t mixture, G = 7")[k],cex.main=1)}; dev.off()
png("fig_best.png",1500,1500,res=170); pairs(z[o,][ok[o],],pch=20,cex=.12,col=cs[s7[o][ok[o]]],gap=.3,cex.axis=.8,oma=c(5.2,2,1,2)); par(xpd=NA); legend("bottom",legend=1:7,col=cs,pch=20,pt.cex=1.4,ncol=7,bty="n",inset=-.02); dev.off()
png("fig_noise.png",2100,1250,res=200); par(mfrow=c(2,2),mar=c(3.7,3.7,2,.6),mgp=c(2.3,.7,0)); ns<-nm==13; cn<-c(match_col(ifelse(ns,1,nm)),"black")
cn<-pal[c(7,8,5,2,9,6,1,10,11,12,4,3)]
pc<-function(i,j,lx,ly,main){plot(z[,i],z[,j],type="n",xlab=colnames(z)[i],ylab=colnames(z)[j],main=main,xlim=lx,ylim=ly,cex.main=1); points(z[!ns,i],z[!ns,j],pch=20,cex=.25,col=cn[nm[!ns]]); points(z[ns,i],z[ns,j],pch=4,cex=1,lwd=1.3)}
pc(2,4,range(z[,2]),range(z[,4]),"full range"); plot(x$casn,x$cacont,pch=20,cex=.25,col=cn[pmin(nm,12)],xlab="casn",ylab="cacont",main="original scale, with line cacont = casn",cex.main=1); abline(0,1,lty=2,col="grey50"); points(x$casn[ns],x$cacont[ns],pch=4,lwd=1.3)
pc(6,3,c(-3,3),c(-3,3),"main part"); pc(5,3,c(-3,3),c(-3,3),"main part"); dev.off()
cat("over 8:",sum(!ok),"\n")
