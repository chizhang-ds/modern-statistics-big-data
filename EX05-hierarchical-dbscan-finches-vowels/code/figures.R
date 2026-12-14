library(cluster); library(dbscan)
load('tmp/pdfs/results.RData')
pal <- c('#0072B2','#D55E00','#009E73','#CC79A7','#E69F00','#56B4E9','#332288','#999933','#882255')
si <- silhouette(p$clustering,d)
cat('Negative PAM',sum(si[,3]<0),'\n');print(aggregate(si[,3],list(si[,1]),function(a)c(negative=sum(a<0),mean=mean(a))))
cat('Ward means\n');print(round(aggregate(x,list(w),mean),2))
pdf('tmp/pdfs/finch_selection.pdf',width=7.4,height=3.3)
par(mfrow=c(1,2),mar=c(4,4,2,1),mgp=c(2.3,.7,0),cex=.85)
plot(ks,a,type='b',pch=16,col=pal[1],xlab='Number of clusters K',ylab='Average silhouette width',ylim=range(c(a,wa)),main='Cluster-number selection')
lines(ks,wa,type='b',pch=17,col=pal[2]);legend('topright',c('PAM','Ward'),col=pal[1:2],pch=c(16,17),lty=1,bty='n')
vals <- c(sort(si[si[,1]==1,3]),rep(NA,12),sort(si[si[,1]==2,3]))
barplot(vals,horiz=TRUE,space=0,border=NA,col=c(rep(pal[1],229),rep('white',12),rep(pal[2],233)),xlim=c(-.3,.8),axes=FALSE,xlab='Silhouette width',main='PAM, K = 2')
axis(1);axis(2,at=c(114.5,357.5),labels=c('1 (229)','2 (233)'),las=1,cex.axis=.75);abline(v=0,col='grey40');box()
dev.off()
pdf('tmp/pdfs/finch_data.pdf',width=7.4,height=5.9)
par(mfrow=c(2,2),mar=c(4,4,2,1),mgp=c(2.3,.7,0),cex=.85)
for(lab in list(p$clustering,w)){
 title <- if(length(unique(lab))==2) 'PAM, K = 2' else 'Ward, K = 4'
 plot(pc$x[,1:2],col=pal[lab],pch=16,cex=.55,xlab='PC1 (76.1%)',ylab='PC2 (11.8%)',main=title,asp=1)
 legend('topright',paste('Cluster',sort(unique(lab))),col=pal[sort(unique(lab))],pch=16,bty='n',cex=.75)
 plot(x$WingL,x$BeakH,col=pal[lab],pch=16,cex=.55,xlab='Wing length (mm)',ylab='Beak height (mm)',main=title)
}
dev.off()
pdf('tmp/pdfs/vowels.pdf',width=7.4,height=6.0)
par(mfrow=c(2,2),mar=c(4,4,2,1),mgp=c(2.3,.7,0),cex=.85)
plot(sort(kNNdist(v,k=10)),type='l',main='10th-neighbour distances',xlab='Points in increasing distance order',ylab='Distance')
abline(h=c(1.1,1.3,1.5),lty=c(3,2,3),col=c('grey50',pal[2],'grey50'))
for(e in c(1.1,1.3,1.5)){
 b<-dbscan(v,eps=e,minPts=11)$cluster
 cols<-ifelse(b==0,'grey72',pal[pmax(b,1)])
 plot(vp$x[,1:2],pch=ifelse(b==0,4,16),col=cols,cex=.55,xlab='PC1 (35.3%)',ylab='PC2 (21.2%)',main=paste('eps =',e,'; minPts = 11'))
 legend('topright',c('Noise',paste('Cluster',1:max(b))),col=c('grey55',pal[1:max(b)]),pch=c(4,rep(16,max(b))),bty='n',cex=.65,ncol=if(max(b)>4)2 else 1)
}
dev.off()
# Confirm every reported parameter result using the package.
for(i in seq_len(nrow(grid))){b<-dbscan(v,eps=grid$eps[i],minPts=grid$minPts[i])$cluster;stopifnot(max(b)==grid$K[i],sum(b==0)==grid$noise[i])}
cat('Package confirmed all 45 parameter settings.\n');print(packageVersion('dbscan'));print(packageVersion('cluster'));print(R.version.string)
