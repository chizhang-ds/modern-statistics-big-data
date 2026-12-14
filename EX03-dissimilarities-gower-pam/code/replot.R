library(cluster)
z<-readRDS('work/computed.rds');y<-z$mds$points;cl<-z$pam$clustering
cols<-c('#793AC1','#EC4D89','#13988D');syms<-c(16,17,15)
for(coloured in c(FALSE,TRUE)){
 pdf(if(coloured)'work/figures/election_clusters.pdf' else 'work/figures/election_mds.pdf',width=7.2,height=3.6,family='Times',pointsize=10)
 par(mfrow=c(1,2),mar=c(4,4,2,1))
 for(zoom in c(FALSE,TRUE)){
  plot(y,asp=1,pch=if(coloured)syms[cl] else 16,cex=.4,col=adjustcolor(if(coloured)cols[cl] else '#444444',.55),xlab='MDS 1',ylab='MDS 2',main=if(zoom)'Central region' else 'All 1,785 observations',xlim=if(zoom)c(-.5,.55) else NULL,ylim=if(zoom)c(-.38,.57) else NULL)
  if(coloured)points(y[z$pam$id.med,],pch=4,cex=1.3,lwd=1.5)
  if(!zoom)text(y[1714,1],y[1714,2],labels='1714',pos=4,cex=.7)
  if(coloured && zoom)legend('topright',legend=paste0('C',1:3),col=cols,pch=syms,bty='n',cex=.8)
 }
 dev.off()
}
