library(mclust)
library(cluster)
set.seed(61114)
glass <- read.table('inputs/glass.dat.txt',header=TRUE)
wdbc <- read.csv('inputs/wdbc.data.txt',header=FALSE)
x <- as.matrix(wdbc[,3:12]); y <- factor(wdbc[,2])
stopifnot(nrow(glass)==214,ncol(glass)==9,nrow(x)==569,ncol(x)==10,all(table(y)==c(357,212)),!anyNA(x),!anyNA(glass))
z <- scale(glass); dg<-dist(z)
gmix <- Mclust(z,G=1:9,verbose=FALSE)
gpam <- lapply(2:10,function(k)pam(z,k)); gward <- hclust(dg,'ward.D2')
gtab<-data.frame(K=2:10,PAM=sapply(gpam,function(p)p$silinfo$avg.width),Ward=sapply(2:10,function(k)mean(silhouette(cutree(gward,k),dg)[,3])))
cat('GLASS\n');print(summary(gmix));print(gtab);print(table(gmix$classification));cat('GMM ASW',mean(silhouette(gmix$classification,dg)[,3]),'\n');print(colSums(glass==0));print(range(rowSums(glass[,-1])));print(which(duplicated(glass)))
forms<-list(raw=x,standardised=scale(x),sqrt=sqrt(x),sqrt_standardised=scale(sqrt(x)))
res<-list(); fits<-list()
add<-function(name,prep,k,cl,bic=NA){id<-paste(name,prep,k,sep='|');res[[id]]<<-data.frame(id=id,method=name,prep=prep,K=k,ARI=adjustedRandIndex(cl,y),BIC=bic);fits[[id]]<<-cl}
for(prep in names(forms)) {
 xx<-forms[[prep]]; dd<-dist(xx)
 for(k in 2:6){
  km<-kmeans(xx,k,nstart=100,iter.max=100);add('k-means',prep,k,km$cluster)
  pp<-pam(xx,k); add('PAM',prep,k,pp$clustering)
 }
 for(m in c('ward.D2','complete','average','single')){hc<-hclust(dd,m);for(k in 2:6)add(m,prep,k,cutree(hc,k))}
 for(m in mclust.options('emModelNames'))for(k in 2:6){
  fit<-try(suppressWarnings(Mclust(xx,G=k,modelNames=m,verbose=FALSE)),silent=TRUE)
  if(!inherits(fit,'try-error')&&!is.null(fit$classification))add(paste0('GMM-',m),prep,k,fit$classification,fit$bic)
 }
 cat('DONE',prep,'\n')
}
results<-do.call(rbind,res);results<-results[order(-results$ARI),];print(head(results,20));write.csv(results,'output/search_results.csv',row.names=FALSE)
save(glass,wdbc,x,y,z,dg,gmix,gpam,gward,gtab,forms,results,fits,file='output/analysis.RData')
