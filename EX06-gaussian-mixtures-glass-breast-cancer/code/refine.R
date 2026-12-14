library(mclust);library(cluster);load('output/analysis.RData');set.seed(61115)
for(pow in c(.25,.75))for(sc in c(FALSE,TRUE)){
 prep<-paste0('power',pow,if(sc)'_standardised' else ''); xx<-x^pow;if(sc)xx<-scale(xx);forms[[prep]]<-xx
 for(k in 2:6){km<-kmeans(xx,k,nstart=100,iter.max=100);id<-paste('k-means',prep,k,sep='|');results<-rbind(results,data.frame(id=id,method='k-means',prep=prep,K=k,ARI=adjustedRandIndex(km$cluster,y),BIC=NA));fits[[id]]<-km$cluster
 pp<-pam(xx,k);id<-paste('PAM',prep,k,sep='|');results<-rbind(results,data.frame(id=id,method='PAM',prep=prep,K=k,ARI=adjustedRandIndex(pp$clustering,y),BIC=NA));fits[[id]]<-pp$clustering}
}
results<-results[order(-results$ARI),];print(head(results,10));write.csv(results,'output/search_results.csv',row.names=FALSE);save(glass,wdbc,x,y,z,dg,gmix,gpam,gward,gtab,forms,results,fits,file='output/analysis.RData')
