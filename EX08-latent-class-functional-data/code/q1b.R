suppressMessages({library(poLCA);library(fpc);library(cluster);library(mclust)}); load("work/q1.RData")
sc<-function(v){v<-as.integer(v);v[v==5]<-NA;v}; S<-sapply(electionwithna,sc); nna<-rowSums(is.na(S))
prof<-function(cl){K<-max(cl);data.frame(n=tabulate(cl),NAs=round(tapply(nna,cl,mean),1),Gore=round(tapply(rowMeans(S[,1:6],na.rm=TRUE),cl,mean,na.rm=TRUE),2),Bush=round(tapply(rowMeans(S[,7:12],na.rm=TRUE),cl,mean,na.rm=TRUE),2),dishG=round(tapply(S[,5],cl,mean,na.rm=TRUE),2),dishB=round(tapply(S[,11],cl,mean,na.rm=TRUE),2),sdG=round(tapply(apply(S[,c(1:4,6)],1,sd,na.rm=TRUE),cl,mean,na.rm=TRUE),2),gore_vote=round(tapply(election$VOTE3==1,cl,mean,na.rm=TRUE),2),party=round(tapply(election$PARTY,cl,mean,na.rm=TRUE),1),age=round(tapply(election$AGE,cl,mean,na.rm=TRUE),1),educ=round(tapply(election$EDUC,cl,mean,na.rm=TRUE),1))}
for(n in names(L)){cat("==",n,"\n");print(prof(L[[n]]))}
cat("Gore 1-4 overall",round(mean(rowMeans(S[,1:6],na.rm=TRUE),na.rm=T),2),"\n")
# poLCA item probabilities NA cat per class
cat("P(NA) per class poLCA\n"); print(round(sapply(pa$probs,function(p)p[,5]),2))
# within-cluster entropy: posterior certainty
cat("poLCA max post <.7:",mean(apply(pa$posterior,1,max)<.7)," flex8:",mean(apply(fd$flexout[[8]]@posterior$scaled,1,max)<.7),"\n")
asw<-function(cl,d) round(summary(silhouette(cl,d))$avg.width,3); cat("ASW SM:",sapply(L,asw,d=dsm),"\n"); cat("ASW Gower:",sapply(L,asw,d=dgo),"\n")
cat("flex8 entropy etc. BIC e(K=7)",fe$bicvals[7],"\n")
