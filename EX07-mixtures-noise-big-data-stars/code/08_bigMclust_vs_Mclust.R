library(mclust); source("bigMclust.R")
x <- read.table("stars5000.dat",header=TRUE); z <- as.matrix(scale(x,apply(x,2,median),apply(x,2,mad)))
r<-NULL; keep<-list()
add<-function(m,Gm,s,t,f,b,ini=NA) {r<<-rbind(r,data.frame(m=m,Gm=Gm,seed=s,user=t[1],el=t[3],model=f$modelName,G=f$G,ll=f$loglik,bic=b)); print(tail(r,1),row.names=FALSE)}
V<-list(slide=list(iter=1),five=list(iter=5),conv=list(iter=Inf),paper=list(iter=Inf,changeModel=TRUE))
for(Gm in c(9,15)) for(s in 1:5){ set.seed(s); t<-system.time(f<-Mclust(z,G=1:Gm,verbose=FALSE)); add("Mclust",Gm,s,t,f,f$bic); keep[[paste("M",Gm,s)]]<-f$classification
 for(v in names(V)){ set.seed(s); t<-system.time(b<-do.call(bigMclust,c(list(z,G=1:Gm,nstart=1000),V[[v]]))); add(v,Gm,s,t,b,b$BIC); print(b$path); keep[[paste(v,Gm,s)]]<-b$classification }}
saveRDS(list(r=r,keep=keep),"work/big.rds")
print(aggregate(cbind(user,el,ll,bic,G)~m+Gm,r,mean)); print(aggregate(cbind(bic,ll,user)~m+Gm,r,median))
for(v in names(V)) for(Gm in c(9,15)) cat(v,Gm,round(sapply(1:5,function(s)adjustedRandIndex(keep[[paste("M",Gm,s)]],keep[[paste(v,Gm,s)]])),2),"\n"); cat("M1-M2",adjustedRandIndex(keep[["M 9 1"]],keep[["M 9 2"]]),"\n")
