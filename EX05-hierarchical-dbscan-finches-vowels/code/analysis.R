library(cluster)
f <- read.table('finches.dat.txt',header=TRUE)
x <- f[complete.cases(f),]; z <- scale(x); d <- dist(z)
ks <- 2:20
pa <- lapply(ks,function(k) pam(d,k,diss=TRUE))
a <- sapply(pa,function(p) p$silinfo$avg.width)
p <- pa[[which.max(a)]]
h <- hclust(d,method='ward.D2')
wa <- sapply(ks,function(k) mean(silhouette(cutree(h,k),d)[,3]))
w <- cutree(h,ks[which.max(wa)])
cat('FINCHES',nrow(f),nrow(x),'missing by column',colSums(is.na(f)),'\n')
print(data.frame(k=ks,PAM=a,Ward=wa));print(table(p$clustering));print(aggregate(x,list(cluster=p$clustering),mean));print(summary(silhouette(p$clustering,d)))
cat('WARD\n');print(table(w)); print(table(PAM=p$clustering,Ward=w)); cat('ARI',mclust::adjustedRandIndex(p$clustering,w),'\n')
pc <- prcomp(z); print(pc$sdev^2/sum(pc$sdev^2));print(pc$rotation[,1:2])
# Direct DBSCAN implementation: core connectivity, then border assignment.
dbscan_R <- function(D,eps,minPts) {
  near <- D <= eps; core <- rowSums(near)>=minPts
  label <- integer(nrow(D)); group <- 0L
  for(i in which(core)) {
    if(label[i]!=0L) next
    group <- group+1L; label[i] <- group; queue <- i
    while(length(queue)>0L) {
      j <- queue[1]; queue <- queue[-1]
      add <- which(near[j,] & core & label==0L)
      label[add] <- group; queue <- c(queue,add)
    }
  }
  for(i in which(!core)) {
    adjacent <- label[near[i,] & core]
    if(length(adjacent)) label[i] <- min(adjacent)
  }
  list(cluster=label,core=core)
}
v <- as.matrix(read.table('vowels.dat.txt',header=TRUE))
D <- as.matrix(dist(v)); vp <- prcomp(v)
cat('VOWELS',dim(v),'missing',sum(is.na(v)),'\n');print(apply(v,2,sd));print(vp$sdev^2/sum(vp$sdev^2))
kn <- sapply(c(4,10,19),function(k) apply(D,1,function(y) sort(y)[k+1]))
print(apply(kn,2,quantile,probs=c(0,.25,.5,.75,.8,.9,.95,1)))
grid <- expand.grid(eps=seq(.6,2,by=.1),minPts=c(5,11,20))
res <- lapply(seq_len(nrow(grid)),function(i){fit<-dbscan_R(D,grid$eps[i],grid$minPts[i]);t<-table(fit$cluster[fit$cluster>0]);c(K=length(t),noise=sum(fit$cluster==0),core=sum(fit$core),smallest=if(length(t)) min(t) else 0,largest=if(length(t)) max(t) else 0)})
grid<-cbind(grid,do.call(rbind,res));print(grid,row.names=FALSE)
save(f,x,z,d,ks,pa,a,p,h,wa,w,pc,v,D,vp,kn,grid,dbscan_R,file='tmp/pdfs/results.RData')
