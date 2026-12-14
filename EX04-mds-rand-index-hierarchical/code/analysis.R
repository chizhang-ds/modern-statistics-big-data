library(prabclus)
library(cluster)
library(mclust)
dir.create('output/figures', recursive=TRUE, showWarnings=FALSE)
data(tetragonula)
ta <- alleleconvert(strmatrix=tetragonula)
tai <- alleleinit(allelematrix=ta)
d <- as.dist(tai$distmat)
stopifnot(nrow(tai$distmat)==236, all(is.finite(d)),
          max(abs(tai$distmat-t(tai$distmat)))<1e-12)
mds <- cmdscale(d, k=2, eig=TRUE)
y <- mds$points
ks <- 2:20
hc <- lapply(c('single','complete','average'), function(m) hclust(d, method=m))
names(hc) <- c('Single','Complete','Average')
fits <- lapply(hc, function(h) lapply(ks, function(k) cutree(h,k)))
fits$PAM <- lapply(ks, function(k) pam(d,k,diss=TRUE)$clustering)
asw <- function(g, dd=d) mean(silhouette(g,dd)[,3])
scores <- sapply(fits, function(ff) sapply(ff,asw))
rownames(scores) <- ks
set.seed(20261105)
km <- lapply(ks, function(k) kmeans(y, centers=k, nstart=100, iter.max=100))
km.asw <- sapply(km,function(f) asw(f$cluster,dist(y)))
km.original <- sapply(km,function(f) asw(f$cluster,d))
best.km <- which.max(km.asw)
best <- lapply(fits,function(ff) ff[[which.max(sapply(ff,asw))]])
metrics <- function(g) c(k=length(unique(g)), ASW=asw(g),
                         negative=mean(silhouette(g,d)[,3]<0),
                         minsize=min(table(g)))
sink('output/results.txt')
cat('Data dimensions and missing loci:',dim(tetragonula),tai$nasum,'\n')
cat('MDS goodness of fit:',mds$GOF,'\n')
cat('Eigenvalues positive and negative:',sum(mds$eig>1e-8),sum(mds$eig< -1e-8),'\n')
cat('Negative absolute fraction:',sum(abs(mds$eig[mds$eig<0]))/sum(abs(mds$eig)),'\n')
print(round(scores,5)); print(sapply(best,metrics)); print(lapply(best,table))
cat('k-means 2D\n'); print(data.frame(k=ks, embedded=km.asw, original=km.original))
cat('Chosen kmeans:',ks[best.km],'\n');print(table(km[[best.km]]$cluster))
cat('ARI vs best direct methods\n'); print(sapply(best,function(g) adjustedRandIndex(g,km[[best.km]]$cluster)))
cat('All positive eigenvalue shares cumulative:\n'); print(cumsum(mds$eig[mds$eig>1e-8])/sum(mds$eig[mds$eig>1e-8]))
sink()
saveRDS(list(tetragonula=tetragonula,tai=tai,d=d,mds=mds,y=y,ks=ks,hc=hc,
 fits=fits,scores=scores,best=best,km=km,km.asw=km.asw,km.original=km.original,best.km=best.km),
 'output/analysis.rds')
