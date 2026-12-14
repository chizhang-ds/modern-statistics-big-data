# Reproduce the numerical results in Homework 1.
# Required packages: cluster, pracma.
# Run with: Rscript Homework1_analysis.R /path/to/data /path/to/results
args <- commandArgs(trailingOnly=TRUE)
data_dir <- if(length(args)>=1) args[1] else '.'
result_dir <- if(length(args)>=2) args[2] else 'homework1_results'
dir.create(result_dir, recursive=TRUE, showWarnings=FALSE)

library(cluster)
library(pracma)
olive <- read.table(file.path(data_dir,'oliveoil.dat.txt'), header=TRUE)
boston <- read.table(file.path(data_dir,'Boston.dat.txt'), header=TRUE)
stopifnot(nrow(olive)==572,nrow(boston)==506,!anyNA(olive),!anyNA(boston))
X <- as.matrix(olive[,3:10]); Z <- scale(X)
fits <- list()
for (k in c(3,9)) for (scaled in c(FALSE,TRUE)) {
 key <- paste0('k',k,if(scaled)'scaled' else 'raw')
 set.seed(1236775)
 fits[[key]] <- kmeans(if(scaled)Z else X, centers=k, nstart=100, iter.max=100)
 tab <- table(if(k==3)olive$macro.area else olive$region, fits[[key]]$cluster)
 write.csv(as.data.frame.matrix(tab),file.path(result_dir,paste0(key,'.csv')))
 cat('\n',key,'\n'); print(tab)
 cat('Column-majority total',sum(apply(tab,2,max)),'out of',sum(tab),'\n')
}
cat('\nOlive SD\n'); print(apply(X,2,sd))
# Boston: drop binary/discrete measures and the historical race-derived variable.
vars <- c('crim','zn','indus','nox','rm','age','dis','tax','ptratio','lstat','medv')
B <- boston[,vars]
B$crim <- log1p(B$crim)
BZ <- scale(B)
bfits <- list()
for(k in c(2,3)){
 set.seed(1236775)
 f <- kmeans(BZ,k,nstart=100,iter.max=100)
 # Order labels by average home value for an easier interpretation.
 ord <- order(tapply(boston$medv,f$cluster,mean))
 f$cluster <- match(f$cluster,ord)
 bfits[[as.character(k)]] <- f
 cat('\nBoston K=',k,'WSS',f$tot.withinss,'silhouette',mean(silhouette(f$cluster,dist(BZ))[,3]),'\n')
 print(table(f$cluster))
 means <- aggregate(boston[,c('crim','nox','rm','age','dis','tax','ptratio','lstat','medv')],list(cluster=f$cluster),mean)
 print(means)
 write.csv(means,file.path(result_dir,paste0('boston-means-',k,'.csv')),row.names=FALSE)
}
write.csv(data.frame(boston,cluster=bfits[['2']]$cluster), file.path(result_dir,'boston-points.csv'),row.names=FALSE)
# Exact function supplied on the exercise sheet.
kmpp <- function(X, k) {
 n <- nrow(X)
 C <- numeric(k)
 C[1] <- sample(1:n, 1)
 for (i in 2:k) {
  dm <- distmat(X, X[C, ])
  pr <- apply(dm, 1, min); pr[C] <- 0
  C[i] <- sample(1:n, 1, prob = pr)
 }
 kmeans(X, X[C, ])
}
res <- data.frame(seed=1236775:1236804,kmpp=NA_real_,random1=NA_real_,random100=NA_real_)
for(i in seq_len(nrow(res))){
 set.seed(res$seed[i]); res$kmpp[i] <- kmpp(Z,9)$tot.withinss
 set.seed(res$seed[i]); res$random1[i] <- kmeans(Z,9,nstart=1)$tot.withinss
 set.seed(res$seed[i]); res$random100[i] <- kmeans(Z,9,nstart=100)$tot.withinss
}
cat('\nQuestion 4: first run and summaries\n');print(res[1,]);print(sapply(res[-1],function(x)c(min=min(x),median=median(x),mean=mean(x),max=max(x))))
write.csv(res,file.path(result_dir,'q4-runs.csv'),row.names=FALSE)
saveRDS(list(olive=fits,boston=bfits,q4=res), file.path(result_dir,'results.rds'))
cat('\nSESSION\n');print(sessionInfo())

# Adjusted Rand index used in Question 1.
ari <- function(a,b) {
  t <- table(a,b)
  pairs <- function(x) sum(x*(x-1)/2)
  observed <- pairs(t)
  u <- pairs(rowSums(t)); v <- pairs(colSums(t))
  n <- sum(t); expected <- u*v/(n*(n-1)/2)
  (observed-expected)/((u+v)/2-expected)
}
for (key in names(fits)) {
 truth <- if(grepl('k3',key)) olive$macro.area else olive$region
 cat(key, 'ARI:', ari(truth,fits[[key]]$cluster), '\n')
}
pdf(file.path(result_dir,'Boston_plots.pdf'),width=9,height=4.5)
par(mfrow=c(1,2))
cl <- bfits[['2']]$cluster
cols <- c('#7A3ED1','#F0448F')[cl]
plot(boston$rm,boston$medv,col=cols,pch=16,cex=.6,
     xlab='Average rooms',ylab='Home value ($1000s)')
legend('topleft',c('Group 1','Group 2'),col=c('#7A3ED1','#F0448F'),pch=16,bty='n')
plot(boston$dis,boston$nox,col=cols,pch=16,cex=.6,
     xlab='Distance',ylab='Nitrogen oxides')
dev.off()
