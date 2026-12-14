library(cluster)
library(sn)
# Course data files are read from the working directory; no standardisation.
desk <- "."  # folder containing the course data files
d1 <- as.matrix(read.table(file.path(desk,"clusterdata1.dat.txt")))
d2 <- as.matrix(read.table(file.path(desk,"clusterdata2.dat.txt")))
v <- as.matrix(read.table(file.path(desk,"vowels.dat.txt"),
                          header=TRUE))
stopifnot(all(is.finite(d1)), all(is.finite(d2)), all(is.finite(v)))
B <- 100; ns <- 100; simruns <- 100

# Lecture gapnc, allowing reuse of a gap table for a different q.
gapnc <- function(data, spaceH0="scaledPCA", SE.factor=2,
                  K.max=10, gapout=NULL) {
  if (is.null(gapout)) {
    gapout <- clusGap(data, kmeans, K.max=K.max, B=B,
      d.power=2, spaceH0=spaceH0, nstart=ns, iter.max=100,
      verbose=FALSE)
  }
  nc <- maxSE(gapout$Tab[,"gap"], gapout$Tab[,"SE.sim"],
              method="globalSEmax", SE.factor=SE.factor)
  list(nc=nc, gapout=gapout,
       kmopt=kmeans(data,nc,nstart=ns,iter.max=100))
}

# 1(a)
set.seed(2236775)
a <- gapnc(d2)
a$nc; a$kmopt$size; a$gapout$Tab
plot(d2, col=a$kmopt$cluster, pch=16)
points(a$kmopt$centers, pch=4, cex=2)

# Additional search-range check for 1(a).
set.seed(2236775)
a30 <- gapnc(d2,K.max=30)
a30$nc; a30$gapout$Tab

# 1(b): one uniform sample, with the same n and observed ranges.
set.seed(3236775)
u <- cbind(runif(nrow(d2),min(d2[,1]),max(d2[,1])),
           runif(nrow(d2),min(d2[,2]),max(d2[,2])))
fd <- fu <- vector("list",10)
for (k in 1:10) {
  fd[[k]] <- kmeans(d2,k,nstart=ns,iter.max=100)
  fu[[k]] <- kmeans(u,k,nstart=ns,iter.max=100)
}
par(mfrow=c(1,3))
for (k in c(1,3,6))
  plot(u,col=fu[[k]]$cluster,pch=16,main=paste("K =",k))
# clusGap logW = log(S_K/2) in the installed implementation.
ld <- a$gapout$Tab[,"logW"] + log(2)
lu <- log(sapply(fu,function(f) f$tot.withinss))
stopifnot(max(abs(ld-log(sapply(fd,function(f)
  f$tot.withinss)))) < 1e-7)
par(mfrow=c(1,1))
matplot(1:10,cbind(ld,lu),type="l",lty=1:2,
        xlab="K",ylab="log S_K")
legend("topright",c("Artificial Data Set 2","One uniform dataset"),
       lty=1:2,col=1:2,bty="n")

# Model 1: original generating code, course slide 36.
gen1 <- function() {
  v1 <- c(rnorm(50,0,1),rsn(70,5,1,8),rnorm(30,6,1))
  v2 <- c(rnorm(50,0,1),rsn(70,0,1,8),8+rt(30,5))
  cbind(v1,v2)
}
# Model 2: overlapping normal groups with fixed covariance matrices.
n <- c(50,100,150,200)
mu <- rbind(c(0,0,0,0),c(3,3,0,0),c(0,3,3,0),c(0,0,3,3))
cg <- c(.7,1,1.3,1)
rho <- c(.6,-.6,.6,-.6)
Sigma <- lapply(1:4,function(g) {
  S <- diag(4)
  S[1,2] <- S[2,1] <- rho[g]
  S[3,4] <- S[4,3] <- rho[g]
  cg[g]*S
})
gen2 <- function() do.call(rbind,lapply(1:4,function(g) {
  Z <- matrix(rnorm(n[g]*4),n[g],4)
  sweep(Z %*% chol(Sigma[[g]]),2,mu[g,],"+")
}))
# Pilot generated and inspected before the formal simulation.
set.seed(9236775)
pilot <- gen2()
pairs(pilot,col=rep(1:4,n),pch=16)

# Generate independent datasets; do not reset the seed per dataset.
set.seed(5236775)
datasets1 <- lapply(1:simruns,function(i) gen1())
set.seed(10236775)
datasets2 <- lapply(1:simruns,function(i) gen2())

# Each row is one dataset, each column is one method.
results <- vector("list",2)
for (model in 1:2) {
  ds <- if(model==1) datasets1 else datasets2
  estimates <- matrix(NA_integer_,simruns,4)
  colnames(estimates) <- c("PCA_q1","PCA_q2",
                          "Original_q1","Original_q2")
  for (i in 1:simruns) {
    for (h in 1:2) {
      space <- c("scaledPCA","original")[h]
      set.seed(if (model==1) 7000000 + model*10000 + i*10 + h else 11000000 + i*10 + h)
      one <- gapnc(ds[[i]],spaceH0=space,SE.factor=1)
      two <- gapnc(ds[[i]],spaceH0=space,SE.factor=2,
                   gapout=one$gapout)
      estimates[i,(h-1)*2+1:2] <- c(one$nc,two$nc)
    }
  }
  results[[model]] <- estimates
  stopifnot(all(estimates[,2]<=estimates[,1]),
            all(estimates[,4]<=estimates[,3]))
  trueK <- if(model==1) 3 else 4
  print(colMeans(estimates==trueK))
  print(colMeans(abs(estimates-trueK)))
  par(mfrow=c(2,2))
  for (j in 1:4)
    barplot(tabulate(estimates[,j],nbins=10),names.arg=1:10,
            ylim=c(0,100),main=colnames(estimates)[j],
            xlab="Estimated K",ylab="Number of datasets")
}
# Each of these contains the four requested length-100 vectors.
results[[1]]
results[[2]]
# Runs can be parallelised because each method stream has its own seed.

# 4(a): main fit and larger-range sensitivity check.
set.seed(4236775)
f <- gapnc(v)
f$nc; f$kmopt$size; f$gapout$Tab
set.seed(4236775)
f30 <- gapnc(v,K.max=30)
f30$nc; f30$gapout$Tab

# 4(b): centre, but do not scale; cluster in all ten dimensions.
pc <- prcomp(v,center=TRUE,scale.=FALSE)
pve <- pc$sdev^2/sum(pc$sdev^2)
pve; cumsum(pve)
par(mfrow=c(2,2))
for (ij in list(c(1,2),c(1,3),c(2,3),c(3,4))) {
  plot(pc$x[,ij],col=f$kmopt$cluster,pch=16,
       xlab=paste("PC",ij[1]),ylab=paste("PC",ij[2]))
}

# 4(c): supplementary measure of separation.
s <- silhouette(f$kmopt$cluster,dist(v))
mean(s[,"sil_width"])
mean(s[,"sil_width"] < 0)

# 4(d): projection and full-dimensional Gaussian diagnostics.
d2mahal <- mahalanobis(v,colMeans(v),cov(v))
par(mfrow=c(1,3))
plot(pc$x[,1:2],pch=16,main="Observed PC scores")
qqnorm(pc$x[,2],pch=16); qqline(pc$x[,2],col=2)
plot(qchisq(ppoints(nrow(v)),df=10),sort(d2mahal),pch=16,
     xlab="Chi-squared(10) quantile",ylab="Squared Mahalanobis distance")
abline(a=0,b=1,col=2)
quantile(d2mahal,c(.95,.99))
qchisq(c(.95,.99),10)

# Version information for reproducing random samples and fits.
R.version.string
packageVersion("cluster")
packageVersion("sn")
# Used here: R 4.5.2; cluster 2.1.8.1; sn 2.1.3.
# Cluster label numbers are arbitrary. Their colours may differ
# when the display code is rerun, without changing the partition.