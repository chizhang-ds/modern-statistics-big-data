suppressMessages({library(poLCA);library(fpc);library(cluster);library(mclust)})
data(election); election12 <- election[,1:12]
electionwithna <- election12
for (i in 1:12){ levels(electionwithna[,i]) <- c(levels(election12[,i]),"NA"); electionwithna[is.na(election12[,i]),i] <- "NA" }
print(sapply(electionwithna,nlevels)); en <- sapply(electionwithna,as.integer)  # codes 1..5, 5 = NA
dsm <- daisy(electionwithna)          # all nominal -> simple matching
print(summary(as.vector(as.matrix(dsm)))); cat("distinct values",length(unique(round(as.vector(dsm),6))),"\n")
mds <- cmdscale(dsm,k=2,eig=TRUE); cat("GOF",mds$GOF,"\n")
# (a) poLCA
f <- as.formula(paste("cbind(",paste(names(electionwithna),collapse=","),")~1"))
set.seed(1); ta<-system.time(pa <- poLCA(f,electionwithna,nclass=3,nrep=20,maxiter=5000,verbose=FALSE,calc.se=FALSE))
cat("poLCA ll",pa$llik,"bic",pa$bic,"npar",pa$npar,"sizes",table(pa$predclass),"time",ta[1],"\n")
# (b) flexmixedruns K=3
set.seed(1); tb<-system.time(fb <- flexmixedruns(en,continuous=0,discrete=12,n.cluster=3,verbose=FALSE))
cb<-fb$flexout[[3]]@cluster; cat("flex ll",fb$flexout[[3]]@logLik,"bic",fb$bicvals[3],"sizes",table(cb),"time",tb[1],"\n")
# (c) PAM simple matching; PAM Gower ordinal
pc1 <- pam(dsm,3,diss=TRUE)$clustering
eo <- as.data.frame(lapply(election12,function(v) factor(v,ordered=TRUE)))
dgo <- daisy(eo)   # ordinal, pairwise complete
nag<-sum(is.na(dgo)); dgo[is.na(dgo)] <- mean(dgo,na.rm=TRUE)
print(attr(dgo,"Types")); cat("gower NA",sum(is.na(dgo)),"\n")
pc2 <- pam(dgo,3,diss=TRUE)$clustering
asw<-function(cl,d) summary(silhouette(cl,d))$avg.width
cat("PAM SM sizes",table(pc1),"ASW",asw(pc1,dsm)," PAM Gower sizes",table(pc2),"ASW",asw(pc2,dgo),"\n")
# (d) flexmixedruns K=1..10
set.seed(1); td<-system.time(fd <- flexmixedruns(en,continuous=0,discrete=12,n.cluster=1:10,verbose=FALSE)); print(round(fd$bicvals)); cat("optimal",fd$optimalk,"time",td[1],"\n"); cd<-fd$flexout[[fd$optimalk]]@cluster; print(table(cd))
# (e)
e14 <- cbind(AGE=election$AGE,EDUC=election$EDUC); for(j in 1:2) e14[is.na(e14[,j]),j]<-mean(e14[,j],na.rm=TRUE)
x14 <- cbind(e14,en)
set.seed(1); te<-system.time(fe <- flexmixedruns(x14,continuous=2,discrete=12,n.cluster=1:10,verbose=FALSE)); print(round(fe$bicvals)); cat("optimal",fe$optimalk,"time",te[1],"\n"); ce<-fe$flexout[[fe$optimalk]]@cluster; print(table(ce))
L<-list(polca=pa$predclass,flex3=cb,pamSM=pc1,pamGower=pc2,flexBIC=cd,flex14=ce)
print(round(outer(1:6,1:6,Vectorize(function(i,j)adjustedRandIndex(L[[i]],L[[j]]))),2))
for(n in names(L)) {cat(n,"\n"); print(table(L[[n]],election$VOTE3,useNA="ifany"))}
save(list=ls(),file="work/q1.RData")
