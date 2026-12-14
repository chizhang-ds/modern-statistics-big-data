suppressMessages({library(fda);library(mclust)}); load("work/fd.RData")
phonemes1000 <- read.table("phonemes1000.dat",header=TRUE); cl <- phonemes1000[,257]; sc<-pc$scores
set.seed(1); m3<-Mclust(sc[,1:3],G=1:10,verbose=FALSE); print(summary(m3)$bic); print(round(m3$BIC[,c("VEV","VVV","EEV")])); print(table(m3$classification,cl)); cat("ARI",adjustedRandIndex(m3$classification,cl),"\n")
cat("uncertain >.1:",mean(m3$uncertainty>.1),"\n")
# merge-free comparison: within aa/ao true, how well does each method split them
aa<-cl%in%c("aa","ao"); load("work/fem.RData"); f4<-best[["AkjBk"]]$cls
cat("Mclust within aa/ao ARI",adjustedRandIndex(m3$classification[aa],cl[aa]),"\n")
saveRDS(m3,"work/m3.rds")
for(J in 2:6){set.seed(1); m<-Mclust(sc[,1:J],G=1:10,verbose=FALSE); cat(J,m$modelName,m$G,round(m$bic),round(adjustedRandIndex(m$classification,cl),3),"\n")}
