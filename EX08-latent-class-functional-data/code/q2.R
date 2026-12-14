suppressMessages({library(fpc)}); load("work/q1.RData")
S<-en; S[S==5]<-NA
# variable clustering for the columns, as on the slide: distance 1-|Kendall tau| (pairwise complete), average linkage
tau<-cor(S,method="kendall",use="pairwise"); dv<-as.dist(1-abs(tau)); varclust<-hclust(dv,method="average")
print(round(tau,2)); print(varclust$labels[varclust$order]); print(round(varclust$height,2)); print(varclust$merge)
cols<-c("#08519c","#6baed6","#fcae91","#cb181d","#252525")   # 1..4 ordered, 5 = NA (black)
pal<-c("#1f77a4","#d95f32","#3a9c6a","#8d62a8","#c9a227","#555555","#c2417c","#5fb3c9")
heat<-function(cl,file){o<-order(cl,rowSums(en==5),rowMeans(S[,1:6],na.rm=TRUE)-rowMeans(S[,7:12],na.rm=TRUE))
 png(file,1100,1450,res=200); heatmap(en[o,],Rowv=NA,Colv=as.dendrogram(varclust),col=cols,breaks=0.5:5.5,scale="none",RowSideColors=pal[cl[o]],labRow=NA,labCol=colnames(en),margins=c(6,1)); dev.off()}
heat(L$polca,"fig_heat_polca.png"); heat(L$flexBIC,"fig_heat_flex8.png")
tw<-function(cl){K<-max(cl); sapply(1:K,function(k){ s<-S[cl==k,]; c(sameG=mean(cor(s[,c(1:4,6)],method="kendall",use="pairwise")[upper.tri(diag(5))]),sameB=mean(cor(s[,c(7:10,12)],method="kendall",use="pairwise")[upper.tri(diag(5))]))})}
cat("overall sameG/B", round(tw(rep(1,nrow(S))),2),"\n"); print(round(tw(L$polca),2)); print(round(tw(L$flexBIC),2))
