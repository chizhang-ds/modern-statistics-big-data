fs<-list.files("work/fit",full.names=TRUE); d<-NULL
for(f in fs){a<-strsplit(sub(".rds","",basename(f)),"_")[[1]]; o<-readRDS(f); if(!is.numeric(o$bic)||length(o$bic)!=1) next; if(!is.null(o$ll)) d<-rbind(d,data.frame(m=a[1],G=as.integer(a[2]),s=a[3],bic=o$bic,ll=o$ll,time=o$time,min=min(tabulate(o$cl,as.integer(a[2])))))}
b<-do.call(rbind,lapply(split(d,paste(d$m,d$G)),function(q)q[which.max(q$bic),])); b<-b[order(b$m,b$G),]; print(b,row.names=FALSE); write.csv(b,"work/best.csv",row.names=FALSE)
