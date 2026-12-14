suppressMessages(library(MixtureMissing)); a<-commandArgs(TRUE); G<-as.integer(a[1]); s<-a[2]; mi<-as.integer(a[3])
x <- read.table("stars5000.dat",header=TRUE); z <- scale(x,apply(x,2,median),apply(x,2,mad)); z<-matrix(z,5000,6,dimnames=list(NULL,names(x)))
cl<-if(s!="def") readRDS("work/starts.rds")[[G]][[s]] else NULL
t<-system.time(f<-try(if(s=="def") MGHM(z,G=G,model="St",max_iter=mi,progress=FALSE) else MGHM(z,G=G,model="St",init_method="manual",clusters=cl,max_iter=mi,progress=FALSE),silent=TRUE))
if(inherits(f,"try-error")) {cat("MGHM",G,s,"FAIL",t[1],substr(f,1,120),"\n"); quit()}
cat("MGHM",G,s,"user",round(t[1]),"bic",-f$BIC,"ll",f$final_loglik,"iter",f$iter_stop,"npar",unlist(f$npar)[length(unlist(f$npar))],"df",round(f$df,1),"| sizes",tabulate(f$clusters,G),"\n")
saveRDS(list(f=f,time=t[1],cl=f$clusters,bic=-f$BIC,ll=f$final_loglik),sprintf("work/fit/mg_%d_%s.rds",G,s))
