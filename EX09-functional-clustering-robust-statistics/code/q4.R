suppressMessages(library(robustbase)); data(aircraft); print(aircraft); print(summary(aircraft))
l<-lm(Y~.,data=aircraft); print(summary(l)); 
set.seed(1); r<-lmrob(Y~.,data=aircraft); print(summary(r))
print(round(cbind(LS=coef(l),MM=coef(r)),4))
h<-hatvalues(l); cd<-cooks.distance(l); X<-aircraft[,1:4]
set.seed(1); mc<-covMcd(X); rd<-sqrt(mahalanobis(X,mc$center,mc$cov)); md<-sqrt(mahalanobis(X,colMeans(X),cov(X)))
cut<-sqrt(qchisq(.975,4)); rs<-residuals(r)/r$scale; ls<-rstandard(l)
print(round(data.frame(h=h,cook=cd,MD=md,RD=rd,stdresLS=ls,stdresMM=rs,w=r$rweights),2)); cat("cutoff RD",cut," 2p/n",2*5/23,"\n")
