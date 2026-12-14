suppressMessages(library(robustbase)); data(aircraft); a<-aircraft
print(round(cor(a),2)); print(round(cor(log(a[,3:5])),2))
a$lY<-log(a$Y); a$lX3<-log(a$X3); a$lX4<-log(a$X4)
l2<-lm(lY~X1+X2+lX3+lX4,data=a); print(summary(l2)$coef); cat("R2",summary(l2)$r.squared,"sigma",summary(l2)$sigma,"\n")
set.seed(1); r2<-lmrob(lY~X1+X2+lX3+lX4,data=a); print(summary(r2)$coef); cat("rob R2",summary(r2)$r.squared,"scale",r2$scale,"\n"); print(round(r2$rweights,2)); print(round(residuals(r2)/r2$scale,2))
cat("LS log stdres\n"); print(round(rstandard(l2),2)); print(round(cooks.distance(l2),2))
l3<-lm(lY~X1+X2+lX3,data=a); print(summary(l3)$coef); cat("R2",summary(l3)$r.squared,"\n")
set.seed(1); r3<-lmrob(lY~X1+X2+lX3,data=a); print(summary(r3)$coef); print(round(r3$rweights,2))
l4<-lm(lY~X1+lX3,data=a); print(summary(l4)$coef); cat("R2",summary(l4)$r.squared,"\n"); set.seed(1); r4<-lmrob(lY~X1+lX3,data=a); print(summary(r4)$coef)
cat("AIC",AIC(l2),AIC(l3),AIC(l4),"\n")
# without obs 14 in X2 model
l5<-lm(lY~X1+X2+lX3,data=a[-14,]); print(summary(l5)$coef)
cat("shapiro raw",shapiro.test(residuals(lm(Y~.,data=aircraft)))$p.value," log",shapiro.test(residuals(l2))$p.value,"\n")
