# Example: run this file from the folder that contains stars5000.dat
source("bigMclust.R")
x <- read.table("stars5000.dat", header = TRUE)
z <- as.matrix(scale(x, apply(x, 2, median), apply(x, 2, mad)))

set.seed(1); t1 <- system.time(b1 <- bigMclust(z, G = 1:9, nstart = 1000))              # slide 252
set.seed(1); t2 <- system.time(b2 <- bigMclust(z, G = 1:9, nstart = 1000, iter = Inf))  # until convergence
set.seed(1); t3 <- system.time(m  <- Mclust(z, G = 1:9, verbose = FALSE))
print(data.frame(method = c("slide 252", "converged", "Mclust"), time = c(t1[1], t2[1], t3[1]),
                 model = c(b1$modelName, b2$modelName, m$modelName), G = c(b1$G, b2$G, m$G),
                 loglik = c(b1$loglik, b2$loglik, m$loglik), BIC = c(b1$BIC, b2$BIC, m$bic)))
print(b1$path)
