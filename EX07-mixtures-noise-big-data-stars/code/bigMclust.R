library(mclust)
# Big data method for Gaussian mixtures (Fraley, Raftery, Wehrens 2005; slide 252)
# data: numeric matrix or data frame
# G: numbers of clusters tried on the starting subset
# modelNames: covariance models (NULL = mclust default collection)
# nstart: size of the starting subset
# iter: EM iterations on all the data per step (1 = slide 252, Inf = until convergence)
# frac: proportion of lowest density points used as additional cluster
# Gmax: largest number of clusters that can be reached by adding
# changeModel: if adding fails, try covariance models with more parameters (paper)
bigMclust <- function(data, G = 1:9, modelNames = NULL, nstart = 2000, iter = 1,
                      frac = 0.01, Gmax = max(G), changeModel = FALSE, tol = 1e-5) {
  data <- as.matrix(data); n <- nrow(data); p <- ncol(data)
  if (is.null(modelNames))
    modelNames <- if (p == 1) c("E", "V") else mclust.options("emModelNames")
  itmax <- if (is.finite(iter)) iter else .Machine$integer.max
  ctrl <- emControl(tol = c(tol, 1e-5), itmax = c(itmax, itmax))

  # EM on all the data from a matrix z; NULL if it does not work
  fit <- function(model, z) {
    f <- try(suppressWarnings(me(data, modelName = model, z = z, control = ctrl)),
             silent = TRUE)
    if (inherits(f, "try-error") || is.null(f$loglik) || is.na(f$loglik) ||
        anyNA(f$z)) return(NULL)
    f$bic <- bic(model, f$loglik, n, p, f$G)
    f
  }
  better <- function(new, old) !is.null(new) && new$bic > old$bic
  hard <- function(cl) unmap(as.integer(factor(cl)))   # drops empty clusters
  row <- function(step, f) data.frame(step = step, model = f$modelName, G = f$G,
                                      loglik = f$loglik, BIC = f$bic)

  # 1. Mclust on a random subset
  sub <- if (nstart < n) sample(n, nstart) else 1:n
  m0 <- Mclust(data[sub, , drop = FALSE], G = G, modelNames = modelNames, verbose = FALSE)
  if (is.null(m0)) stop("no model could be fitted to the subset")
  # 2. EM iteration(s) on all observations, starting from this
  z0 <- estep(data, modelName = m0$modelName, parameters = m0$parameters)$z
  cur <- fit(m0$modelName, z0)
  if (is.null(cur)) stop("EM failed on the full data, try another subset")
  path <- row("subset + EM", cur)

  repeat {
    cl <- map(cur$z); new <- NULL; step <- "add"
    # 3. and 4. lowest density points as additional cluster, EM, compare BIC
    if (cur$G < Gmax) {
      ld <- dens(data, modelName = cur$modelName, parameters = cur$parameters,
                 logarithm = TRUE)
      clq <- cl
      clq[order(ld)[1:ceiling(frac * n)]] <- cur$G + 1
      new <- fit(cur$modelName, hard(clq))
      if (!is.null(new) && new$G <= cur$G) new <- NULL   # old cluster was swallowed
    }
    if (!better(new, cur) && changeModel) {
      np <- sapply(modelNames, nMclustParams, d = p, G = cur$G)
      cand <- names(sort(np[np > nMclustParams(cur$modelName, p, cur$G)]))
      new <- NULL; step <- "model"
      for (mod in cand) { new <- fit(mod, hard(cl)); if (better(new, cur)) break }
    }
    if (!better(new, cur)) break
    cur <- new
    path <- rbind(path, row(step, cur))
  }
  list(modelName = cur$modelName, G = cur$G, loglik = cur$loglik, BIC = cur$bic,
       classification = map(cur$z), z = cur$z, parameters = cur$parameters,
       path = path, subset = sub, subsetmodel = m0)
}
