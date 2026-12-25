#!/usr/bin/env Rscript
# Adjacency variants, GTOM, partial TOM, TOM from expression, cluster coefficient,
# nearest-neighbour connectivity.
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "refio.R"))
set.seed(31)
n <- 14; p <- 22
base <- matrix(rnorm(n * 3), n, 3)
X <- base[, rep(1:3, length.out = p)] * rep(c(1, -1), length.out = p)[col(matrix(0, n, p))] + matrix(rnorm(n * p, sd = 0.7), n, p)
M <- X; M[sample(n * p, 25)] <- NA
W <- matrix(runif(n * p), n, p); K <- X; K[, 4] <- 1
for (f in c("X", "M", "W", "K")) put("in", f, get(f))
S <- cor(X); S[2, 3] <- S[3, 2] <- 0.5; S[5, 6] <- S[6, 5] <- -0.5; S[7, 8] <- S[8, 7] <- NA
put("in", "S", S)
put("adj", "signum", signumAdjacencyFunction(S, 0.5)); put("adj", "sigmoid", sigmoidAdjacencyFunction(S))
put("adj", "sigmoid2", sigmoidAdjacencyFunction(S, mu = 0.3, alpha = 5))
put("adj", "unsigned2", unsignedAdjacency(M, X[, 1:4], power = 3)); put("adj", "unsigned2b", unsignedAdjacency(M, X[, 1:4], corFnc = "bicor", corOptions = "maxPOutliers = 0.1, use = 'p'"))
put("adj", "unsigned1", unsignedAdjacency(M))
B <- signumAdjacencyFunction(cor(X), 0.6); put("in", "B", B)
for (d in 1:4) put("gtom", as.character(d), GTOMdist(B, d))
B1 <- B; diag(B1) <- 1; for (d in 1:3) put("gtom", paste0("diag", d), GTOMdist(B1, d))

nets <- c("unsigned", "signed", "signed hybrid")
for (net in nets) for (d in c("X", "M")) {
  x <- get(d)
  for (s1 in c(FALSE, TRUE)) for (bs in c(5, 2000)) put("vectorTOM", paste(net, d, as.integer(s1), bs, sep = "/"), quiet(vectorTOM(x, x[, 3:5], subtract1 = s1, blockSize = bs, networkType = net, power = 3, verbose = 0)))
  put("subsetTOM", paste(net, d, sep = "/"), subsetTOM(x, c(9, 2, 5, 17), networkType = net, power = 4))
}
put("vectorTOM", "bicor", quiet(vectorTOM(M, X[, 3:5] + 1, corFnc = "bicor", verbose = 0)))
put("subsetTOM", "one", subsetTOM(X, 3)); put("subsetTOM", "weights", subsetTOM(X, 1:6, weights = W)); put("subsetTOM", "const", subsetTOM(K, 1:6))
put("subsetTOM", "bicor", subsetTOM(M, rep(c(TRUE, FALSE), 11), corFnc = "bicor", corOptions = "use = 'p', maxPOutliers = 0.2"))

tom <- function(k, ...) put("tom", k, quiet(TOMsimilarityFromExpr(..., verbose = 0)))
types <- c("none", "unsigned", "signed", "signed Nowick", "unsigned 2", "signed 2", "signed Nowick 2")
for (net in nets) for (t in types) for (den in c("min", "mean")) tom(paste("X", net, t, den, sep = "/"), X, networkType = net, TOMType = t, TOMDenom = den, power = 2)
for (net in nets) for (t in c("signed", "signed Nowick", "signed Nowick 2")) tom(paste("sup", net, t, sep = "/"), X, networkType = net, TOMType = t, power = 1, suppressTOMForZeroAdjacencies = TRUE, suppressNegativeTOM = TRUE)
tom("default", X); tom("missing", M); tom("weights", M, weights = W); tom("quick", M, quickCor = 0.15); tom("cosine", X + 1, cosineCorrelation = TRUE)
tom("bicor", M, corType = "bicor", maxPOutliers = 0.1); tom("bicorw", M, corType = "bicor", weights = W); tom("bicorcos", M + 1, corType = "bicor", cosineCorrelation = TRUE)
Z <- X; Z[1:9, 2] <- 0; put("in", "Z", Z)                   # zero MAD, so bicor falls back to Pearson
for (fb in c("individual", "all")) tom(paste0("fallback/", fb), Z, corType = "bicor", pearsonFallback = fb)

A <- adjacency(X, power = 2); put("in", "A", A)
E <- B; E[1, ] <- E[, 1] <- 0; E[2, ] <- E[, 2] <- 0; E[2, 3] <- E[3, 2] <- 1; put("in", "E", E)   # no neighbour; one neighbour
put("cc", "A", clusterCoef(A)); put("cc", "B", clusterCoef(B)); put("cc", "E", clusterCoef(E))

T <- X; T[, 10] <- T[, 3]; T[, 11] <- -T[, 3]; put("in", "T", T)              # equal standard deviations
for (d in c("X", "M", "K", "T")) {
  x <- get(d); set.seed(1)
  for (net in nets) put("nn", paste("all", d, net, sep = "/"), quiet(nearestNeighborConnectivity(x, nNeighbors = 4, type = net, power = 2, verbose = 0)))
  put("nn", paste("pool", d, sep = "/"), quiet(nearestNeighborConnectivity(x, nNeighbors = 3, nLinks = 9, blockSize = 5, verbose = 0)))
  put("nn", paste("poolseed", d, sep = "/"), quiet(nearestNeighborConnectivity(x, nNeighbors = 3, nLinks = 9, setSeed = 4, verbose = 0)))
  put("nn", paste("nopool", d, sep = "/"), quiet(nearestNeighborConnectivity(x, nNeighbors = 21, nLinks = 9, sampleLinks = FALSE, verbose = 0)))
}
me <- multiData(T, M[1:9, ], X)
put("nnMS", "all", quiet(nearestNeighborConnectivityMS(me, nNeighbors = 4, power = c(2, 3, 4), type = "signed", verbose = 0)))
put("nnMS", "pool", quiet(nearestNeighborConnectivityMS(me, nNeighbors = 4, nLinks = 10, blockSize = 6, verbose = 0)))
put("nnMS", "bicor", quiet(nearestNeighborConnectivityMS(me, nNeighbors = 4, corFnc = "bicor", verbose = 0)))
finish("netvariants")
