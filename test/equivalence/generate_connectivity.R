#!/usr/bin/env Rscript
# Options of the soft-threshold and connectivity functions, dist with missing data, correlation
# p-values for very few samples, label matching, and eigengenes of modules with constant genes.
source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))), "refio.R"))
# In one block, so that it is parsed as a whole: WGCNA calls browser() when a fit fails, which in a
# script reads the following lines as debugger input and goes on.
local({
set.seed(7)
n <- 16; p <- 30
f <- matrix(rnorm(n * 3), n)
X <- f[, rep(1:3, each = 10)] * rep(runif(p, 0.3, 1.5), each = n) + matrix(rnorm(n * p), n)
X[cbind(sample(n, 5), 1:5)] <- 8                      # outliers, so that maxPOutliers matters
M <- X; M[sample(length(M), 25)] <- NA; M[1:12, 7] <- NA; M[1:9, 8] <- NA       # 4 and 7 samples left
W <- matrix(runif(n * p), n); W[3, ] <- 0.01
colors <- rep(c("blue", "brown", "grey", "red"), c(10, 8, 10, 2))
put("in", "X", X); put("in", "M", M); put("in", "W", W); put("in", "colors", colors)

opts <- list(plain = list(), bicor = list(corFnc = "bicor", corOptions = list(use = "p", maxPOutliers = 0.05)),
             cosine = list(corOptions = list(use = "p", cosine = TRUE)), weighted = list(weights = W))
text <- c(bicor = "use = 'p', maxPOutliers = 0.05", cosine = "use = 'p', cosine = TRUE")
for (d in c("X", "M")) for (o in names(opts)) for (type in c("unsigned", "signed", "signed hybrid")) {
  id <- paste(d, o, type); a <- opts[[o]]; D <- get(d)
  s <- quiet(do.call(pickSoftThreshold, c(list(D, networkType = type, moreNetworkConcepts = TRUE, blockSize = 7,
         powerVector = c(6, 1, 2.5, 3, 12), RsquaredCut = 0.3), a)))
  put(id, "soft", s$fitIndices); put(id, "estimate", s$powerEstimate)
  b <- a; if (o %in% names(text)) b$corOptions <- text[[o]]
  put(id, "k", quiet(do.call(softConnectivity, c(list(D, type = type, blockSize = 7), b))))
  put(id, "k6", quiet(do.call(softConnectivity, c(list(D, type = type, power = 6, minNSamples = 13), b))))
  for (scale in c(FALSE, TRUE))
    put(id, paste0("within", scale), quiet(do.call(intramodularConnectivity.fromExpr, c(list(D, colors, networkType = type, scaleByMax = scale), b))))
}
put("distance", "within", quiet(intramodularConnectivity.fromExpr(X, colors, networkType = "distance", getWholeNetworkConnectivity = FALSE)))
put("distance", "adjacency", quiet(adjacency(M, type = "distance")))

K <- X; K[, 3] <- 1; put("in", "K", K)                       # a constant gene
put("constant gene", "soft", quiet(pickSoftThreshold(K, powerVector = 1:4))$fitIndices)
put("constant gene", "k", quiet(softConnectivity(K)))

S <- cor(X); S <- (S + t(S)) / 2; put("in", "S", S)
for (type in c("unsigned", "signed", "signed hybrid", "distance")) put(paste("sim", type), "adjacency", quiet(adjacency.fromSimilarity(S, type = type)))
s <- quiet(pickSoftThreshold.fromSimilarity(S, powerVector = c(1.5, 2, 2.5, 4))); put("sim", "soft", s$fitIndices); put("sim", "estimate", s$powerEstimate)
h <- quiet(pickHardThreshold.fromSimilarity(abs(S), cutVector = seq(0.1, 0.5, 0.1))); put("sim", "hard", h$fitIndices[, -2]); put("sim", "cut", h$cutEstimate)

D <- matrix(sample(c(0, 0, 1, 2.5, -3, NA), 8 * 9, TRUE), 8); D[, 7:8] <- 0; D[, 9] <- NA; put("in", "D", D)
for (m in c("euclidean", "manhattan", "binary", "maximum", "canberra", "minkowski")) put("dist", m, as.matrix(dist(t(D), m, p = 3)))

few <- matrix(c(1, 2, NA, 4, 3, 1, 5, 9, 2, NA, NA, 7, NA, NA, NA), 3); put("in", "few", few)
for (alt in c("two.sided", "less", "greater")) { r <- quiet(corAndPvalue(few, alternative = alt)); for (x in names(r)) put(paste("few", alt), x, r[[x]]) }

pairs <- list(numbers = list(rep(0:4, 8), rep(c(0, 3, 7, 9), each = 10)), strings = list(rep(c("a", "b", "grey", "d"), each = 10), rep(c("x", "grey", "red", "blue", "blue"), each = 8)),
  single = list(rep(1, 8), rep(2, 8)), toNumbers = list(rep(c("a", "b", "c"), each = 6), rep(c(5, 1, 2), each = 6)),
  toStrings = list(c(rep(1:3, each = 6), NA), c(rep(c("x", "y", "blue"), each = 6), "x")), noReference = list(1:3, c(0, 0, 0)),
  gaps = list(c(1,1,1,1,2,2,2,2,3,3,3,3,4,4,NA,5,5,5), c(7,7,7,7,8,8,8,8,9,9,9,NA,NA,NA,7,0,0,0)),
  gapsSource = list(c(rep(1:2, each = 6), NA, NA, NA), c(rep(3:4, each = 6), 5, 5, 5)),
  last = list(rep(c("s", "t", "grey"), c(30, 10, 56)), rep(c("x", "y", "grey", "y", "grey"), c(16, 14, 0, 6, 60))),
  matrix = list(cbind(rep(1:4, each = 6), rep(c(2, 1, 9, 0), each = 6), rep(1:6, 4)), rep(c(4, 3, 2, 1), each = 6)))
for (x in names(pairs)) { put(paste("match", x), "source", as.matrix(pairs[[x]][[1]])); put(paste("match", x), "reference", pairs[[x]][[2]])
  put(paste("match", x), "result", matchLabels(pairs[[x]][[1]], pairs[[x]][[2]])) }

A <- cbind(1:10, -(1:10), c(1:9, 0)); put("in", "A", A)       # perfect correlations of both signs
for (alt in c("two.sided", "less", "greater")) { r <- quiet(corAndPvalue(A, alternative = alt)); for (x in names(r)) put(paste("perfect", alt), x, r[[x]])
  r <- quiet(bicorAndPvalue(A, alternative = alt)); for (x in names(r)) put(paste("perfect bicor", alt), x, r[[x]]) }

C <- X[, 1:8]; C[, c(2, 6)] <- 5; put("in", "C", C)
for (scale in c(TRUE, FALSE)) { e <- quiet(moduleEigengenes(C, rep(1:2, each = 4), scale = scale)); put(paste("constant", scale), "ME", e$eigengenes); put(paste("constant", scale), "AE", e$averageExpr); put(paste("constant", scale), "VE", e$varExplained) }

for (f in c("cor", "bicor")) { o <- if (f == "cor") list(use = "p", cosine = TRUE) else list(use = "p", maxPOutliers = 0.05)
  put("branch", f, c(branchEigengeneDissim(X, 1:5, 11:16, corFnc = f, corOptions = o), branchEigengeneDissim(X, 1:5, 11:16, corFnc = f, corOptions = o, signed = FALSE),
                     branchEigengeneSimilarity(X, 1:5, 11:16, networkOptions = list(corFnc = f, corOptions = o, networkType = "signed")))) }
nolabel <- c(rep(1, 10), rep(NA, 4), rep(3, 10), 0, 0, rep(2, 4)); put("in", "nolabel", nolabel)
for (x in list(list("numbers", nolabel, 0), list("strings", c("grey", "blue", "brown", "red")[nolabel + 1], "grey"))) for (cut in c(0.2, 0.9)) for (re in c(FALSE, TRUE)) {
  # On the labelled genes alone: in R, a missing label puts empty genes into every module.
  has <- !is.na(nolabel); all <- x[[2]]; all[has] <- quiet(mergeCloseModules(X[, has], x[[2]][has], cutHeight = cut, relabel = re))$colors
  put(paste("nolabel", x[[1]], cut, re), "colors", all) }
put("nolabel", "ME", quiet(moduleEigengenes(X[, !is.na(nolabel)], nolabel[!is.na(nolabel)]))$eigengenes)      # what R means to calculate
put("colors", "logical", labels2colors(c(FALSE, TRUE, TRUE)))
put("colors", "numbers", labels2colors(c(10, NA, 2, 0)))

for (x in list((1:40)^2, c(rep(1, 9), 2, 3, 50), 1 + (1:12) * 1e-6, c(0, 0, 0, 1, 4, 9))) for (first in c(FALSE, TRUE)) {
  id <- paste("fit", length(x), first); put(id, "k", x); put(id, "fit", quiet(scaleFreeFitIndex(x, removeFirst = first))) }
finish("connectivity")
})
