#!/usr/bin/env Rscript
# projectiveKMeans, sizeRestrictedClusterMerge, consensusProjectiveKMeans.
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "refio.R"))
set.seed(11)
n <- 18; p <- 240
B <- matrix(rnorm(n * 9), n, 9); lab <- sample(c(rep(1:9, times = c(40, 30, 25, 20, 20, 15, 12, 10, 8)), rep(0, 60)))
mk <- function(B, sd = 0.9) sapply(seq_len(p), function(j) (if (lab[j]) B[, lab[j]] * sample(c(1, 1, -1), 1) else 0) + rnorm(n, sd = sd))
X1 <- mk(B); X2 <- mk(B + rnorm(n * 9, sd = 0.4))[1:15, ]; X3 <- mk(B + rnorm(n * 9, sd = 0.4))
XN <- X1; XN[sample(length(XN), 60)] <- NA
XB <- X1; XB[, c(5, 77)] <- 3; XB[4, 9] <- NA                     # two constant genes
XM <- X2; XM[1:9, 20] <- NA; XM[1:11, 30] <- NA; XM[sample(length(XM), 25)] <- NA
for (f in c("X1", "X2", "X3", "XN", "XB", "XM")) put("in", f, get(f))
pk <- function(k, ...) { r <- quiet(projectiveKMeans(...)); put("pk", paste0(k, "/clusters"), r$clusters); put("pk", paste0(k, "/centers"), r$centers) }
pk("basic", X1, preferredSize = 60, nCenters = 20); pk("default", X1, preferredSize = 80)
pk("signed", X1, preferredSize = 60, nCenters = 20, networkType = "signed"); pk("hybrid", X1, preferredSize = 45, nCenters = 25, networkType = "signed hybrid")
pk("inf", X1, preferredSize = 30, nCenters = 14, sizePenaltyPower = Inf); pk("tight", X1, preferredSize = 16, nCenters = 24, sizePenaltyPower = 2)
pk("seed", X3, preferredSize = 50, nCenters = 30, randomSeed = 7); pk("many", X3, preferredSize = 25, nCenters = 60)
pk("na", XN, preferredSize = 60, nCenters = 20); pk("nazero", XN, preferredSize = 60, nCenters = 20, imputeMissing = FALSE)
pk("bad", XB, preferredSize = 60, nCenters = 20, imputeMissing = FALSE)
set.seed(3); cl <- sample(rep(1:24, 10)); cl[cl == 24] <- 23; cl[which(cl == 23)[1]] <- 24; put("in", "cl", cl)   # cluster 24 has one gene
tie <- X1; tie[, cl == 7] <- X1[, cl == 2][, 1:sum(cl == 7)]; tie[, cl == 9] <- tie[, cl == 7][, 1:sum(cl == 9)]; put("in", "tie", tie)
sm <- function(k, ...) { r <- quiet(sizeRestrictedClusterMerge(...)); put("sm", paste0(k, "/clusters"), r$clusters); put("sm", paste0(k, "/centers"), r$centers) }
sm("basic", X1, cl, maxSize = 50); sm("signed", X1, cl, maxSize = 35, networkType = "signed"); sm("exact", X1, cl, maxSize = 40)
sm("small", X1, cl, maxSize = 15); sm("na", XN, cl, maxSize = 50); sm("all", X1, cl, maxSize = 239)
ctr <- X3[, 1:24]; put("in", "ctr", ctr)
sm("given", X1, cl, clusterSizes = table(cl), centers = ctr, maxSize = 40)
# Some clusters start at or above the limit.
cu <- ifelse(cl <= 8, 1, cl - 7); put("in", "cu", cu); sm("uneven", X1, cu, maxSize = 45)
D2 <- multiData(a = X1, b = X2); D3 <- multiData(a = X1, b = X2, c = X3); DM <- multiData(a = XN, b = XM)
D4 <- multiData(a = X1, b = X2, c = X3, d = X3[n:1, ])
ck <- function(k, ...) {
  r <- quiet(consensusProjectiveKMeans(...)); put("ck", paste0(k, "/clusters"), r$clusters); put("ck", paste0(k, "/unmerged"), r$unmergedClusters)
  for (s in seq_along(r$centers)) { put("ck", paste0(k, "/centers", s), as.matrix(r$centers[[s]]$data)); put("ck", paste0(k, "/ucenters", s), r$unmergedCenters[[s]]$data) }
}
ck("two", D2, preferredSize = 60, nCenters = 20); ck("three", D3, preferredSize = 50, nCenters = 24, networkType = "signed")
ck("mean", D3, preferredSize = 60, nCenters = 20, useMean = TRUE); ck("four", D4, preferredSize = 60, nCenters = 20)
ck("one", multiData(a = X1), preferredSize = 60, nCenters = 20); ck("default", D2, preferredSize = 100, randomSeed = 5)
ck("miss", DM, preferredSize = 60, nCenters = 20); ck("miss7", DM, preferredSize = 60, nCenters = 20, randomSeed = 7)
ck("misszero", DM, preferredSize = 60, nCenters = 20, imputeMissing = FALSE)
# Distances left over from earlier iterations decide these.
pk("stale", X3[3:12, ], preferredSize = 20, nCenters = 12, networkType = "signed")
ck("stale", multiData(a = X1[1:15, ], b = X2), preferredSize = 8, nCenters = 20, sizePenaltyPower = 2, networkType = "signed")
for (i in 1:18) { nc <- c(12, 16, 20)[1 + i %% 3]; ps <- c(12, 14, 16, 18, 20, 25)[1 + i %% 6]; put("in", paste0("full", i), c(nc, ps))
  ck(paste0("full", i), multiData(a = X1, b = X2), preferredSize = ps, nCenters = nc, randomSeed = i, sizePenaltyPower = 1) }
pk("default2", X1, preferredSize = 40); ck("default2", D2, preferredSize = 3000)
one <- cl; one[which(cl == 23)[1:3]] <- c(25, 26, 24); put("in", "one", one); sm("tiny", X1, one, maxSize = 1.5)
XS <- X2; XS[4, 1:150] <- NA; put("in", "XS", XS); ck("badsample", multiData(a = X1, b = XS), preferredSize = 60, nCenters = 20)
XC <- X2; XC[, c(5, 50)] <- 1; put("in", "XC", XC); ck("const", multiData(a = X1, b = XC), preferredSize = 60, nCenters = 20, checkData = FALSE, imputeMissing = FALSE)
# Small clusters and strong penalties, so that moves are often refused.
set.seed(98); pick <- function(v) v[[sample(length(v), 1)]]
for (i in 1:60) {
  d <- 1 + i %% 3; rows <- pick(list(1:15, 1:8, 3:12)); o <- list(preferredSize = pick(c(8, 12, 16, 20, 30, 45)), nCenters = pick(c(12, 20, 30, 45, 60)), sizePenaltyPower = pick(c(1, 2, 4, Inf)))
  signed <- sample(0:1, 1); a <- c(o, list(networkType = if (signed) "signed" else "unsigned"))
  r <- quiet(if (d == 1) do.call(projectiveKMeans, c(list(X1[rows, ]), a)) else if (d == 2) do.call(projectiveKMeans, c(list(X3[rows, ]), a)) else
             do.call(consensusProjectiveKMeans, c(list(multiData(X1[rows, ], X2[rows, ])), a)))
  put("grid", paste0(i, "/o"), c(rows[1], rows[length(rows)], unlist(o), signed)); put("grid", paste0(i, "/c"), r$clusters)
  if (d == 3) put("grid", paste0(i, "/u"), r$unmergedClusters)
}
L <- c(3, 1, 1, 2, 3, 3, 5, 5, 4, 7, 7); put("in", "L", L); put("sm", "order", WGCNA:::.orderLabelsBySize(L))
finish("kmeans")
