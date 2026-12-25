#!/usr/bin/env Rscript
# branchSplit, branchSplit.dissim, splits from stability labels, mtd.branchEigengeneDissim.
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "refio.R"))
set.seed(51)
n <- 30; p <- 150
b <- matrix(rnorm(n * 3), n, 3); b[, 2] <- b[, 1] * 0.8 + b[, 2] * 0.6
who <- rep(1:3, c(60, 40, 50))
X <- scale(sapply(1:p, function(j) b[, who[j]] * sample(c(1, -1), 1, prob = c(0.8, 0.2)) + rnorm(n, sd = runif(1, 0.4, 1.3)))); put("in", "X", X)
pairs <- list(ab = list(1:60, 61:100), ac = list(1:60, 101:150), same = list(1:30, 31:60), small = list(61:66, 101:150), bc = list(100:61, 101:120), tiny = list(1:4, 101:105))
for (k in names(pairs)) { put("pairs", paste0(k, "1"), pairs[[k]][[1]]); put("pairs", paste0(k, "2"), pairs[[k]][[2]]) }
sp <- function(k, ...) {
  r <- quiet(branchSplit(X, ...)); put("split", paste0(k, "/v"), c(r$criterion, r$split)); put("split", paste0(k, "/middle"), if (is.null(r$middleCounts)) "none" else r$middleCounts)
  for (i in 1:2) { put("split", paste0(k, "/counts", i), r$histograms[[i]]$counts); put("split", paste0(k, "/mids", i), r$histograms[[i]]$mids) }
}
for (k in names(pairs)) { P <- pairs[[k]]; sp(k, P[[1]], P[[2]]); sp(paste0(k, "/s"), P[[1]], P[[2]], signed = TRUE, discardProp = 0, nConsideredPCs = 2); sp(paste0(k, "/c"), P[[1]], P[[2]], minCentralProp = 0.4, discardProp = 0.1, nConsideredPCs = 4) }

# Points on, and just above, histogram breaks; quantiles to the last bit among ties.
for (nb in c(3, 5, 9)) { br <- 0.1 + (0:(nb - 1)) * 0.7 / (nb - 1); h <- diff(br)[1]; x <- c(br, br[-nb] + h * 0.5e-7, br[-nb] + h * 1e-5, br[2] + h / 2)
  put("edge", paste0("x", nb), x); put("edge", paste0("br", nb), br); put("edge", paste0("n", nb), hist(x, breaks = br, plot = FALSE)$counts) }
qv <- cbind(rep(c(0.1, 0.3, 0.7), 5), round(runif(15), 1), runif(15)); qp <- c(0, 0.05, 0.1, 0.23, 1/3, 0.45, 0.61, 0.87, 1); put("edge", "qv", qv); put("edge", "qp", qp)
put("edge", "stats", sapply(1:3, function(j) quantile(qv[, j], qp))); put("edge", "matrixStats", t(matrixStats::colQuantiles(qv, probs = qp)))

D <- 1 - abs(cor(X)); R <- round(D, 1); put("in", "R", R)              # R has many ties
for (m in c("D", "R")) for (k in names(pairs)) for (u in c(0.1, 0.25, 1)) for (mn in c(3, 5, 12)) {
  r <- quiet(branchSplit.dissim(get(m), pairs[[k]][[1]], pairs[[k]][[2]], u, minNumberInSplit = mn, getDetails = TRUE))
  put("dissim", paste(m, k, u, mn, sep = "/"), c(r$split, unlist(r$distances))); }
put("dissim", "flat", branchSplit.dissim(matrix(0.5, 20, 20), 1:9, 10:20, 0.3)); F2 <- matrix(0.5, 20, 20); F2[1:9, 10:20] <- F2[10:20, 1:9] <- 0.9; put("dissim", "tied", branchSplit.dissim(F2, 1:9, 10:20, 0.3))

L <- sapply(1:6, function(i) { l <- who; f <- sample(p, 40); l[f] <- sample(0:4, 40, TRUE); l }); L[, 6] <- who; put("in", "L", L)
for (k in names(pairs)) for (ig in list(0, c(0, 2), 99)) { P <- pairs[[k]]; f <- paste(k, paste(ig, collapse = "+"), sep = "/")
  put("stab", f, c(branchSplitFromStabilityLabels(P[[1]], P[[2]], L, ignoreLabels = ig), branchSplitFromStabilityLabels.prediction(P[[1]], P[[2]], L, ignoreLabels = ig), quiet(branchSplitFromStabilityLabels.individualFraction(P[[1]], P[[2]], L, ignoreLabels = ig)))) }

M <- multiData(X[1:12, ], X[10:25, ], X[15:30, ])
for (k in names(pairs)) { P <- pairs[[k]]; g <- function(...) mtd.branchEigengeneDissim(M, P[[1]], P[[2]], ...); put("mtd", k, c(g(), g(consensusQuantile = 0.3), g(consensusQuantile = 0.3, reproduceQuantileError = TRUE), g(signed = FALSE))) }
finish("splits")
