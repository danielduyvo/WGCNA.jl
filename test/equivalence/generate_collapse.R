#!/usr/bin/env Rscript
# collapseRows, collapseRowsUsingKME and overlapTableUsingKME.
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "refio.R"))
set.seed(71)
g <- sort(sprintf("gene%02d", c(1, 2, 2, 3, 3, 3, 4, 4, 4, 4, 5, 5, 5, 5, 5, 6, 7, 7)))
n <- length(g); m <- 14; id <- sprintf("p%02d", sample(n))
b <- matrix(rnorm(7 * m), 7, m)
D <- b[match(g, unique(g)), ] + 0.5 * matrix(rnorm(n * m), n, m) + rnorm(n, 0, 0.3)
o <- sample(n); g <- g[o]; id <- id[o]; rownames(D) <- id
DN <- D; DN[cbind(c(2, 2, 5, 9, 9, 9, 14), c(1, 4, 3, 2, 6, 7, 12))] <- NA; DN[7, 1:13] <- NA
gb <- g; gb[4] <- ""; gb[11] <- NA
for (nm in c("D", "DN", "g", "id", "gb")) put("input", nm, get(nm))
cr <- function(case, d, grp = g, ...) {
  r <- quiet(collapseRows(d, grp, id, ...))
  put(case, "out", unname(r$datETcollapsed)); put(case, "rows", rownames(r$datETcollapsed))
  put(case, "g2r", unname(r$group2row)); put(case, "sel", as.numeric(r$selectedRow))
}
for (me in c("MaxMean", "maxRowVariance", "MinMean", "absMinMean", "absMaxMean", "Average", "ME")) cr(me, D, method = me)
cr("function", D, method = "function", methodFunction = function(x) apply(x, 2, max))
cr("conn", D, connectivityBasedCollapsing = TRUE); cr("conn4", D, connectivityBasedCollapsing = TRUE, connectivityPower = 4)
cr("missing", DN); cr("missingkeep", DN, selectFewestMissing = FALSE)
cr("missingconn", DN, connectivityBasedCollapsing = TRUE, selectFewestMissing = FALSE)
DL <- D; DL[which(g == "gene01"), 1:13] <- NA; put("input", "DL", DL)   # 13 of 14 missing: group dropped
cr("lonely", DL)
cr("blank", D, gb)
for (t in c(0.5, 0.8, 0.9)) cr(paste0("thresh", t), D, thresholdCombine = t)
K <- round(matrix(runif(n * 3, -1, 1), n, 3), 1); colnames(K) <- c("a", "b", "c"); put("input", "K", K)
kr <- function(case, ...) { r <- collapseRowsUsingKME(K, g, ...)
  put(case, "out", unname(r$MMcollapsed)); put(case, "g2r", unname(r$group2Row)); put(case, "sel", as.numeric(r$selectedRow)) }
kr("kme", Pin = id); kr("kme2", Pin = id, kMEcols = 2:3)

p <- 60; f <- matrix(rnorm(20 * 3), 20, 3); c1 <- rep(c("blue", "brown", "grey"), each = 20)
mk <- function(cc, s) { set.seed(s); x <- f[, match(cc, c("blue", "brown", "grey"))] * rep(ifelse(cc == "grey", 0, 1), each = 20) + matrix(rnorm(20 * p), 20, p); x }
X1 <- mk(c1, 1); c2 <- c1; c2[c(3, 25, 44, 58)] <- c("brown", "blue", "blue", "brown"); X2 <- mk(c2, 2)
colnames(X1) <- sprintf("g%03d", 1:p); colnames(X2) <- sprintf("g%03d", 6:(p + 5))
for (nm in c("X1", "X2", "c1", "c2")) put("input", nm, get(nm))
put("input", "n1", colnames(X1)); put("input", "n2", colnames(X2))
ov <- function(case, ...) {
  r <- quiet(overlapTableUsingKME(..., name1 = "A", name2 = "B"))
  put(case, "p", unname(r$PvaluesHypergeo)); put(case, "rows", rownames(r$PvaluesHypergeo)); put(case, "cols", colnames(r$PvaluesHypergeo))
  put(case, "common", r$AllCommonGenes); put(case, "names", names(r$OverlappingGenes))
  put(case, "overlap", sapply(r$OverlappingGenes, paste, collapse = ","))
}
ov("ov.assigned", X1, X2, c1, c2); ov("ov.grey", X1, X2, c1, c2, omitGrey = FALSE)
ov("ov.kme", X1, X2, c1, c2, cutoffMethod = "kME", cutoff = 0.6)
ov("ov.num", X1, X2, c1, c2, cutoffMethod = "numGenes", cutoff = 15)
ov("ov.p", X1, X2, c1, c2, cutoffMethod = "pvalue", cutoff = 0.01)
k1 <- cor(X1, moduleEigengenes(X1, c1)$eigengenes); k2 <- cor(X2, moduleEigengenes(X2, c2)$eigengenes)
put("input", "k1", k1); put("input", "k2", k2); put("input", "kn", colnames(k1))
ov("ov.table", k1, k2, c1, c2, cutoffMethod = "kME", cutoff = 0.5, datIsExpression = FALSE)
finish("collapse")
