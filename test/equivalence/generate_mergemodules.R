#!/usr/bin/env Rscript
# multiSetMEs, mergeCloseModules, moduleMergeUsingKME and the small eigengene functions.
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "refio.R"))
set.seed(41)
n <- 16; p <- 120
B <- matrix(rnorm(n * 12), n, 12)
# Twelve modules in groups of near-duplicates, so merging takes more than one round.
B[, 2] <- B[, 1] + rnorm(n, sd = 0.35); B[, 3] <- B[, 1] + rnorm(n, sd = 0.7); B[, 5] <- B[, 4] + rnorm(n, sd = 0.3)
B[, 7] <- -B[, 6] + rnorm(n, sd = 0.3); B[, 9] <- B[, 8] + rnorm(n, sd = 0.5); B[, 10] <- B[, 9] + rnorm(n, sd = 0.5)
lab <- c(rep(1:12, times = c(12, 6, 7, 9, 8, 7, 9, 6, 7, 8, 5, 10)), rep(0, 26)); lab <- sample(lab)
mk <- function(B) sapply(seq_len(p), function(j) (if (lab[j]) B[, lab[j]] else 0) + rnorm(n, sd = 0.8))
X1 <- mk(B); X2 <- mk(B + rnorm(n * 12, sd = 0.25)); X3 <- mk(B + rnorm(n * 12, sd = 0.4))[1:13, ]
X3[sample(length(X3), 30)] <- NA
colr <- labels2colors(lab)
for (f in c("X1", "X2", "X3", "lab", "colr")) put("in", f, get(f))
D <- multiData(a = X1, b = X2, c = X3)
nm <- function(x) if (is.null(x)) "none" else names(x)
putME <- function(k, M) for (s in seq_along(M)) {
  m <- M[[s]]; f <- paste0(k, "/", s)
  put("me", paste0(f, "/names"), names(m$data)); put("me", paste0(f, "/data"), m$data)
  put("me", paste0(f, "/ae"), m$averageExpr); put("me", paste0(f, "/ve"), m$varExplained)
  put("me", paste0(f, "/flags"), as.numeric(c(m$validMEs, m$isPC, m$isHub, m$validAEs, m$allOK, m$allPC, m$allAEOK)))
  put("me", paste0(f, "/colors"), m$validColors)
}
putME("num", multiSetMEs(D, universalColors = lab, verbose = 0))
putME("col", multiSetMEs(D, universalColors = colr, excludeGrey = TRUE, nPC = 3, verbose = 0))
bySet <- cbind(lab, rev(lab), ifelse(lab > 5, 1, lab)); put("in", "bySet", bySet)
putME("bySet", multiSetMEs(D, bySet, verbose = 0))
ug <- which(lab %in% c(0, 2, 5, 12)); put("in", "ug", ug)
putME("genes", multiSetMEs(D, universalColors = lab, useGenes = ug, verbose = 0))
# Module 3 fails in the second set only.
Y2 <- X2; Y2[, lab == 3] <- NA; put("in", "Y2", Y2); DY <- multiData(a = X1, b = Y2)
putME("trap", quiet(multiSetMEs(DY, universalColors = lab, trapErrors = TRUE, verbose = 0)))
putME("trapall", quiet(multiSetMEs(DY, universalColors = lab, trapErrors = TRUE, returnValidOnly = FALSE, verbose = 0)))

# Without the hub fallback module 3 fails in one set and module 7 in the other, so both are invalid everywhere.
Y1 <- X1; Y1[2, which(lab == 7)] <- NA; put("in", "Y1", Y1); DZ <- multiData(a = Y1, b = Y2)
putME("fail", quiet(multiSetMEs(DZ, universalColors = lab, trapErrors = TRUE, subHubs = FALSE, impute = FALSE, verbose = 0)))
putME("failall", quiet(multiSetMEs(DZ, universalColors = lab, trapErrors = TRUE, returnValidOnly = FALSE, subHubs = FALSE, impute = FALSE, verbose = 0)))
putME("failbyset", quiet(multiSetMEs(DZ, cbind(lab, lab), trapErrors = TRUE, returnValidOnly = FALSE, subHubs = FALSE, impute = FALSE, verbose = 0)))

putTree <- function(k, t) if (is.null(t)) put("merge", k, "none") else { put("merge", paste0(k, "/merge"), t$merge); put("merge", paste0(k, "/height"), t$height); put("merge", paste0(k, "/order"), t$order); put("merge", paste0(k, "/labels"), t$labels) }
merge <- function(k, x, ...) {
  r <- quiet(mergeCloseModules(x, ..., verbose = 0))
  put("merge", paste0(k, "/colors"), r$colors)
  putTree(paste0(k, "/dendro"), r$dendro); putTree(paste0(k, "/old"), r$oldDendro)
  one <- is.matrix(x)
  for (w in c("oldMEs", "newMEs")) {
    m <- r[[w]]; if (is.null(m)) { put("merge", paste(k, w, sep = "/"), "none"); next }
    if (!one) m <- m[[length(m)]]$data
    put("merge", paste(k, w, "names", sep = "/"), names(m)); put("merge", paste(k, w, sep = "/"), m)
  }
}
for (h in c(0.05, 0.15, 0.25, 0.45, 0.9)) { merge(paste0("one", h), X1, lab, cutHeight = h); merge(paste0("cons", h), D, colr, cutHeight = h) }
merge("noiter", X1, lab, cutHeight = 0.25, iterate = FALSE)
merge("relabel", X1, lab, cutHeight = 0.25, relabel = TRUE); merge("relabelc", X1, colr, cutHeight = 0.25, relabel = TRUE)
merge("relabelseq", X1, colr, cutHeight = 0.25, relabel = TRUE, colorSeq = LETTERS)
tied <- lab; tied[which(lab == 0)[1:3]] <- 11; tied[which(lab == 0)[4]] <- 3; put("in", "tied", tied)      # equal module sizes
merge("relabeltie", X1, tied, cutHeight = 0.01, relabel = TRUE)
merge("abs", X1, lab, cutHeight = 0.25, useAbs = TRUE); merge("bicor", D, lab, cutHeight = 0.3, corFnc = "bicor", corOptions = list(use = "p", maxPOutliers = 0.1))
merge("quant", D, lab, cutHeight = 0.25, consensusQuantile = 0.4)
merge("nonew", X1, lab, cutHeight = 0.25, getNewMEs = FALSE); merge("nograyME", X1, lab, cutHeight = 0.25, getNewUnassdME = FALSE)
merge("unchanged", X1, lab, cutHeight = 0, getNewUnassdME = FALSE)
merge("unassd", X1, lab, cutHeight = 0.25, unassdColor = 12)
merge("noneleft", X1, ifelse(lab %in% 1:3, lab, 0), cutHeight = 0.9); merge("single", X1, ifelse(lab == 4, 4, 0))
# Supplied eigengenes: used when their number matches the labels, else recomputed.
E <- moduleEigengenes(X1, lab)$eigengenes; merge("given", X1, lab, MEs = E, cutHeight = 0.25)
merge("givenfew", X1, lab, MEs = E[, 2:6], cutHeight = 0.25)
merge("givenmulti", D, lab, MEs = multiSetMEs(D, universalColors = lab, verbose = 0), cutHeight = 0.25)

put("small", "cut", sapply(c(3, 4, 5, 10, 30, 100, 500), function(i) quiet(dynamicMergeCut(i))))
put("small", "cut2", sapply(c(5, 40), function(i) quiet(dynamicMergeCut(i, mergeCor = 1, Zquantile = 1.96)))); put("small", "cut0", dynamicMergeCut(50, mergeCor = 0))
v <- propVarExplained(X3, lab, moduleEigengenes(X1, lab)$eigengenes[1:13, 13:1]); put("small", "pve", v); put("small", "pvenames", names(v))
put("small", "pveb", propVarExplained(X1, colr, moduleEigengenes(X1, colr)$eigengenes, corFnc = "bicor", corOptions = "use = 'p', maxPOutliers = 0.05"))
tr <- function(k) data.frame(trait = rnorm(k)); T3 <- multiData(tr(n), tr(n), tr(13)); T3[[2]]$data[4, 1] <- NA
for (s in 1:3) put("in", paste0("trait", s), as.matrix(T3[[s]]$data))
a <- addTraitToMEs(multiSetMEs(D, universalColors = lab, verbose = 0), T3); put("small", "addtrait", a[[3]]$data); put("small", "addtraitnames", names(a[[3]]$data))
sig <- function(k, ...) { r <- quiet(multiData.eigengeneSignificance(D, T3, lab, ...)); for (f in names(r)) if (!is.null(r[[f]])) put("sig", paste(k, f, sep = "/"), r[[f]]); put("sig", paste0(k, "/rows"), rownames(r$p.value)); put("sig", paste0(k, "/sets"), colnames(r$p.value)) }
sig("a", getQvalues = TRUE); sig("grey", excludeGrey = FALSE, setNames = c("x", "y", "z")); sig("use", useModules = c(12, 3, 10))
sig("bicor", corAndPvalueFnc = bicorAndPvalue, corOptions = list(maxPOutliers = 0.1), multiEigengenes = multiSetMEs(D, universalColors = lab, verbose = 0))
K <- cor(X1, B[, 1:4]); K[3, 1] <- NA; K <- cbind(K, 0, NA); GS <- rnorm(p); GS[5] <- NA; put("in", "K", K); put("in", "GS", GS)
put("small", "hub", quiet(hubGeneSignificance(K, GS)))
XA <- X3; XA[, 7] <- 1; put("in", "XA", XA); put("small", "align", alignExpr(XA)); put("in", "y", B[1:13, 2]); put("small", "aligny", alignExpr(XA, B[1:13, 2]))

# moduleMergeUsingKME: larger modules, some overlapping.
q <- 260; mm <- sample(rep(c("grey", "blue", "brown", "green", "red", "tan", "pink"), times = c(60, 50, 40, 36, 34, 32, 8)))
G <- matrix(rnorm(n * 7), n, 7, dimnames = list(NULL, c("grey", "blue", "brown", "green", "red", "tan", "pink")))
G[, "brown"] <- G[, "blue"] + rnorm(n, sd = 0.4); G[, "green"] <- G[, "blue"] + rnorm(n, sd = 0.5); G[, "tan"] <- G[, "red"] + rnorm(n, sd = 0.4); G[, "grey"] <- 0
XK <- sapply(seq_len(q), function(j) G[, mm[j]] + rnorm(n, sd = 0.9)); XK[sample(length(XK), 40)] <- NA; XK[, 5] <- XK[, 6] + 0
put("in", "XK", XK); put("in", "mm", mm)
km <- function(k, ...) { r <- quiet(moduleMergeUsingKME(...)); put("kme", paste0(k, "/colors"), r$moduleColors); put("kme", paste0(k, "/log"), if (is.null(r$mergeLog)) "none" else unname(r$mergeLog)) }
km("a", XK, mm); km("low", XK, mm, mergePercent = 10); km("thresh", XK, mm, threshPercent = 80, mergePercent = 20); km("num", XK, mm, threshNumber = 15, mergePercent = 15)
km("noreassign", XK, mm, reassignModules = FALSE); km("nogrey", XK, mm, convertGrey = FALSE, mergePercent = 15); km("neither", XK, mm, convertGrey = FALSE, reassignModules = FALSE, mergePercent = 5)
km("omit", XK, mm, omitColors = c("grey", "tan"), mergePercent = 15); km("scale", XK, mm, reassignScale = 0.8)
E <- moduleEigengenes(XK, mm, excludeGrey = TRUE)$eigengenes; put("in", "EK", E); put("in", "EKnames", names(E)); km("given", XK, mm, ME = E[, 6:1]); km("subset", XK, mm, ME = E[, c(1, 3, 5)], mergePercent = 10)
for (i in 1:6) {                                             # noisier: several merges and rounds
  set.seed(i); k <- 5 + i; H <- matrix(rnorm(n * 3), n, 3); m <- sample(c("grey", standardColors(k)), 240, TRUE, prob = c(2, k:1))
  Q <- H[, rep(1:3, length.out = k + 1)] + matrix(rnorm(n * (k + 1), sd = 0.6), n); colnames(Q) <- c("grey", standardColors(k)); Q[, 1] <- 0
  x <- sapply(m, function(l) Q[, l] + rnorm(n, sd = 1.1)); dimnames(x) <- NULL; put("in", paste0("XQ", i), signif(x, 4)); put("in", paste0("mq", i), m); x <- signif(x, 4)
  km(paste0("noisy", i), x, m); km(paste0("noisylow", i), x, m, mergePercent = 12, threshPercent = 30 + 10 * i)
  if (i %in% c(3, 5)) for (mp in 5:34) km(paste0("grid", i, "/", mp), x, m, mergePercent = mp)
}
lv <- c(1, 2, 10, 3, 11, 0); XL <- X1[, 1:48]; put("levels", "names", names(moduleEigengenes(XL, rep(lv, 8))$eigengenes))
finish("mergemodules")
