#!/usr/bin/env Rscript
# Trait screening: Cox models, numeric traits, meta-analysis, prediction success, network screening.
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "refio.R"))
suppressPackageStartupMessages({ library(survival); library(Hmisc) }); cor <- WGCNA::cor
ns <- asNamespace("WGCNA")
patch <- function(f, old, new, n = 1) { s <- paste(deparse(get(f, ns), width.cutoff = 500), collapse = "\n"); stopifnot(length(gregexpr(old, s, fixed = TRUE)[[1]]) == n, grepl(old, s, fixed = TRUE)); g <- eval(parse(text = gsub(old, new, s, fixed = TRUE)), ns); assignInNamespace(f, g, "WGCNA") }
# A single eigengene is dropped to a vector, on which signedKME fails.
patch("networkScreeningGS", "datMEBatch = datME[, restindex]", "datMEBatch = datME[, restindex, drop = FALSE]")
tab <- function(case, k, d, id = TRUE) { if (id) d <- d[, -1, drop = FALSE]; put(case, paste0(k, "/names"), colnames(d)); put(case, paste0(k, "/v"), as.matrix(d)) }
inp <- function(k, x) { put("in", k, x); invisible(x) }

## Cox models
set.seed(11); n <- 70; p <- 45
Z <- matrix(rnorm(n * p), n); tm <- rexp(n, exp(0.7 * Z[, 1] - 0.5 * Z[, 2])); cens <- rexp(n, 0.5)
ev <- as.numeric(tm <= cens); tm <- pmin(tm, cens)
Z[, 5] <- 3; Z[, 6] <- rbinom(n, 1, 0.4); Z[, 7] <- round(Z[, 7]); Z[3:9, 8] <- NA; Z[, 9] <- 1e4 + 50 * Z[, 9]; Z[4:n, 10] <- NA; Z[, 11] <- NA
Z[, 12] <- ifelse(ev == 1, 1, 0) * (tm < median(tm))                      # its coefficient tends to infinity
tied <- ceiling(4 * tm) / 4; tn <- tm; tn[c(2, 30)] <- NA; en <- ev; en[7] <- NA
close <- tied + rep(c(0, 1e-10), length.out = n)
inp("Z", Z); inp("tm", tm); inp("tied", tied); inp("tn", tn); big <- 1e7 * close; inp("close", close); inp("big", big); inp("ev", ev); inp("en", en)
colnames(Z) <- paste0("X", 1:p)
times <- list(tm = tm, tied = tied, tn = tn, close = close, big = big); events <- list(ev = ev, en = en, tn = ev, all = rep(1, n))
for (a in names(times)) for (b in c("ev", "en", "all")) {
  k <- paste(a, b); T1 <- times[[a]]; E1 <- events[[b]]
  put("cox", paste(k, "null"), as.matrix(quiet(coxRegressionResiduals(T1, E1))))
  put("cox", paste(k, "one"), as.matrix(quiet(coxRegressionResiduals(T1, E1, data.frame(x = Z[, 1])))))
  put("cox", paste(k, "many"), as.matrix(quiet(coxRegressionResiduals(T1, E1, as.data.frame(Z[, c(1, 2, 6, 7, 8, 9)])))))
  tab("censored", paste(k, "fast"), quiet(standardScreeningCensoredTime(T1, E1, Z)))
}
redundant <- data.frame(a = Z[, 1], b = 2 * Z[, 1] + 1, c = Z[, 2], d = Z[, 1] - Z[, 2]); put("cox", "redundant", as.matrix(quiet(coxRegressionResiduals(tied, ev, redundant))))
txt <- c("u", "v", "w")[1 + (1:n) %% 3]; txt[5] <- NA; put("cox", "text", as.matrix(quiet(coxRegressionResiduals(tied, ev, data.frame(g = txt, a = Z[, 1], l = Z[, 6] == 1)))))
for (a in c("tm", "tied", "tn", "close")) for (b in c("ev", "en")) for (q in c(FALSE, TRUE))
  tab("censored", paste(a, b, q), quiet(standardScreeningCensoredTime(times[[a]], events[[b]], Z, fastCalculation = FALSE, qValues = q)))
whole <- setdiff(1:p, c(5, 8, 10, 11)); inp("whole", whole)              # quantile() stops at missing values
tab("censored", "dichot", quiet(standardScreeningCensoredTime(tied, ev, Z[, whole], fastCalculation = FALSE, qValues = FALSE, dichotomizationResults = TRUE)))
tab("censored", "dichot2", quiet(standardScreeningCensoredTime(tm, ev, Z[, whole], fastCalculation = FALSE, dichotomizationResults = TRUE, percentiles = c(0.25, 0.02, 0.99))))

H <- matrix(rcauchy(14 * 60)^3, 14); H[, 1:20] <- sign(H[, 1:20]) * abs(H[, 1:20])^(1 / 3); inp("H", H); colnames(H) <- paste0("X", 1:60)   # outliers: Newton steps are halved
tab("censored", "halved", quiet(standardScreeningCensoredTime(tm[11:24], ev[11:24], H, fastCalculation = FALSE, qValues = FALSE)))
tab("censored", "noevents", quiet(standardScreeningCensoredTime(tm, rep(c(0, 1, 0), c(3, 1, 66)), replace(Z, cbind(4, 2), NA), fastCalculation = FALSE, qValues = FALSE)))

## Numeric traits
y <- Z[, 1] + rnorm(n); y[c(4, 9)] <- NA; yr <- round(y); X <- Z; X[, 13] <- 2 * ifelse(is.na(y), 0, y); inp("y", y); inp("X", X)
num <- function(k, ...) tab("numeric", k, quiet(standardScreeningNumericTrait(...)))
num("basic", X, y); num("ties", X, yr); num("less", X, y, alternative = "less"); num("greater", X, y, alternative = "greater", qValues = FALSE)
num("bicor", X[, -c(5, 10:11, 13)], y, corFnc = "bicor", corOptions = list(maxPOutliers = 0.1, use = "p")); num("noauc", X, y, areaUnderROC = FALSE); num("two", X[1:5, ], c(1, 2, NA, NA, NA))
W <- X[, 1:8]; cw <- c(1, 2, 0.5, 3, 1, 0, 4, 1); W[9, ] <- NA; inp("W", W); put("meta", "z", metaZfunction(W)); put("meta", "zw", metaZfunction(W, cw))

## Meta-analysis
g <- 160; sets <- list(1:22, 23:40, 41:70); G <- matrix(rnorm(n * g), n); G[, 1:20] <- G[, 1:20] + 0.8 * Z[, 1]; G[1:20, 3] <- NA; G[1:22, 4] <- NA; G[, 5] <- round(G[, 5]); G[3:8, 6] <- NA
colnames(G) <- paste0("g", 1:g); inp("G", G)
md <- function(X) { r <- lapply(sets, function(s) list(data = X[s, , drop = FALSE])); names(r) <- c("a", "b", "c"); r }
yb <- c("lo", "hi")[1 + (Z[, 1] + rnorm(n) > 0)]; yb[12] <- NA; yq <- Z[, 1] + rnorm(n); yq[30] <- NA; inp("yb", yb); inp("yq", yq)
meta <- function(k, y, ...) tab("meta", k, quiet(metaAnalysis(md(G), md(as.matrix(y)), ...)))
meta("numeric", yq); meta("q", yq, getQvalues = TRUE, getAreaUnderROC = TRUE, metaAnalysisWeights = c(1, 2, 0)); meta("binary", yb); meta("binary q", yb, getQvalues = TRUE, var.equal = TRUE)
meta("kruskal", yb, kruskalTest = TRUE, useRankPvalue = FALSE, setNames = c("u", "v", "w")); meta("both", yb, kruskalTest = TRUE, metaKruskal = FALSE, metaAnalysisWeights = 1:3)
meta("forced", as.numeric(yb == "lo"), binary = FALSE); meta("rank", yq, rankPvalueOptions = list(pValueMethod = "rank")); meta("bicor", yq, corFnc = bicor)

## Prediction success
P <- cbind(a = rnorm(300), b = round(rnorm(300), 1), c = rnorm(300)); test <- 0.4 * P[, 1] + 0.2 * P[, 2] + rnorm(300); P[c(3, 50), 3] <- NA; test[c(7, 100)] <- NA; std <- round(P[, 1] + rnorm(300), 1)
inp("P", P); inp("test", test); inp("std", std); tops <- c(1, 5, 20, 100, 300, 400)
r <- corPredictionSuccess(P, test, tops); for (i in 1:3) put("pred", names(r)[i], as.matrix(r[[i]][, -1]))
for (i in 1:2) { q <- quiet(relativeCorPredictionSuccess(P, list(std, P[, 1])[[i]], replace(test, c(7, 100), 0.1), tops)); put("pred", paste0("rel", i), as.matrix(q[, -1])) }

## Network screening
ME <- cbind(MEa = Z[, 1], MEb = Z[, 2], MEc = rnorm(n)); G2 <- G; G2[, 7] <- 1; G2[4:n, 8] <- NA; G2[, 9:30] <- G2[, 9:30] + ME[, 2]; inp("ME", ME); inp("G2", G2); yn <- replace(yq, 30, 0); inp("yn", yn); GS <- rnorm(g); GS[14] <- NA; GS[1:30] <- GS[1:30] + 2; inp("GS", GS)
scr <- function(k, ...) tab("screen", k, quiet(networkScreening(...)), id = FALSE)
D <- as.data.frame(ME); E <- as.data.frame(G2)
scr("basic", yn, D, E); scr("noy", yn, D, E, addMEy = FALSE, oddPower = 4); scr("weight", yn, D, E, weightESy = 0.9, oddPower = 1, getQValues = FALSE); scr("min", yn, D, E, minimumSampleSize = 60)
scr("block", yn, D, E, blockSize = 2); scr("bicor", yn, D, E[, -c(7, 8)], corFnc = "bicor", corOptions = "maxPOutliers = 0.1, use = 'p'")
sq <- as.data.frame(G2[, 40:75]); scr("square", yn, sq, sq); scr("squarediag", yn, sq, sq, removeDiag = TRUE, blockSize = 10); scr("one", yn, D[, 1, drop = FALSE], E); scr("nay", yq, D, E); scr("self", G2[, 50], D, E); sn <- sq; sn[4:n, 3] <- NA; sn[, 5] <- 1; scr("squarena", yn, sn, sn); pm <- rep(c(1, -1), 32); Gp <- E[1:64, ]; Gp[, 50] <- pm; scr("exact", pm, D[1:64, ], Gp)
gs <- function(k, ...) put("gs", k, as.matrix(quiet(get("networkScreeningGS", ns)(...))))
gs("basic", E, D, GS); gs("noadd", E, D, GS, addGS = FALSE, oddPower = 2); gs("min", E, D, GS, minimumSampleSize = 60); gs("one", E, D[, 1, drop = FALSE], GS); gs("square", sq, sq, GS[1:36]); gs("squareblock", sq, sq, GS[1:36], blockSize = 10)
auto <- function(k, r) for (f in names(r)) if (is.data.frame(r[[f]])) tab("auto", paste(k, f), r[[f]], id = FALSE) else put("auto", paste(k, f), r[[f]])
auto("y", quiet(automaticNetworkScreening(E, yn, minModuleSize = 5, power = 3))); auto("yme", quiet(automaticNetworkScreening(E, yn, datME = D, getQValues = FALSE)))
auto("ynear", quiet(automaticNetworkScreening(E, ME[, 1] + 1e-3 * ME[, 3], datME = D))); auto("GS", quiet(automaticNetworkScreeningGS(E, GS, minModuleSize = 5, power = 3, networkType = "signed"))); small <- quiet(automaticNetworkScreening(E[1:16, -8], yn[1:16], minModuleSize = 3, power = 2)); merged <- quiet(automaticNetworkScreening(E[1:12, -(1:30)], yn[1:12], minModuleSize = 3, power = 1)); auto("merged", merged[c("networkScreening", "datME")]); auto("small", small[c("networkScreening", "datME", "EScounts")]); put("auto", "self EScounts", quiet(automaticNetworkScreening(E, ME[, 1], datME = D))$EScounts); auto("GSme", quiet(automaticNetworkScreeningGS(E, GS, datME = D)))
finish("traitscreening")
