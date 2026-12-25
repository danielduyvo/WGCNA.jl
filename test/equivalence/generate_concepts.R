#!/usr/bin/env Rscript
# Network concepts, conformity, regression-based adjacency and admixture.
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "refio.R"))
suppressPackageStartupMessages(library(splines)); ns_ <- asNamespace("WGCNA"); cor <- WGCNA::cor
patch <- function(f, old, new) { s <- paste(deparse(get(f, ns_), width.cutoff = 500), collapse = "\n"); stopifnot(length(gregexpr(old, s, fixed = TRUE)[[1]]) == 1, grepl(old, s, fixed = TRUE)); g <- eval(parse(text = gsub(old, new, s, fixed = TRUE)), ns_); assignInNamespace(f, g, "WGCNA") }
# Missing samples are compared with the number of genes; a network of zeros and a single module stop with errors.
for (f in c("adjacency.polyReg", "adjacency.splineReg")) patch(f, "sum(del) >= (n - 1)", "sum(del) >= (nrow(datExpr) - 1)")
patch(".NPC.iterate", "return(rep(0, n))", "return(list(v1 = rep(0, n)))")
patch("conformityDecomposition", "IntermodularAdjacency[1, 1] = 1", "{ IntermodularAdjacency[1, 1] = 1; Factorizability = 1 - numeratorFactorizability/sum(adj^2) }")
F <- function(f, ...) get(f, ns_)(...)
inp <- function(k, x) { put("in", k, x); invisible(x) }
flat <- function(case, k, r) for (f in names(r)) if (is.list(r[[f]]) && !is.data.frame(r[[f]])) flat(case, paste(k, f), r[[f]]) else put(case, paste(k, f), r[[f]])

set.seed(21); n <- 50
base <- rnorm(n); X <- sapply(1:30, function(i) base * runif(1, 0.2, 1.5) * sample(c(1, 1, -1), 1) + rnorm(n)); Xn <- X; Xn[cbind(sample(n, 20), sample(30, 20, TRUE))] <- NA; tr <- base + rnorm(n); trn <- replace(tr, 5, NA)
inp("X", X); inp("Xn", Xn); inp("tr", tr); inp("trn", trn)
for (nt in c("unsigned", "signed", "signed hybrid")) for (pw in c(1, 4)) for (d in c("X", "Xn")) flat("nc", paste(nt, pw, d), quiet(networkConcepts(get(d), pw, networkType = nt, trait = if (pw == 4) trn else NULL)))
A <- abs(cor(X))^2; A <- (A + t(A)) / 2; big <- { Y <- sapply(1:90, function(i) base * runif(1) + rnorm(n)); B <- abs(cor(Y)); (B + t(B)) / 2 }
blocks <- A * outer(1:30 <= 15, 1:30 <= 15, "=="); hole <- A; hole[7, ] <- hole[, 7] <- 0; zero <- 0 * A
GS <- runif(30); GSn <- replace(GS, 3, NA); inp("GS", GS); inp("GSn", GSn)
cls <- list(three = rep(1:3, 10), mixed = c(rep("b", 14), rep("a", 9), "s", "t", "p", "p", rep("q", 3)), one = rep("m", 30), singles = 1:30, num = c(rep(10, 12), rep(2, 18)))
for (k in names(cls)) inp(paste0("cl", k), as.character(cls[[k]]))
for (m in c("A", "big", "blocks", "hole", "zero")) {
  M <- inp(m, get(m)); flat("cd", m, quiet(F("conformityDecomposition", M)))
  flat("cn", m, quiet(F("conformityBasedNetworkConcepts", M))); flat("fn", m, quiet(fundamentalNetworkConcepts(M)))
  if (m != "big") for (k in names(cls)) flat("cd", paste(m, k), quiet(F("conformityDecomposition", M, cls[[k]])))
}
for (g in c("GS", "GSn")) { flat("cn", g, quiet(F("conformityBasedNetworkConcepts", A, get(g)))); flat("fn", g, quiet(fundamentalNetworkConcepts(A, get(g)))) }

## Regression adjacency
R <- sapply(1:9, function(i) switch(1 + i %% 3, base, base^2, sin(2 * base)) * runif(1) + 0.5 * rnorm(n)); R[, 4] <- round(6 * R[, 4]); R[, 9] <- 7
Rn <- R; Rn[1:6, 1] <- NA; Rn[4:9, 2] <- NA; Rn[4:9, 3] <- NA; Rn[5:n, 5] <- NA; Rn[1:40, 6] <- NA; R1 <- R[1:25, 1:6]; R2 <- rbind(R, R + 0.3 * rnorm(9 * n), R - 1)[, -9]
for (d in c("R", "Rn", "R1", "R2")) { M <- inp(d, get(d)); for (s in c("none", "mean", "min", "max")) {
  if (d != "Rn") put("poly", paste(d, s), F("adjacency.polyReg", M, symmetrizationMethod = s))
  put("spline", paste(d, s), quiet(F("adjacency.splineReg", M[, if (d == "Rn") -c(5, 6) else TRUE], symmetrizationMethod = s))) } }
stopifnot(length(unique(Rn[41:50, 4])) > 3); put("poly", "Rn", F("adjacency.polyReg", Rn[, -5])); for (dg in c(1, 2, 5)) put("poly", paste("degree", dg), F("adjacency.polyReg", R, degree = dg, symmetrizationMethod = "none"))
for (df in 1:7) put("spline", paste("df", df), quiet(F("adjacency.splineReg", R, df = df, symmetrizationMethod = "none")))
sp <- function(k, ...) put("spline", k, quiet(F("adjacency.splineReg", R, symmetrizationMethod = "none", ...)))
sp("intercept", df = 4, intercept = TRUE); sp("knots", knots = c(0.2, -0.3)); sp("boundary", df = 3, Boundary.knots = c(-0.5, 0.6))
tie <- R[, 1:4]; tie[1:15, 1] <- min(tie[, 1]); tie[10:32, 2] <- max(tie[, 2]); tie[, 3] <- pmin(pmax(round(tie[, 3]), -1), 1) + ifelse(1:n == 1, 2, 0); inp("tie", tie)
for (df in 2:6) put("spline", paste("tie", df), quiet(tryCatch(F("adjacency.splineReg", tie[, c(1, 2, 4)], df = df, symmetrizationMethod = "none"), error = function(e) "error")))

## Admixture
k <- 4; Pr <- matrix(rexp(24 * k), 24); Pr <- Pr / rowSums(Pr); pure <- matrix(rexp(k * 40, 0.2), k); E <- Pr %*% pure + 0.1 * rnorm(24 * 40); colnames(E) <- paste0("g", 1:40); colnames(Pr) <- paste0("t", 1:k)
Pbad <- Pr * runif(24, 0.5, 1.5); Pna <- Pr; Pna[3, 2] <- NA; En <- E; En[5, 7] <- NA; inp("Pr", Pr); inp("Pbad", Pbad); inp("Pna", Pna); inp("E", E); inp("En", En)
for (a in c("Pr", "Pbad", "Pna")) for (e in c("E", "En")) for (s1 in c(TRUE, FALSE)) for (s2 in c(TRUE, FALSE)) for (z in if (a == "Pna") c(FALSE, TRUE) else FALSE) put("pop", paste(a, e, s1, s2, z), quiet(populationMeansInAdmixture(get(a), get(e), s1, s2, z)))
put("pop", "one", quiet(populationMeansInAdmixture(Pr[, 1, drop = FALSE], E, scaleProportionsTo1 = FALSE))); put("pop", "gene", quiet(populationMeansInAdmixture(Pr, E[, 1, drop = FALSE], scaleProportionsTo1 = FALSE)))
Mk <- data.frame(id = c("g3", "g9", "zz", "g1", "g20", "g10", NA, "", "g30", "g31", "g32"), t(pure[, c(3, 9, 5, 1, 20, 10, 11, 12, 30, 31, 32)])); Mk[9, 3] <- NA; inp("Mkid", ifelse(is.na(Mk$id), "missing", Mk$id)); inp("Mk", as.matrix(Mk[, -1]))
for (e in c("E", "En")) for (pr in c(TRUE, FALSE)) { r <- quiet(proportionsInAdmixture(Mk, get(e), TRUE, pr)); put("prop", paste(e, pr, "p"), as.matrix(r$PredictedProportions)); put("prop", paste(e, pr, "c"), r$datCoef); put("prop", paste(e, pr, "k"), r$conditionNumber); put("prop", paste(e, pr, "m"), r$markersUsed) }
put("prop", "alias", as.matrix(quiet(proportionsInAdmixture(Mk[, c(1, 2, 3, 2)], E))$PredictedProportions)); put("prop", "single", coef(lm(t(E[, c(3, 1, 20)]) ~ Mk[c(1, 4, 5), 2]))[2, ])
for (i in 1:12) { M <- matrix(rnorm(sample(2:9, 1) * (q <- sample(2:6, 1))), ncol = q); if (i %% 4 == 0) M[, 1] <- M[, 2] * 3 + 1e-6 * M[, 1]; inp(paste0("K", i), M); put("prop", paste0("kappa", i), kappa(M)) }
finish("concepts")
