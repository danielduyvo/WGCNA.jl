#!/usr/bin/env Rscript
# coClustering, randIndex, accuracyMeasures, eigengene and connectivity preservation, weighted signedKME.
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "refio.R"))
set.seed(1); a <- sample(0:6, 150, TRUE); a[a == 6][-1] <- 5; b <- a; b[sample(150, 70)] <- sample(0:4, 70, TRUE); put("in", "a", a); put("in", "b", b)
for (t in 1:4) for (u in c(0, 2, 99)) { put("cc", paste(t, u), as.numeric(quiet(coClustering(a, b, t, u)))); if (t < 4) { r <- quiet(coClustering.permutationTest(a, b, t, 6, u, randomSeed = t)); for (f in names(r)) put("cc", paste(t, u, f), if (f == "permuted.cc") r[[f]] else as.numeric(r[[f]])) } }
put("cc", "colors", as.numeric(coClustering(labels2colors(a), labels2colors(b), unassignedLabel = "grey")))
an <- a; an[c(3, 50)] <- NA; bn <- b; bn[c(9, 50)] <- NA; put("cc", "na", as.numeric(coClustering(an, bn)))
tabs <- list(table(a, b), table(a, a), matrix(1:6, 2), matrix(c(5, 0, 0, 1, 2, 0), 3), matrix(c(.5, 2.5, 3, 1.2), 2)); for (i in seq_along(tabs)) for (j in c(TRUE, FALSE)) { put("ri", paste(i, "tab"), unclass(tabs[[i]])); put("ri", paste(i, j), randIndex(tabs[[i]], j)) }
am <- function(k, ...) { r <- quiet(accuracyMeasures(...)); put("am", paste0(k, "/n"), r$Measure); put("am", paste0(k, "/v"), as.numeric(r$Value[seq_len(min(12, nrow(r)))])); if (nrow(r) > 12) put("am", paste0(k, "/l"), as.character(r$Value[13:14])) }
p <- sample(1:2, 40, TRUE); o <- ifelse(runif(40) < .7, p, 3 - p); on <- o; on[4] <- NA; put("in", "p", p); put("in", "o", o); pc <- c("no", "yes")[p]; oc <- c("no", "yes")[o]
am("bin", p, o); am("binna", p, on); am("char", pc, oc); am("pos", pc, oc, positiveLevel = "yes", negativeLevel = "no"); am("onesided", rep(1, 40), o, levels = 1:2); am("none", rep(1, 5), rep(1, 5), levels = 1:2)
tb <- matrix(c(12, 3, 5, 9), 2, dimnames = list(c("u", "v"), c("u", "v"))); put("in", "tb", tb); am("table", tb)
x <- round(rnorm(60), 1); y <- round(x + rnorm(60), 1); x[5] <- NA; y[c(5, 9)] <- NA; put("in", "x", x); put("in", "y", y); am("quant", x, y); am("quant2", p, o, type = "quantitative"); am("quant3", c(1, 2, 3, 3), c(2, 2, 5, 1))
X <- lapply(1:3, function(s) { E <- matrix(rnorm(20 * 6), 20); round(E[, rep(1:6, length.out = 70)] * .9 + matrix(rnorm(1400), 20), 3) }); for (s in 1:3) put("in", paste0("X", s), X[[s]]); m <- rep(0:5, length.out = 70); put("in", "m", m)
D <- list2multiData(X); for (s in 1:3) colnames(D[[s]]$data) <- paste0("g", 1:70); E <- quiet(multiSetMEs(D, universalColors = m)); L <- c("a", "b", "c")
for (g in c("0", "2", "zz")) for (x in c(TRUE, FALSE)) { r <- correlationPreservation(E, L, x, g); k <- paste(g, x); put("cp", paste(k, "names"), names(r)); put("cp", paste(k, "rows"), rownames(r)); put("cp", k, as.matrix(r)); for (h in c("absolute", "hyp")) put("sp", paste(k, h), as.matrix(setCorrelationPreservation(E, L, x, g, h))) }
pn <- function(k, ...) { r <- quiet(preservationNetworkConnectivity(..., verbose = 0)); for (f in names(r)) put("pn", paste(k, f), unname(r[[f]])) }
pn("basic", D); pn("signed", D, networkType = "signed", power = 3, weightPower = 1, blockSize = 33); pn("hybrid", D, networkType = "signed hybrid"); pn("links", D, nLinks = 25); pn("sample", D, sampleLinks = TRUE, nLinks = 200, setSeed = 3); pn("sets", D, useSets = c(3, 1), useGenes = 11:50, corFnc = "bicor"); pn("bicor", D, corFnc = "bicor", corOptions = "maxPOutliers = 0.1")
W <- round(matrix(runif(1400), 20), 2); put("in", "W", W); XN <- X[[1]]; XN[cbind(sample(20, 30, TRUE), sample(70, 30, TRUE))] <- NA; XN[4:20, 7] <- NA; put("in", "XN", XN); put("in", "E", as.matrix(E[[1]]$data))
for (w in 0:1) for (x in 0:1) put("km", paste(w, x), as.matrix(quiet(signedKME(if (x) XN else X[[1]], E[[1]]$data, exprWeights = if (w) W))))
put("km", "bicor", as.matrix(quiet(signedKME(XN, E[[1]]$data, corFnc = "bicor", corOptions = "use = 'p', maxPOutliers = 0.1"))))
finish("clustercomparison")
