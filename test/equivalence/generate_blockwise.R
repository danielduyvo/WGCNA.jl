#!/usr/bin/env Rscript
# blockwiseModules, recutBlockwiseTrees, blockwiseIndividualTOMs, sampledBlockwiseModules, BlockwiseData.
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "refio.R"))
td <- tempfile("bw"); dir.create(td); tf <- function(x) file.path(td, x)
n <- 30; p <- 360
set.seed(21); ME <- matrix(rnorm(n * 8), n, 8); ME[, 2] <- ME[, 1] + rnorm(n, sd = 0.45); ME[, 5] <- ME[, 4] + rnorm(n, sd = 0.8)
S <- quiet(simulateDatExpr(ME, p, c(.12, .1, .09, .09, .08, .07, .07, .06, .1), minCor = 0.2, maxCor = 0.95, corPower = 1, propNegativeCor = 0.2, verbose = 0))
X <- unname(as.matrix(S$datExpr)); X <- X + rnorm(length(X), sd = 0.35)
XB <- X; XB[sample(length(XB), 150)] <- NA; XB[, c(3, 100, 101)] <- NA; XB[1:20, 200] <- NA; XB[c(6, 17), 1:250] <- NA
W <- matrix(runif(n * p, 0.3, 1), n, p); sl <- matrix(sample(1:6, p * 12, TRUE), p, 12)
sl[, 1:9] <- S$setLabels; for (j in 1:9) { k <- sample(p, 90); sl[k, j] <- sample(0:8, 90, TRUE) }
ub <- rep(c(7, 2, 4), length.out = p); N <- matrix(rnorm(n * 80), n, 80)
for (f in c("X", "XB", "W", "sl", "ub", "N")) put("in", f, get(f))
res <- function(k, r) {
  put("bw", paste0(k, "/colors"), unname(r$colors)); put("bw", paste0(k, "/unmerged"), unname(r$unmergedColors))
  put("bw", paste0(k, "/names"), names(r$MEs)); put("bw", paste0(k, "/MEs"), r$MEs)
  if (!is.null(r$blocks)) put("bw", paste0(k, "/blocks"), r$blocks)
  if (!is.null(r$goodGenes)) { put("bw", paste0(k, "/good"), as.numeric(c(r$goodSamples, r$goodGenes))); put("bw", paste0(k, "/bg"), unlist(r$blockGenes)) }
  for (b in seq_along(r$dendrograms)) { put("bw", paste0(k, "/h", b), r$dendrograms[[b]]$height); put("bw", paste0(k, "/o", b), r$dendrograms[[b]]$order) }
  for (b in seq_along(r$cutreeLabels)) put("bw", paste0(k, "/cut", b), r$cutreeLabels[[b]])
}
bw <- function(k, x, ...) { r <- quiet(blockwiseModules(x, ..., nThreads = 1)); res(k, r); invisible(r) }
bw("default", X); bw("blocks", X, maxBlockSize = 150); bw("num", X, maxBlockSize = 150, numericLabels = TRUE, mergeCutHeight = 0.3)
bw("signed", X, networkType = "signed", power = 10, minModuleSize = 12); bw("hybrid", X, networkType = "signed hybrid", TOMType = "unsigned", TOMDenom = "mean", deepSplit = 4)
bw("bicor", X, corType = "bicor", maxPOutliers = 0.1, maxBlockSize = 200); bw("fallback", X, corType = "bicor", pearsonFallback = "none", useCorOptionsThroughout = FALSE)
bw("cosine", X, cosineCorrelation = TRUE, minModuleSize = 15); bw("bicorcos", X, corType = "bicor", cosineCorrelation = TRUE, minModuleSize = 15)
bw("bad", XB, numericLabels = TRUE); bw("badblocks", XB, maxBlockSize = 130, minModuleSize = 12)
bw("weights", X, weights = W, minModuleSize = 12); bw("user", X, blocks = ub, minModuleSize = 8); bw("userbad", XB, blocks = ub, minModuleSize = 8, numericLabels = TRUE)
# Trimming and reassignment. High limits delete whole modules, so column numbers and labels part.
bw("trim", X, minKMEtoStay = 0.6, minModuleSize = 12, numericLabels = TRUE, mergeCutHeight = 0)
bw("core", X, minCoreKME = 0.8, minCoreKMESize = 12, minModuleSize = 10, numericLabels = TRUE, mergeCutHeight = 0)
bw("move", X, reassignThreshold = 0.9, minModuleSize = 10, deepSplit = 4, numericLabels = TRUE, mergeCutHeight = 0)
bw("movedel", X, reassignThreshold = 0.9, minCoreKME = 0.75, minCoreKMESize = 9, minModuleSize = 10, deepSplit = 4, numericLabels = TRUE, mergeCutHeight = 0, maxBlockSize = 200)
bw("moveempty", X, reassignThreshold = 1.1, minModuleSize = 15, minKMEtoStay = 0.1, deepSplit = 4, numericLabels = TRUE, mergeCutHeight = 0, blocks = ub)
bw("movesigned", X, networkType = "signed", power = 8, reassignThreshold = 0.9, minModuleSize = 8, deepSplit = 3, numericLabels = TRUE, mergeCutHeight = 0)
bw("bme", X, useBranchEigennodeDissim = TRUE, minBranchEigennodeDissim = 0.4, deepSplit = 4, minModuleSize = 8, numericLabels = TRUE, mergeCutHeight = 0)
bw("bmesigned", XB, useBranchEigennodeDissim = TRUE, mergeCutHeight = 0.3, deepSplit = 4, minModuleSize = 8, networkType = "signed", power = 8, corType = "bicor")
bw("stab", X, stabilityLabels = sl, minStabilityDissim = 0.6, deepSplit = 4, minModuleSize = 8, numericLabels = TRUE, mergeCutHeight = 0)
bw("stabc", X, stabilityLabels = sl, minStabilityDissim = 0.6, stabilityCriterion = "Common", deepSplit = 4, minModuleSize = 8, numericLabels = TRUE, mergeCutHeight = 0)
bw("split", X, useBranchSplit = TRUE, minBranchSplit = 1.5, deepSplit = 4, minModuleSize = 8, numericLabels = TRUE, mergeCutHeight = 0)
bw("cut", X, detectCutHeight = 0.97, deepSplit = 0, pamStage = FALSE, minModuleSize = 10); bw("cut2", X, maxCoreScatter = 0.8, minGap = 0.1, pamRespectsDendro = FALSE)
bw("cut3", X, maxAbsCoreScatter = 0.93, minAbsGap = 0.01, minSplitHeight = 0.1); bw("cut4", X, minAbsSplitHeight = 0.9, deepSplit = 3)
bw("grey", N, minModuleSize = 30, detectCutHeight = 0.9); bw("greynum", N, minModuleSize = 30, detectCutHeight = 0.9, numericLabels = TRUE)
# One block without modules among others.
XG <- cbind(X[, 1:200], N); put("in", "XG", XG); bw("greyblock", XG, blocks = rep(1:3, c(120, 80, 80)), minModuleSize = 12, detectCutHeight = 0.97, numericLabels = TRUE)
# Results for single blocks, which a two-block run must reproduce with its own weights and stability labels.
for (h in 1:2) { i <- if (h == 1) 1:180 else 181:360
  bw(paste0("wblock", h), X[, i], weights = W[, i], numericLabels = TRUE, minModuleSize = 8, reassignThreshold = 0)
  bw(paste0("sblock", h), X[, i], stabilityLabels = sl[i, ], minStabilityDissim = 0.6, numericLabels = TRUE, minModuleSize = 8, deepSplit = 4, reassignThreshold = 0) }

rc <- function(k, x, r, ...) { q <- quiet(recutBlockwiseTrees(x, r$goodSamples, r$goodGenes, r$blocks, r$TOMFiles, r$dendrograms, ...)); res(k, q) }
b1 <- quiet(blockwiseModules(X, maxBlockSize = 150, saveTOMs = TRUE, saveTOMFileBase = tf("a")))
rc("re", X, b1); rc("rebest", X, b1, minModuleSize = 10, deepSplit = 4, mergeCutHeight = 0.05, numericLabels = TRUE, reassignThreshold = 0.5)
rc("rebme", X, b1, useBranchEigennodeDissim = TRUE, deepSplit = 4, minModuleSize = 8, mergeCutHeight = 0.3); rc("resplit", X, b1, useBranchSplit = TRUE, minBranchSplit = 1.5, deepSplit = 4, minModuleSize = 8)
b2 <- quiet(blockwiseModules(X, networkType = "signed", corType = "bicor", saveTOMs = TRUE, saveTOMFileBase = tf("b"))); rc("rebicor", X, b2, networkType = "signed", corType = "bicor", minModuleSize = 12, mergeCutHeight = 0.35)

b3 <- quiet(blockwiseModules(X, corType = "bicor", minModuleSize = 8, saveTOMs = TRUE, saveTOMFileBase = tf("d")))
for (h in c(.2, .25, .3, .4, .5)) rc(paste0("remerge", h), X, b3, corType = "bicor", minModuleSize = 8, mergeCutHeight = h, numericLabels = TRUE)
# Random settings on few samples, where noisy eigengene correlations reach every trimming and reassignment rule.
# R gets stability labels wrong with several blocks or removed genes, so those are not combined.
set.seed(99); pick <- function(v) v[[sample(length(v), 1)]]
for (i in 1:180) {
  o <- list(networkType = pick(c("unsigned", "signed")), corType = pick(c("pearson", "bicor")), minModuleSize = pick(c(5, 8, 12)), deepSplit = pick(c(2, 4)),
            minCoreKME = pick(c(.5, .7, .8)), minKMEtoStay = pick(c(.3, .6)), reassignThreshold = pick(c(1e-6, .05, .5)), mergeCutHeight = pick(c(0, .25)), maxBlockSize = pick(c(150, 1000)))
  w <- sample(0:3, 1); bad <- sample(0:1, 1); rows <- pick(list(1:14, 5:16, 1:30))
  if (w == 1) { bad <- 0; o$maxBlockSize <- 1000 }
  o$minBranchEigennodeDissim <- if (w == 2) pick(c(.2, .4, .6, .9, 1.1)) else NA; o$minStabilityDissim <- if (w == 1) pick(c(.3, .5, .7, .9)) else NA
  o$minBranchSplit <- if (w == 3) pick(1:3) else NA
  k <- paste0("g", i); put("grid", paste0(k, "/types"), c(o$networkType, o$corType)); put("grid", paste0(k, "/o"), c(bad, rows[1], rows[length(rows)], unlist(o[-(1:2)])))
  o <- o[!sapply(o, is.na)]; if (w == 1) o$stabilityLabels <- sl; if (w == 2) o$useBranchEigennodeDissim <- TRUE; if (w == 3) o$useBranchSplit <- TRUE
  r <- quiet(do.call(blockwiseModules, c(list((if (bad) XB else X)[rows, ]), o, list(numericLabels = TRUE, nThreads = 1, saveTOMs = i <= 60, saveTOMFileBase = tf("g")))))
  put("grid", paste0(k, "/u"), unname(r$unmergedColors)); put("grid", paste0(k, "/c"), unname(r$colors))
  if (i <= 60 && !bad) put("grid", paste0(k, "/r"), unname(quiet(recutBlockwiseTrees(X[rows, ], r$goodSamples, r$goodGenes, r$blocks, r$TOMFiles, r$dendrograms,
    corType = o$corType, networkType = o$networkType, minModuleSize = 6, mergeCutHeight = 0.3, numericLabels = TRUE))$colors))
}

X2 <- X[1:22, ] + rnorm(22 * p, sd = 0.3); put("in", "X2", X2); D <- multiData(a = X, b = X2); DB <- multiData(a = XB, b = X2)
it <- function(k, x, ...) {
  r <- quiet(blockwiseIndividualTOMs(x, ..., saveTOMs = FALSE, nThreads = 1)); put("it", paste0(k, "/blocks"), r$blocks); put("it", paste0(k, "/g"), r$gBlocks); put("it", paste0(k, "/bg"), unlist(r$blockGenes))
  put("it", paste0(k, "/good"), as.numeric(c(r$goodSamplesAndGenes$goodGenes, unlist(r$goodSamplesAndGenes$goodSamples))))
  # A fixed sample of pairs, to keep the file small.
  for (b in seq_along(r$TOMSimilarities)) { t <- r$TOMSimilarities[[b]]; put("it", paste0(k, "/t", b), t[seq(1, nrow(t), by = 23), ]) }
}
i1 <- 1:100; sel <- function(x, i) mtd.subset(x, colIndex = i)
it("basic", sel(D, i1)); it("power", sel(D, i1), power = c(4, 35), TOMType = "signed", networkType = "signed")
it("blocks", D, maxBlockSize = 150, nPreclusteringCenters = 20); it("bad", DB, maxBlockSize = 150, corType = "bicor", nPreclusteringCenters = 20)
it("user", D, blocks = ub, multiWeights = NULL); it("weights", sel(D, i1), multiWeights = multiData(W[, i1], W[1:22, i1]))
put("it", "names", as.vector(outer(1:2, 1:3, Vectorize(function(s, b) WGCNA:::.processFileName("t-%N-%s_%b.x", s, c("a", "b"), b)))))

sa <- function(k, ...) { r <- quiet(sampledBlockwiseModules(...)); put("sa", paste0(k, "/n"), length(r)); for (i in seq_along(r)) if (!is.null(r[[i]])) {
  put("sa", paste0(k, "/", i, "/s"), r[[i]]$samples); put("sa", paste0(k, "/", i, "/p"), r[[i]]$powers); put("sa", paste0(k, "/", i, "/c"), unname(r[[i]]$mods$colors)) } }
sa("basic", X, 2, nPowerCheckSamples = 100, minModuleSize = 12); sa("replace", X, 2, replace = TRUE, nPowerCheckSamples = 100, networkType = "signed", power = 8, skipUnsampledCalculation = TRUE)
sa("later", X, 1, startRunIndex = 3, randomSeed = 5, checkSoftPower = FALSE, corType = "bicor", fraction = 0.8)
sa("bicor", X, 1, nPowerCheckSamples = 60, corType = "bicor", networkType = "signed hybrid", power = 4, skipUnsampledCalculation = TRUE)
finish("blockwise"); unlink(td, recursive = TRUE)
