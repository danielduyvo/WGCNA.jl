#!/usr/bin/env Rscript
# blockwiseConsensusModules, recutConsensusTrees and the hierarchical consensus module functions. Inputs are in consensus.tsv.
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "consensusdata.R"))
mes <- function(case, k, M) { put(case, paste0(k, "/names"), names(M[[1]]$data)); for (s in seq_along(M)) put(case, paste0(k, "/ME", s), as.matrix(M[[s]]$data)) }
run <- function(e) tryCatch(quiet(e), error = function(x) { cat("ERROR", conditionMessage(x), "\n"); NULL })
bcm <- function(k, d, ..., case = "bcm") { r <- run(blockwiseConsensusModules(d, ..., nThreads = 1)); if (is.null(r)) { cat("  in", k, "\n"); return(NULL) }
  put(case, paste0(k, "/u"), unname(r$unmergedColors)); put(case, paste0(k, "/c"), unname(r$colors)); if (case == "bcm") { mes(case, k, r$multiMEs); put(case, paste0(k, "/n"), r$originCount); put(case, paste0(k, "/b"), r$blocks); for (b in seq_along(r$dendrograms)) put(case, paste0(k, "/h", b), r$dendrograms[[b]]$height) }; r }
two <- rep(1:2, c(230, 70)); m8 <- list(minModuleSize = 8)
bcm("default", D); bcm("num", D, numericLabels = TRUE, minModuleSize = 8, mergeCutHeight = .3); bcm("signed", D, networkType = "signed", power = c(8, 10, 12), minModuleSize = 8, consensusQuantile = .5); bcm("bicor", D, corType = "bicor", maxPOutliers = .1, minModuleSize = 8)
bcm("bad", DB, minModuleSize = 8); bcm("badblocks", DB, minModuleSize = 8, maxBlockSize = 120, numericLabels = TRUE); bcm("two", D, blocks = two, minModuleSize = 8); # Small calibration samples show which random stream each block draws from.
bcm("fresh", D, blocks = two, minModuleSize = 8, sampleForCalibrationFactor = 5); bcm("stream", D, blocks = two, minModuleSize = 8, sampleForCalibrationFactor = 5, saveConsensusTOMs = TRUE)
bcm("mean", D, useMean = TRUE, setWeights = c(1, 2, 3), minModuleSize = 8)
bcm("move", D, reassignThresholdPS = 3, minModuleSize = 5, deepSplit = 4, numericLabels = TRUE, mergeCutHeight = 0); bcm("bme", D, useBranchEigennodeDissim = TRUE, minBranchEigennodeDissim = .4, deepSplit = 4, minModuleSize = 5, numericLabels = TRUE, mergeCutHeight = 0)
bcm("stab", D, stabilityLabels = sl, minStabilityDissim = .5, deepSplit = 4, minModuleSize = 5, numericLabels = TRUE, mergeCutHeight = 0); bcm("grey", D, detectCutHeight = .3, minModuleSize = 30); bcm("onset", D[1:2], minModuleSize = 8, trimmingConsensusQuantile = .3)
set.seed(77); for (i in 1:150) {
  o <- list(networkType = pick(c("unsigned", "signed", "signed hybrid")), corType = pick(c("pearson", "bicor")), networkCalibration = pick(c("single quantile", "full quantile", "none")), minModuleSize = pick(c(5, 8, 12)), deepSplit = pick(c(2, 4)), minCoreKME = pick(c(.5, .7)), minKMEtoStay = pick(c(.2, .4, .6)),
            reassignThresholdPS = pick(c(1e-4, 2, 10)), mergeCutHeight = pick(c(0, .15, .3)), maxBlockSize = pick(c(120, 1000)), consensusQuantile = pick(c(0, .25, .5)), trimmingConsensusQuantile = pick(c(0, .5)), mergeConsensusQuantile = pick(c(0, .5)), power = pick(c(3, 6)))
  w <- sample(0:2, 1); bad <- sample(0:1, 1); ns <- pick(2:3); few <- sample(0:1, 1); if (w == 1) { bad <- 0; o$maxBlockSize <- 1000 }
  bme <- if (w == 2) pick(c(.2, .4, .6, .9)) else NA; st <- if (w == 1) pick(c(.3, .5, .7)) else NA; save <- i <= 50
  k <- paste0("g", i); put("grid", paste0(k, "/s"), unlist(o[1:3])); put("grid", paste0(k, "/o"), c(bad, ns, few, bme, st, unlist(o[-(1:3)])))
  d <- (if (bad) DB else D)[1:ns]; if (few) d <- mtd.subset(d, rowIndex = lapply(1:ns, function(s) 5:16))
  if (!is.na(bme)) o <- c(o, list(useBranchEigennodeDissim = TRUE, minBranchEigennodeDissim = bme)); if (!is.na(st)) o <- c(o, list(stabilityLabels = sl, minStabilityDissim = st))
  r <- do.call(bcm, c(list(k, d), o, list(numericLabels = TRUE, case = "grid", saveConsensusTOMs = save)))
  if (save && !bad && !is.null(r)) { setTimeLimit(elapsed = 30); q <- run(recutConsensusTrees(d, r$goodSamples, r$goodGenes, r$blocks, r$TOMFiles, r$dendrograms, corType = o$corType, networkType = o$networkType, minModuleSize = 6, mergeCutHeight = .25, trimmingConsensusQuantile = .25, useBranchEigennodeDissim = i %% 2 == 0, minBranchEigennodeDissim = .4, deepSplit = 3, numericLabels = TRUE)); setTimeLimit()
    if (!is.null(q)) put("grid", paste0(k, "/r"), unname(q$colors)) }
}
cat("consensus modules done", proc.time()[3], "\n")
# Hierarchical functions.
no <- newNetworkOptions(); nb <- newNetworkOptions(correlationOptions = newCorrelationOptions(corType = "bicor"), networkType = "signed", power = 10); nu <- newNetworkOptions(networkType = "unsigned", TOMType = "unsigned", TOMDenom = "min", power = 5)
nets <- list(no = multiData(a = no, b = no, c = no), nu = multiData(a = nu, b = nu, c = nu), mix = multiData(a = no, b = nb, c = nu))
sq <- co(calibration = "single quantile", analysisName = "x"); fq <- co(consensusQuantile = .5, analysisName = "y"); mn <- co(calibration = "none", useMean = TRUE, analysisName = "z")
trees <- list(flat = tr(sq, c("a", "b", "c")), nest = tr(sq, list("c", tr(fq, c("a", "b"), analysisName = "y"))), mean = tr(mn, c("a", "b", "c")), sub = tr(fq, c("c", "a")))
sets <- function(t) consensusTreeInputs(trees[[t]])
E <- quiet(multiSetMEs(D, universalColors = mod, excludeGrey = TRUE)); Z <- mtd.apply(D, scale)
for (t in names(trees)) for (n in names(nets)) for (cal in 0:1) { k <- paste(t, n, cal); i <- sets(t)
  put("me", paste0(k, "/d"), quiet(hierarchicalConsensusMEDissimilarity(E[i], nets[[n]][i], trees[[t]], calibrate = cal == 1))); put("me", paste0(k, "/o"), names(quiet(orderMEsByHierarchicalConsensus(E[i], nets[[n]][i], trees[[t]], calibrate = cal == 1))[[1]]$data))
  if (cal == 0) put("me", paste0(k, "/b"), quiet(hierarchicalBranchEigengeneDissim(Z[i], 1:40, 50:80, networkOptions = nets[[n]][i], consensusTree = trees[[t]]))) }
set.seed(12); for (i in 1:60) { lab <- if (i %% 3 == 0) sample(0:6, p, TRUE) else { l <- mod; j <- sample(p, 60); l[j] <- sample(0:12, 60, TRUE); j <- l > 0 & l < 5 & runif(p) < .5; l[j] <- l[j] + 20; l }
  t <- pick(names(trees)); n <- pick(names(nets)); bad <- sample(0:1, 1); h <- pick(c(.1, .2, .4)); mm <- pick(c(5, 10, 20, 35)); core <- pick(c(.4, .6, .8)); stay <- pick(c(.1, .3, .5)); it <- sample(0:1, 1); cal <- sample(0:1, 1); d <- if (bad) mtd.subset(DB, colIndex = c(1, 2, 4:99, 102:199, 201:300)) else D; if (bad) lab <- lab[c(1, 2, 4:99, 102:199, 201:300)]
  w <- if (i %% 4 == 1 && !bad) DW else NULL; k <- paste0("p", i); put("pm", paste0(k, "/s"), c(t, n)); put("pm", paste0(k, "/o"), c(bad, h, mm, core, stay, it, cal, !is.null(w))); put("pm", paste0(k, "/l"), lab)
  a <- list(d[sets(t)], labels = lab, networkOptions = nets[[n]][sets(t)], consensusTree = trees[[t]]); if (!is.null(w)) w <- w[sets(t)]
  r <- run(do.call(pruneConsensusModules, c(a, list(multiWeights = w, minModuleSize = mm, minCoreKME = core, minKMEtoStay = stay)))); if (!is.null(r)) put("pm", paste0(k, "/p"), r)
  r <- run(do.call(hierarchicalMergeCloseModules, c(a, list(cutHeight = h, iterate = it == 1, relabel = cal == 1, calibrateMESimilarities = cal == 1)))); if (!is.null(r)) { put("pm", paste0(k, "/m"), r$labels); put("pm", paste0(k, "/ok"), as.numeric(r$allOK)); if (!is.null(r$oldDendro)) put("pm", paste0(k, "/h"), r$oldDendro$height) }
  r <- run(do.call(pruneAndMergeConsensusModules, c(a, list(multiWeights = w, minModuleSize = mm, minCoreKME = core, minKMEtoStay = stay, mergeCutHeight = h, iterate = it == 1, calibrateMergingSimilarities = cal == 1)))); if (!is.null(r)) { put("pm", paste0(k, "/pm"), r$labels); put("pm", paste0(k, "/it"), length(r$details) ) } }
put("pm", "small", quiet(pruneConsensusModules(D, labels = mod, networkOptions = nets$no, consensusTree = trees$flat, minModuleSize = 35, minKMEtoStay = -1)))   # small modules that lose no gene stay
cat("pruning done", proc.time()[3], "\n")
hcm <- function(k, d, n, t, ...) { r <- run(hierarchicalConsensusModules(d, networkOptions = nets[[n]], consensusTree = trees[[t]], keepConsensusTOM = FALSE, saveConsensusTOM = FALSE, ...)); if (is.null(r)) { cat("  in", k, "\n"); return(invisible()) }
  put("hcm", paste0(k, "/l"), unname(r$labels)); put("hcm", paste0(k, "/u"), unname(r$unmergedLabels)); mes("hcm", k, r$multiMEs); for (b in seq_along(r$dendrograms)) put("hcm", paste0(k, "/h", b), r$dendrograms[[b]]$height) }
# R splits genes into blocks with set.seed(NULL), differently each time. These are the blocks for the seed that was given.
auto <- function(size) { b <- WGCNA:::.orderLabelsBySize(quiet(consensusProjectiveKMeans(D, preferredSize = size, sizePenaltyPower = 5, checkData = FALSE, nCenters = 20, randomSeed = 12345))$clusters); as.numeric(b) }
b120 <- auto(120); b230 <- auto(230); hcm("large", D, "no", "flat", blocks = b230, minModuleSize = 8)
hcm("default", D, "no", "flat"); hcm("nest", D, "mix", "nest", minModuleSize = 8); hcm("blocks", D, "nu", "nest", blocks = b120, minModuleSize = 8); hcm("weights", D, "no", "mean", multiWeights = DW, minModuleSize = 8, excludeGrey = TRUE); hcm("sub", D, "no", "sub", minModuleSize = 8)
set.seed(41); for (i in 1:50) { o <- list(minModuleSize = pick(c(5, 8, 12)), deepSplit = pick(c(2, 4)), mergeCutHeight = pick(c(0, .15, .3)), minCoreKME = pick(c(.5, .7)), minKMEtoStay = pick(c(.2, .4)), maxBlockSize = pick(c(120, 1000))); it <- sample(0:1, 1); bme <- pick(c(NA, .3, .6)); st <- if (o$maxBlockSize == 1000) pick(c(NA, .5)) else NA; crit <- pick(c("Individual fraction", "Common fraction")); t <- pick(names(trees)); n <- pick(names(nets)); k <- paste0("g", i)
  put("hgrid", paste0(k, "/s"), c(t, n, crit)); put("hgrid", paste0(k, "/o"), c(it, bme, st, unlist(o))); if (o$maxBlockSize == 120) o$blocks <- b120; a <- c(o, list(iteratePruningAndMerging = it == 1)); if (!is.na(bme)) a <- c(a, list(useBranchEigennodeDissim = TRUE, minBranchEigennodeDissim = bme)); if (!is.na(st)) a <- c(a, list(stabilityLabels = sl, minStabilityDissim = st, stabilityCriterion = crit))
  r <- run(do.call(hierarchicalConsensusModules, c(list(D, networkOptions = nets[[n]], consensusTree = trees[[t]], keepConsensusTOM = FALSE, saveConsensusTOM = FALSE), a))); if (is.null(r)) cat("  in", k, "\n") else { put("hgrid", paste0(k, "/l"), unname(r$labels)); put("hgrid", paste0(k, "/u"), unname(r$unmergedLabels)) } }
r <- run(sampledHierarchicalConsensusModules(D, networkOptions = nets$no, consensusTree = trees$nest, nRuns = 3, nPowerCheckSamples = 100, minModuleSize = 8, saveRunningResults = FALSE))
for (i in seq_along(r)) { put("shc", paste0(i, "/l"), unname(r[[i]]$mods$labels)); put("shc", paste0(i, "/s"), unlist(r[[i]]$samples)); put("shc", paste0(i, "/p"), unlist(r[[i]]$powers)) }
trees$small <- tr(co(calibration = "single quantile", sampleForCalibrationFactor = 5, analysisName = "s"), c("a", "b", "c")); hcm("stream", D, "no", "small", blocks = b120, minModuleSize = 8)
finish("consensusmodules")
