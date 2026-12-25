#!/usr/bin/env Rscript
# Consensus calculations and consensus topological overlaps.
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "consensusdata.R"))
for (s in names(X)) { put("in", paste0("X", s), X[[s]]); put("in", paste0("B", s), XB[[s]]); put("in", paste0("W", s), WT[[s]]) }
put("in", "sl", sl); put("in", "mod", mod)
thin <- function(v, by) v[seq(1, length(v), by = by)]
# Entry-by-entry consensus. A: overlap-like; N: with negative and missing entries, only without calibration.
set.seed(5); m <- 3000; A <- lapply(1:3, function(i) grid10(runif(m)^(1 + i) * 0.98 + 0.01)); A[[3]][1:600] <- round(A[[3]][1:600], 1) + 0.0625
N <- lapply(1:3, function(i) { v <- grid10(rnorm(m)); v[sample(m, 300)] <- NA; v }); N[[1]][1:5] <- N[[2]][1:5] <- N[[3]][1:5] <- NA
names(A) <- names(N) <- c("a", "b", "c"); for (s in 1:3) { put("in", paste0("A", s), A[[s]]); put("in", paste0("N", s), N[[s]]) }
cc <- function(k, d, o, ...) { r <- quiet(consensusCalculation(d, o, randomSeed = 7, saveConsensusData = FALSE, ...))
  put("cc", paste0(k, "/v"), thin(BD.getData(r$consensusData, blocks = 1), 11)); put("cc", paste0(k, "/n"), r$originCount) }
for (cal in c("none", "single quantile", "full quantile")) for (q in c(0, .25, .5, 1)) cc(paste(cal, q), A, co(calibration = cal, consensusQuantile = q, sampleForCalibrationFactor = 10))
for (cal in c("none", "single quantile", "full quantile")) cc(paste(cal, "mean"), A, co(calibration = cal, useMean = TRUE, setWeights = c(1, 3, .5), calibrationQuantile = .8, sampleForCalibration = FALSE))
for (q in c(0, .3, 1)) for (neg in 0:1) cc(paste("neg", q, neg), N, co(calibration = "none", consensusQuantile = q, suppressNegativeResults = neg == 1)); cc("negmean", N, co(calibration = "none", useMean = TRUE))
cc("one", A[1], co(calibration = "single quantile")); cc("two", A[2:3], co(consensusQuantile = .4))
sq <- co(calibration = "single quantile", sampleForCalibrationFactor = 10, analysisName = "sq"); fq <- co(consensusQuantile = .5, analysisName = "fq"); mn <- co(calibration = "none", useMean = TRUE)
trees <- list(flat = tr(sq, c("a", "b", "c")), nest = tr(sq, list("a", tr(sq, c("b", "c")))), deep = tr(fq, list(tr(sq, list("c", tr(fq, c("a", "b")))), "b")), mix = tr(mn, list(tr(fq, c("a", "c")), tr(sq, c("b", "a")), "c")), order = tr(sq, c("c", "a")))
for (k in names(trees)) { r <- quiet(hierarchicalConsensusCalculation(A, trees[[k]], randomSeed = 11, saveConsensusData = FALSE)); put("hc", paste0(k, "/v"), thin(BD.getData(r$consensusData, blocks = 1), 11)); put("hc", paste0(k, "/n"), r$originCount)
  put("hc", paste0(k, "/s"), thin(simpleHierarchicalConsensusCalculation(N, trees[[k]]), 11)); put("hc", paste0(k, "/i"), consensusTreeInputs(trees[[k]])) }
put("hc", "simple", thin(simpleConsensusCalculation(N, co(consensusQuantile = .3)), 11))
# Consensus overlaps.
ct <- function(k, d, ..., by = 97) { r <- quiet(consensusTOM(d, ..., saveIndividualTOMs = FALSE, saveConsensusTOMs = FALSE, returnTOMs = TRUE, nThreads = 1))
  for (b in seq_along(r$consensusTOM)) put("ct", paste0(k, "/t", b), thin(as.vector(r$consensusTOM[[b]]), by)); put("ct", paste0(k, "/n"), r$originCount); put("ct", paste0(k, "/g"), as.numeric(r$goodSamplesAndGenes$goodGenes)) }
two <- rep(1:2, c(230, 70)); put("in", "two", two)
ct("basic", D); ct("q", D, consensusQuantile = .5, networkType = "signed", power = c(8, 10, 12), TOMType = "signed", TOMDenom = "mean"); ct("full", D, networkCalibration = "full quantile", consensusQuantile = .25)
ct("none", D, networkCalibration = "none", corType = "bicor", maxPOutliers = .1); ct("mean", D, useMean = TRUE, setWeights = c(1, 2, 4)); ct("blocks", D, blocks = two); ct("auto", DB, maxBlockSize = 120, nPreclusteringCenters = 20); ct("bad", DB)
ct("user", D, blocks = two, useBlocks = 2); ct("nosample", D, sampleForCalibration = FALSE, calibrationQuantile = .9)
r <- quiet(consensusTOM(D, saveIndividualTOMs = FALSE, saveConsensusTOMs = FALSE, returnTOMs = TRUE, getNetworkCalibrationSamples = TRUE)); s <- r$networkCalibrationSamples[[1]]
put("ct", "si", thin(s$sampleIndex, 97)); put("ct", "sv", s$TOMSamples[seq(1, nrow(s$TOMSamples), 97), ])
no <- newNetworkOptions(); nb <- newNetworkOptions(correlationOptions = newCorrelationOptions(corType = "bicor"), networkType = "signed", power = 12); nu <- newNetworkOptions(networkType = "unsigned", TOMType = "unsigned", TOMDenom = "min", power = 5)
sq <- co(calibration = "single quantile", analysisName = "x"); fq <- co(consensusQuantile = .5, analysisName = "y")
ht <- function(k, d, n, t, ...) { r <- quiet(hierarchicalConsensusTOM(d, networkOptions = n, consensusTree = t, ..., keepIndividualTOMs = FALSE, saveConsensusTOM = FALSE))
  for (b in seq_len(BD.nBlocks(r$consensusData))) put("ht", paste0(k, "/t", b), thin(as.vector(BD.getData(r$consensusData, blocks = b)), 97)); put("ht", paste0(k, "/n"), r$originCount) }
flat <- tr(sq, c("a", "b", "c")); nest <- tr(sq, list("c", tr(fq, c("a", "b"))))
ht("flat", D, no, flat); ht("nest", D, multiData(a = no, b = nb, c = nu), nest); ht("blocks", D, no, nest, blocks = two); ht("auto", DB, nu, flat, maxBlockSize = 120, nPreclusteringCenters = 20); s5 <- co(calibration = "single quantile", sampleForCalibrationFactor = 5, analysisName = "s5"); ht("stream", D, no, tr(s5, list("b", tr(s5, c("a", "c")))), blocks = two); ct("stream", D, blocks = two, sampleForCalibrationFactor = 5)
ht("weights", D, no, flat, multiWeights = DW); ht("badweights", DB, nu, nest, multiWeights = DW)
WL <- WT; WL$b[1:15, c(5, 200)] <- 1/1024; ht("lowweights", D, no, flat, multiWeights = list2multiData(WL))   # removes two genes
r <- quiet(consensusDissTOMandTree(D, 8)); put("dt", "d", thin(as.vector(r$consensusTOM), 211)); put("dt", "h", r$consTree$height); put("dt", "o", r$consTree$order)
finish("consensus")
