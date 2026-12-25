#!/usr/bin/env Rscript
# modulePreservation. Each result is stored flat: names and values of every table, then every permuted statistic.
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "refio.R"))
ns <- asNamespace("WGCNA")
# Adjacency input and interpolation always fail in WGCNA 1.74, on undefined variables and a one-row apply().
patch <- function(f, old, new, n = 1) { s <- paste(deparse(get(f, ns), width.cutoff = 500), collapse = "\n"); stopifnot(length(gregexpr(old, s, fixed = TRUE)[[1]]) == n, grepl(old, s, fixed = TRUE)); g <- eval(parse(text = gsub(old, new, s, fixed = TRUE)), ns); assignInNamespace(f, g, "WGCNA") }
patch(".modulePreservationInternal", "spaces = indentSpaces(indent)", "weightsRef = weightsTest = weightsRefP = NULL; spaces = indentSpaces(indent)")
patch(".coreCalcForExpr", "modSizes = table(colors)", "modSizes = table(colors); ModuleCorData1 = adjacency1 = matrix(1, 2, 2)")
patch("modulePreservation", "goldSD = apply(permOut[[iref]][[tnet]]$regStats[goldRowPerm, regInd, ], 2, sd, na.rm = TRUE)", "goldSD = sd(permOut[[iref]][[tnet]]$regStats[goldRowPerm, regInd, ], na.rm = TRUE)")
# Connectivities, ratios and clustering coefficients without first adding the unit diagonal, which costs R up to all digits of small adjacencies.
for (i in c("1", "3")) patch(".coreCalcForExpr", paste0("apply(adjacency", i, ", 2, sum, na.rm = TRUE)"), paste0("apply(adjacency", i, " - diag(diag(adjacency", i, ")), 2, sum, na.rm = TRUE) - is.na(diag(adjacency", i, "))"))
assignInNamespace(".clusterCoeff", function(A) { d <- diag(A); diag(A) <- 0; s <- colSums(A); q <- colSums(A^2); e <- s^2 + 2 * d * s - q; ifelse(e == 0, 0, (colSums((A %*% A) * A) + 2 * d * q) / e) }, "WGCNA")
assignInNamespace(".MAR", function(adjacency) { q <- colSums(adjacency^2 - diag(diag(adjacency)^2)); d <- colSums(adjacency - diag(diag(adjacency))); ifelse(1 + d == 1, NA, q / d) }, "WGCNA")
simdata <- function(seed, n, p, k, noise, strength) { set.seed(seed); m <- rep(0:k, length.out = p); E <- matrix(rnorm(n * (k + 1)), n); round(E[, m + 1] * rep(ifelse(m > 0, strength + m / (2 * k), 0), each = n) * rep(rep(c(1, 1, -1), length.out = p), each = n) + noise * matrix(rnorm(n * p), n), 3) }
X <- list(A = simdata(1, 20, 96, 5, 1, .8), B = simdata(2, 26, 96, 5, 1, .6), C = simdata(3, 16, 96, 5, 1.2, 1))
set.seed(4); mod <- rep(0:5, length.out = 96); mod[c(5, 17, 29, 41, 53, 65, 77, 89)] <- c(10, rep(11, 7)); testmod <- mod; testmod[sample(96, 40)] <- sample(0:4, 40, TRUE)
id <- paste0("g", 1:96); ix <- list(A = 1:96, B = sample(96, 88), C = sample(96, 80)); W <- N <- D <- list()
for (s in names(X)) { D[[s]] <- X[[s]][, ix[[s]]]; colnames(D[[s]]) <- id[ix[[s]]]; W[[s]] <- round(matrix(runif(length(D[[s]]), .2, 1), nrow(D[[s]])), 2); x <- D[[s]]; x[sample(length(x), 60)] <- NA; N[[s]] <- x; put("in", paste0("D", s), D[[s]]); put("in", paste0("N", s), N[[s]]); put("in", paste0("W", s), W[[s]]); put("in", paste0("ix", s), ix[[s]]) }
cols <- list(A = mod[ix$A], B = testmod[ix$B], C = mod[ix$C]); put("in", "mod", mod); put("in", "testmod", testmod)
md <- list2multiData(D); mn <- list2multiData(N); mw <- list2multiData(W); AD <- list2multiData(lapply(D, function(x) adjacency(x, power = 2))); AN <- AD; AN[[2]]$data[cbind(c(3, 9, 40), c(9, 40, 3))] <- NA; AN[[2]]$data[cbind(c(9, 40, 3), c(3, 9, 40))] <- NA
flat <- function(k, r, perms = TRUE) for (i in seq_along(r$quality$observed)) for (t in seq_along(r$quality$observed[[i]])) if (is.data.frame(r$quality$observed[[i]][[t]]) || is.matrix(r$quality$observed[[i]][[t]])) {
  n <- v <- NULL; add <- function(x) { x <- as.matrix(x); n <<- c(n, colnames(x)); v <<- c(v, x) }
  for (g in c("quality", "preservation", "accuracy", "referenceSeparability", "testSeparability")) for (f in c("observed", "Z", "log.p", "log.pBonf", "q")) if (!is.null(r[[g]][[f]])) add(r[[g]][[f]][[i]][[t]])
  key <- paste(k, i, t); put("mp", paste0(key, "/names"), n); put("mp", paste0(key, "/v"), v); put("mp", paste0(key, "/rows"), rownames(r$quality$observed[[i]][[t]])); ps <- r$permutationDetails$permutedStatistics[[i]][[t]]
  if (is.matrix(r$accuracy$observedCounts[[i]][[t]])) { put("mp", paste0(key, "/counts"), r$accuracy$observedCounts[[i]][[t]]); put("mp", paste0(key, "/fisher"), r$accuracy$observedFisherPvalues[[i]][[t]]) }
  if (perms) { put("mp", paste0(key, "/reg"), c(ps$regStats)); put("mp", paste0(key, "/fix"), c(ps$fixStats)) } else { put("mp", paste0(key, "/size"), r$permutationDetails$interpolationModuleSizes[[i]][[t]]); put("mp", paste0(key, "/reg"), c(ps$regStats[, , 1])) }
}
# Cases are independent (each sets its own seed), so they run in four processes at the end.
jobs <- list(); run <- function(k, d, l, ..., nPermutations = 4, perms = TRUE) { force(k); force(d); force(l); a <- list(...); jobs[[length(jobs) + 1]] <<- function() do.call(run1, c(list(k, d, l), a, list(nPermutations = nPermutations, perms = perms))) }
run1 <- function(k, d, l, ..., nPermutations, perms, workers = 0) { if (workers) quiet(enableWGCNAThreads(workers)); r <- tryCatch(quiet(ns$modulePreservation(d, l, ..., nPermutations = nPermutations, savePermutedStatistics = FALSE, plotInterpolation = FALSE, verbose = 0)), error = function(e) { cat("ERROR", k, conditionMessage(e), "\n"); NULL }); if (!is.null(r)) flat(k, r, perms) }
words <- function(l) lapply(l, function(x) labels2colors(x))
run("basic", md, cols); run("words", md, words(cols), referenceNetworks = 1:2); run("tests", md, cols, referenceNetworks = c(3, 1), testNetworks = list(1:2, 3)); run("onlyref", md, cols["A"]); run("q", md, cols, calculateQvalue = TRUE); run("keep", md, cols["A"], discardInvalidOutput = FALSE)
cn <- cols; cn$A[c(1, 8, 20)] <- NA; cn$B[4] <- NA; run("na", md, cn); run("spare", md, cols, greyName = 3, goldName = 0.5); run("spare2", md, cols, greyName = "4"); run("three", md, cols, ccTupletSize = 3); run("seed", md, cols, workers = 2, randomSeed = 7, parallelCalculation = TRUE, referenceNetworks = 1:2)
two <- lapply(cols["A"], function(x) { x[which(x == 11)[-(1:2)]] <- 0; x }); run("two", md, two, networkType = "signed", nPermutations = 3)
run("adj", AD, cols, dataIsExpr = FALSE); run("adjall", AD, cols, dataIsExpr = FALSE, calculateCor.kIMall = TRUE, calculateClusterCoeff = TRUE, restrictSummaryForGeneralNetworks = FALSE, includekMEallInSummary = TRUE); run("adjmax", AD, words(cols), dataIsExpr = FALSE, maxModuleSize = 9, maxGoldModuleSize = 12, calculateCor.kIMall = TRUE); run("adjbicor", AD, cols, dataIsExpr = FALSE, corFnc = "bicor", calculateClusterCoeff = TRUE); run("adjna", AN, cols["A"], dataIsExpr = FALSE, calculateCor.kIMall = TRUE)
# Genes seen in three samples, or constant, which checkData would refuse; adjacencies that are 0 between all modules.
few <- md; few[[1]]$data[4:20, 9] <- NA; few[[1]]$data[, 15] <- 2; few[[2]]$data[1:23, 11] <- NA; for (nt in c("unsigned", "signed hybrid")) for (f in c("cor", "bicor")) run(paste("few", nt, f), few, cols, checkData = FALSE, networkType = nt, corFnc = f)
bl <- AD; bl[[1]]$data <- bl[[1]]$data * outer(cols$A, cols$A, "=="); bl[[2]]$data <- bl[[2]]$data * outer(cols$B, cols$B, "=="); run("blocks", bl, cols["A"], dataIsExpr = FALSE)
# Sizes of artificial modules: the loop of modulePreservation on its own.
src <- deparse(get("modulePreservation", ns)); at <- grep("^ *nPermMods = 10$", src); end <- grep("if (skip) {", src, fixed = TRUE)[1]; loop <- parse(text = c(src[at:(end - 1)]))
set.seed(9); isz <- NULL; for (g in 1:120) { oms <- pmax(3, round(exp(runif(sample(6:9, 1), log(4), log(sample(c(30, 300, 2000), 1)))))); if (g %% 4 == 0) oms <- pmax(oms, 25 + g); obsModSizes <- list(oms); nRefGenes <- round(sum(oms) * runif(1, .3, 2)); maxModuleSize <- sample(c(50, 1000), 1); ref <- tnet <- 1; spaces <- ""; quiet(eval(loop)); put("sizes", paste(g, "in"), c(nRefGenes, maxModuleSize, oms)); put("sizes", paste(g, "out"), if (skip) -1 else permModSizes) }
# q-values, some of them 0.
set.seed(10); lp <- cbind(moduleSize = 1:60, `log.psummary.qual` = 0, `log.p.a` = c(-(1:30)^2, log10(runif(30))), `log.p.b` = c(-(1:20) * 60, log10(runif(40))), `log.p.c` = c(rep(NA, 5), log10(runif(55)))); lp <- as.data.frame(lp); put("q", "in", as.matrix(lp)); r <- quiet(ns$.qValueFromP(list(list(lp)), summaryCols = 2, summaryInd = list(3:5)))[[1]][[1]]; put("q", "names", names(r)); put("q", "v", as.matrix(r))
# Random settings.
set.seed(20); grid <- NULL
for (g in 1:40) { s <- list(net = sample(3, 1), fnc = sample(2, 1), miss = sample(2, 1), wt = sample(2, 1), maxm = sample(c(6, 11, 1000), 1), gold = sample(c(5, 14, 1000), 1), quick = sample(c(0, .1, 1), 1), cc = sample(2, 1), kall = sample(2, 1), seed = sample(1000, 1), ref = sample(3, 1), grey = sample(2, 1)); if (s$fnc == 2) s$wt <- 1; grid <- rbind(grid, unlist(s))
  run(paste0("g", g), if (s$miss == 2) mn else md, cols, multiWeights = if (s$wt == 2) mw, networkType = c("unsigned", "signed", "signed hybrid")[s$net], corFnc = c("cor", "bicor")[s$fnc], maxModuleSize = s$maxm, maxGoldModuleSize = s$gold, quickCor = s$quick, calculateClusterCoeff = s$cc == 2, includekMEallInSummary = s$kall == 2, randomSeed = s$seed, referenceNetworks = s$ref, greyName = if (s$grey == 2) 2, nPermutations = 3) }
put("in", "grid", grid)
# Interpolation needs more than five modules and 1000 assigned genes. Julia repeats this simulation.
big <- list(A = simdata(11, 12, 1300, 8, 1, .8), B = simdata(12, 14, 1300, 8, 1, .5)); for (s in 1:2) colnames(big[[s]]) <- paste0("g", 1:1300); put("in", "big", colSums(big$A)[1:50]); bm <- rep(0:8, length.out = 1300); bm[bm > 2 & (1:1300) %% 3 == 0] <- 1; put("in", "bm", bm); big <- list2multiData(big)
for (nt in c("unsigned", "signed", "signed hybrid")) run(paste("interp", nt), big, list(A = bm, B = bm), useInterpolation = TRUE, networkType = nt, maxModuleSize = 150, nPermutations = 5, perms = FALSE)
tiny <- bm; tiny[tiny == 7][-(1:2)] <- 1; run("interptiny", big, list(A = tiny, B = NA), useInterpolation = TRUE, maxModuleSize = 150, nPermutations = 3, perms = FALSE); five <- bm %% 5; run("five", big, list(A = five, B = NA), useInterpolation = TRUE, maxModuleSize = 150, nPermutations = 2)
run("interpadj", list2multiData(lapply(1:2, function(s) adjacency(big[[s]]$data, power = 2))), list(A = bm, B = bm), useInterpolation = TRUE, dataIsExpr = FALSE, maxModuleSize = 150, nPermutations = 4, perms = FALSE, calculateClusterCoeff = TRUE)
run("interpcolor", big, list(A = bm + 0, B = NA), useInterpolation = TRUE, maxModuleSize = 90, nPermutations = 3, perms = FALSE); run("nointerp", md, cols, useInterpolation = TRUE)
r0 <- quiet(ns$modulePreservation(md, cols, nPermutations = 0, verbose = 0)); put("mp", "zero/q", as.matrix(r0$observed[[1]]$quality[[2]])); put("mp", "zero/i", as.matrix(r0$observed[[1]]$inter[[2]])); put("mp", "zero/a", r0$observed[[1]]$accuracy[[2]])
refio.lines <- c(refio.lines, unlist(parallel::mclapply(jobs, function(j) { grDevices::pdf(NULL); refio.lines <<- character(0); j(); refio.lines }, mc.cores = 4, mc.preschedule = FALSE)))
finish("preservation")
