#!/usr/bin/env Rscript
# Times of the Phase 6 functions, on data shared with bench_screening.jl through the folder given.
suppressWarnings(suppressPackageStartupMessages(library(WGCNA))); dir <- commandArgs(TRUE)[1]; ns <- asNamespace("WGCNA")
set.seed(1); n <- 100; p <- 1000; base <- rnorm(n)
X <- sapply(1:p, function(i) base * runif(1) + rnorm(n)); colnames(X) <- paste0("g", 1:p); tm <- rexp(n); ev <- rbinom(n, 1, 0.6)
write.table(cbind(tm, ev, X), file.path(dir, "x.txt"), row.names = FALSE, col.names = FALSE)
tick <- function(k, e) { t <- system.time(utils::capture.output(suppressWarnings(e)))[[3]]; cat(sprintf("%-46s %8.3f s\n", k, t)) }
tick("standardScreeningNumericTrait 1000", standardScreeningNumericTrait(X, X[, 1] + tm))
tick("standardScreeningCensoredTime 300, slow", standardScreeningCensoredTime(tm, ev, X[, 1:300], fastCalculation = FALSE))
tick("networkScreening 1000, 20 ME", networkScreening(tm, as.data.frame(X[, 1:20]), as.data.frame(X)))
A <- abs(cor(X))^2; A <- (A + t(A)) / 2
tick("conformityDecomposition 300", get("conformityDecomposition", ns)(A[1:300, 1:300]))
tick("fundamentalNetworkConcepts 1000", fundamentalNetworkConcepts(A))
tick("adjacency.polyReg 60", get("adjacency.polyReg", ns)(X[, 1:60])); tick("adjacency.splineReg 60", get("adjacency.splineReg", ns)(X[, 1:60]))
data(BrainLists); g <- unique(BrainLists[, 1]); g <- g[seq(1, length(g), length.out = 5000)]
tick("userListEnrichment 5000 genes, brain", userListEnrichment(g, rep(labels2colors(1:20), 250), useBrainLists = TRUE, nameOut = NULL))
