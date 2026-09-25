#!/usr/bin/env Rscript
# Benchmark WGCNA::adjacency / WGCNA::TOMsimilarity against the napkin estimates.
# Usage: Rscript WGCNA.jl/test/benchmark/bench_network.R [n] [p]

suppressPackageStartupMessages(library(WGCNA))

args <- commandArgs(trailingOnly = TRUE)
n <- if (length(args) >= 1) as.integer(args[1]) else 200L
p <- if (length(args) >= 2) as.integer(args[2]) else 2000L

set.seed(42)
X <- matrix(rnorm(n * p), n, p)

# Write the exact matrix so the Julia benchmark runs on identical data and the
# checksums below are directly comparable.
here <- tryCatch({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grepl("^--file=", a)])
  if (length(f)) dirname(normalizePath(f)) else normalizePath(".")
}, error = function(e) normalizePath("."))
data.file <- file.path(here, "data", sprintf("bench_%d_%d.csv", n, p))
dir.create(dirname(data.file), showWarnings = FALSE, recursive = TRUE)
write.csv(data.frame(X, check.names = FALSE), data.file, row.names = FALSE)

cat(sprintf("R WGCNA::adjacency / TOMsimilarity  n=%d p=%d  (data: %s)\n",
            n, p, basename(data.file)))

t_cor <- system.time(c <- WGCNA::cor(X, use = "all.obs"))[["elapsed"]]
cat(sprintf("  cor                 : %8.3f s\n", t_cor))

t_adj <- system.time(A <- WGCNA::adjacency(X, type = "unsigned", power = 6,
                                           corOptions = list(use = "all.obs")))[["elapsed"]]
cat(sprintf("  adjacency (unsigned): %8.3f s\n", t_adj))

# TOM from a precomputed adjacency, so the two implementations do identical work.
t_tom <- system.time(T <- WGCNA::TOMsimilarity(A, TOMType = "unsigned",
                                               TOMDenom = "mean", verbose = 0))[["elapsed"]]
cat(sprintf("  TOM unsigned (mean) : %8.3f s\n", t_tom))

t_tom2 <- system.time(T2 <- WGCNA::TOMsimilarity(A, TOMType = "signed",
                                                TOMDenom = "mean", verbose = 0))[["elapsed"]]
cat(sprintf("  TOM signed   (mean) : %8.3f s\n", t_tom2))

# Sanity checksums so the Julia run can be compared on identical input.
cat(sprintf("  adj sum(checksum)   : %.10e\n", sum(as.numeric(A[upper.tri(A)]))))
cat(sprintf("  TOMu sum(checksum)  : %.10e\n", sum(as.numeric(T[upper.tri(T)]))))
cat(sprintf("  TOMs sum(checksum)  : %.10e\n", sum(as.numeric(T2[upper.tri(T2)]))))
