#!/usr/bin/env Rscript
# Benchmark WGCNA::cor / WGCNA::bicor against the napkin-math estimates.
# Usage: Rscript WGCNA.jl/test/benchmark/bench_cor.R [n] [p]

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

cat(sprintf("R WGCNA::cor / bicor  n=%d p=%d  (data: %s)\n", n, p, basename(data.file)))

t_cor <- system.time(r <- WGCNA::cor(X, use = "all.obs"))[["elapsed"]]
cat(sprintf("  cor    : %8.3f s\n", t_cor))

t_bicor <- system.time(b <- WGCNA::bicor(X, use = "all.obs"))[["elapsed"]]
cat(sprintf("  bicor  : %8.3f s\n", t_bicor))

# Sanity checksum so the Julia run can be compared on identical input.
cat(sprintf("  cor sum(checksum)    : %.10e\n", sum(as.numeric(r[upper.tri(r)]))))
cat(sprintf("  bicor sum(checksum)  : %.10e\n", sum(as.numeric(b[upper.tri(b)]))))
