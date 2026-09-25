#!/usr/bin/env Rscript
# Benchmark dist / hclust / cutree against the napkin-math estimates.
# The oracle is fastcluster::hclust, which is what WGCNA itself calls.
# Usage: Rscript WGCNA.jl/test/benchmark/bench_tree.R [np] [nv]

suppressPackageStartupMessages(library(fastcluster))

args <- commandArgs(trailingOnly = TRUE)
np <- if (length(args) >= 1) as.integer(args[1]) else 2000L
nv <- if (length(args) >= 2) as.integer(args[2]) else 200L

set.seed(42)
# np rows are the objects and nv columns the variables. NOTE: the stats::dist()
# in this R installation is patched to use N <- nrow(x), so rows are the
# objects here; passing X straight through is therefore the canonical
# column-wise computation that WGCNA and the Julia port perform.
X <- matrix(rnorm(np * nv), np, nv)

# Write the exact matrix so the Julia benchmark runs on identical data and the
# checksums below are directly comparable.
here <- tryCatch({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grepl("^--file=", a)])
  if (length(f)) dirname(normalizePath(f)) else normalizePath(".")
}, error = function(e) normalizePath("."))
data.file <- file.path(here, "data", sprintf("bench_tree_%d_%d.csv", np, nv))
dir.create(dirname(data.file), showWarnings = FALSE, recursive = TRUE)
write.csv(data.frame(X, check.names = FALSE), data.file, row.names = FALSE)

cat(sprintf("R dist / hclust / cutree  np=%d nv=%d  (data: %s)\n",
            np, nv, basename(data.file)))

metrics <- c("euclidean", "manhattan", "maximum", "canberra")
for (m in metrics) {
  t <- system.time(d <- dist(X, method = m))[["elapsed"]]
  cat(sprintf("  dist %-10s: %8.3f s\n", m, t))
}
# binary needs 0/1 input, so it is timed separately on the sign pattern.
B <- X >= 0
t_bin <- system.time(Db <- dist(B, method = "binary"))[["elapsed"]]
cat(sprintf("  dist %-10s: %8.3f s\n", "binary", t_bin))

d <- dist(X, method = "euclidean")
cat(sprintf("  dist sum(checksum)     : %.10e\n", sum(as.numeric(d))))
cat(sprintf("  binary sum(checksum)   : %.10e\n", sum(as.numeric(Db))))

for (m in c("single", "complete", "average", "mcquitty",
            "ward.D", "centroid", "median", "ward.D2")) {
  t <- system.time(hc <- fastcluster::hclust(d, method = m))[["elapsed"]]
  t_cut <- system.time(cl <- cutree(hc, k = 10L))[["elapsed"]]
  cat(sprintf("  hclust %-9s: %8.3f s   cutree k=10: %7.4f s   sum(h)=%.10e\n",
              m, t, t_cut, sum(hc$height)))
}
