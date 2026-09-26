#!/usr/bin/env Rscript
# Benchmark cutreeDynamicTree / cutreeDynamic against the napkin-math estimates
# in docs/estimates.md. The oracle is dynamicTreeCut itself.
#
# The point of interest is scaling, so the sweep runs a range of object counts
# rather than a single size: the tree method is O(n) in the dendrogram while the
# hybrid method has to materialise every branch and score every merge, which is
# quadratic. Both are timed on the same data the Julia benchmark reads back.
#
# Usage: Rscript WGCNA.jl/test/benchmark/bench_treecut.R [np ...]

suppressPackageStartupMessages({
  library(fastcluster)
  library(dynamicTreeCut)
})

args <- commandArgs(trailingOnly = TRUE)
sizes <- if (length(args) >= 1) as.integer(args) else c(200L, 400L, 800L, 1600L)
nv <- 200L

set.seed(42)

# np rows are the objects and nv columns the variables. NOTE: the stats::dist()
# in this R installation is patched to use N <- nrow(x), so rows are the objects
# here; passing X straight through is therefore the canonical column-wise
# computation that WGCNA and the Julia port perform.
mkdata <- function(np) matrix(rnorm(np * nv), np, nv)

# An order-independent but label-sensitive checksum, so the Julia side can be
# compared without pinning down the two implementations' label orderings.
lblsum <- function(l) sum(sort(l) * seq_along(l))
nmod <- function(l) length(setdiff(unique(l), 0))

# Pick a cut height from the tree itself, K branches down from the root. Doing
# it this way rather than as a fraction of max(height) matters: on random data
# the height range is narrow, so a fixed fraction lands below the whole dendrogram
# and every size would report "no module detected" and do no work at all. Deriving
# the cut from the merge heights holds the branch count roughly constant, so the
# sweep measures scaling rather than changing workloads.
pickcut <- function(hc, K) {
  h <- sort(unique(hc$height))
  h[max(1L, length(h) - K + 1L)]
}

here <- tryCatch({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grepl("^--file=", a)])
  if (length(f)) dirname(normalizePath(f)) else normalizePath(".")
}, error = function(e) normalizePath("."))
dir.create(file.path(here, "data"), showWarnings = FALSE, recursive = TRUE)

cat(sprintf("R dynamicTreeCut cutreeDynamicTree / hybrid  nv=%d\n", nv))
cat(sprintf("%6s %12s %12s %10s %10s %8s %8s %18s %18s\n",
            "np", "hclust(s)", "dist(s)", "tree(s)", "hybrid(s)",
            "tree#", "hyb#", "tree sum", "hybrid sum"))

for (np in sizes) {
  X <- mkdata(np)
  data.file <- file.path(here, "data", sprintf("bench_treecut_%d.csv", np))
  write.csv(data.frame(X, check.names = FALSE), data.file, row.names = FALSE)

  t_dist <- system.time(d <- as.matrix(dist(X)))[["elapsed"]]
  t_hc <- system.time(hc <- fastcluster::hclust(dist(X), method = "average"))[["elapsed"]]
  # NOTE: this R's stats::dist returns a compact "dist" object, which hclust
  # accepts directly but dynamicTreeCut rejects ("distM must be a matrix"), hence
  # the as.matrix() above.
  cut <- pickcut(hc, 20L)
  # deepSplit TRUE exercises the refinement pass, which is the expensive part of
  # the tree method.
  t_tree <- system.time(lt <- cutreeDynamic(hc, cutHeight = cut, minClusterSize = 5L,
                                            method = "tree", deepSplit = TRUE))[["elapsed"]]
  t_hyb <- system.time(lh <- cutreeDynamic(hc, cutHeight = cut, minClusterSize = 5L,
                                           method = "hybrid", distM = d,
                                           deepSplit = TRUE))[["elapsed"]]
  cat(sprintf("%6d %12.3f %12.3f %10.3f %10.3f %8d %8d %18.0f %18.0f\n",
              np, t_hc, t_dist, t_tree, t_hyb, nmod(lt), nmod(lh),
              lblsum(lt), lblsum(lh)))
}
