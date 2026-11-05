#!/usr/bin/env Rscript
# Benchmark the M5 label layer: normalizeLabels / labels2colors.
# Usage: Rscript WGCNA.jl/test/benchmark/bench_modulecolor.R [p] [nmodules]
#
# Predictions before measuring (see docs/estimates.md):
#   normalizeLabels  O(p log p) expected: it is a factor()+table()+rank() over p labels
#   labels2colors    O(p) expected: one map per label, no sorting
#   standardColors   O(1) (returns a stored vector)
# Both should be memory-bound at these sizes; there is no arithmetic to exploit.

suppressPackageStartupMessages(library(WGCNA))

args <- commandArgs(trailingOnly = TRUE)
p <- if (length(args) >= 1) as.integer(args[1]) else 100000L
nmod <- if (length(args) >= 2) as.integer(args[2]) else 50L

here <- tryCatch({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grepl("^--file=", a)])
  if (length(f)) dirname(normalizePath(f)) else normalizePath(".")
}, error = function(e) normalizePath("."))
data.dir <- file.path(here, "data")
dir.create(data.dir, showWarnings = FALSE, recursive = TRUE)

set.seed(42)
# Unequal module sizes, with a 0/"grey" block, the shape real module labels have.
# Build sizes from cumulative proportions so they sum to exactly p.
w <- runif(nmod, 0.2, 2)
edges <- round(c(0, cumsum(p * w / sum(w))))
sizes <- diff(edges)
stopifnot(all(sizes >= 1), sum(sizes) == p)
labels <- rep(seq_len(nmod), times = sizes)
labels <- sample(labels)              # labels are not sorted in practice
labels[sample(p, floor(p * 0.05))] <- 0L

writeLines(as.character(labels), file.path(data.dir, sprintf("bench_labels_%d_%d.txt", p, nmod)))

cat(sprintf("R label layer  p=%d modules=%d\n", p, nmod))

# Warm up, then report the best of three, matching the Julia harness.
invisible(WGCNA::normalizeLabels(labels))
best <- function(f, n = 3) min(replicate(n, system.time(f())[["elapsed"]]))
t_norm <- best(function() WGCNA::normalizeLabels(labels))
nl <- WGCNA::normalizeLabels(labels)
t_col <- best(function() WGCNA::labels2colors(nl))
cl <- WGCNA::labels2colors(nl)

cat(sprintf("  normalizeLabels  %8.4f s\n", t_norm))
cat(sprintf("  labels2colors    %8.4f s\n", t_col))
# Checksums so the Julia side can confirm it processed identical data.
cat(sprintf("  checksum norm=%s col=%s\n",
            format(sum(as.numeric(nl)), scientific = FALSE, trim = TRUE),
            format(sum(as.numeric(utf8ToInt(paste(cl, collapse = "")))),
                   scientific = FALSE, trim = TRUE)))
