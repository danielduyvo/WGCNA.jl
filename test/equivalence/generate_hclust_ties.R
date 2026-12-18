#!/usr/bin/env Rscript
#
# Tie-heavy (and large random) hclust corpus against fastcluster::hclust.
#
# Usage (from the repository root):
#   Rscript test/equivalence/generate_hclust_ties.R              # gate corpus -> ref/
#   Rscript test/equivalence/generate_hclust_ties.R large <dir>  # n = 2000/5000 cases -> <dir>
#   Rscript test/equivalence/generate_hclust_ties.R gateall <dir> # gate cases, all 8 methods
#
# The gate profile records the six methods ported from fastcluster's NN-chain
# and MST code. centroid/median (fastcluster's generic_linkage, not ported) are
# recorded only by the other profiles, to measure the remaining divergence.
#
# Inputs are not published as matrices. Every dissimilarity is a closed-form
# function of the Park-Miller "minimal standard" stream
#   x[k+1] = 16807 * x[k] mod (2^31 - 1)
# which is exact in double precision (16807 * (2^31 - 2) < 2^53) and therefore
# reproduced bit for bit by test/equivalence/hcties.jl. The values are integers,
# square roots of integers, k/100, or x/(2^31 - 1): one correctly rounded IEEE
# operation each (or a table lookup, for the signed-zero kind), so R and Julia
# build identical matrices. A probe of input
# values (hex) is published per case so the Julia side checks that claim
# before comparing anything.
#
# Writes (gate profile):
#   ref/hcties_cases.csv        case, kind, n, seed
#   ref/hcties_input_probe.csv  case, k, value     (k = 1-based condensed index)
#   ref/hcties_fastcluster.csv  case, method, row, m1, m2, height, order
# Heights are written with sprintf("%a"), i.e. exactly.

suppressPackageStartupMessages(library(fastcluster))

args <- commandArgs(trailingOnly = TRUE)
profile <- if (length(args) >= 1) args[1] else "gate"

here <- tryCatch({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grepl("^--file=", a)])
  if (length(f)) normalizePath(dirname(f)) else normalizePath(".")
}, error = function(e) normalizePath("."))
outdir <- if (length(args) >= 2) args[2] else file.path(here, "ref")
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
prefix <- if (profile == "gate") "hcties" else paste0("hcties_", profile)

M <- 2147483647

# n draws from the stream, starting after `x`. Returns list(values, state).
draws <- function(x, n) {
  out <- numeric(n)
  for (k in seq_len(n)) {
    x <- (16807 * x) %% M
    out[k] <- x
  }
  list(v = out, x = x)
}

# Condensed (row-major strict upper triangle) dissimilarity for one case.
make_condensed <- function(kind, n, seed) {
  nn <- n * (n - 1) / 2
  x0 <- seed
  pts <- function(dim, K) {
    r <- draws(x0, n * dim)
    matrix(r$v %% K, nrow = n, ncol = dim, byrow = TRUE)
  }
  pair_rows <- rep.int(seq_len(n - 1), (n - 1):1)
  pair_cols <- unlist(lapply(seq_len(n - 1), function(i) (i + 1):n))
  switch(kind,
    int3   = 1 + draws(x0, nn)$v %% 3,
    int10  = 1 + draws(x0, nn)$v %% 10,
    round2 = floor(draws(x0, nn)$v / M * 100) / 100,
    cont   = draws(x0, nn)$v / M,
    # Signed zeros: fastcluster orders merges with `<`, under which -0 == 0,
    # so a sort keyed on anything stricter (Julia's isless) reorders them.
    # The -0 is made at run time: R's byte-code compiler pools constants by
    # identical(), which equates -0 and 0, so a literal c(-0, 0, ...) inside a
    # compiled function comes out as c(-0, -0, ...).
    zeros  = { tab <- c(0, 0, 1, 2); tab[1] <- -tab[1]
               tab[draws(x0, nn)$v %% 4 + 1] },
    grid1d = { P <- pts(1, 5); abs(P[pair_rows, 1] - P[pair_cols, 1]) },
    grid2d = { P <- pts(2, 5)
               sqrt((P[pair_rows, 1] - P[pair_cols, 1])^2 +
                    (P[pair_rows, 2] - P[pair_cols, 2])^2) },
    manh3d = { P <- pts(3, 4)
               abs(P[pair_rows, 1] - P[pair_cols, 1]) +
               abs(P[pair_rows, 2] - P[pair_cols, 2]) +
               abs(P[pair_rows, 3] - P[pair_cols, 3]) },
    stop("unknown kind ", kind))
}

# Case list. Tie kinds at several sizes and seeds; `cont` (almost tie-free)
# alongside as the random reference. Seeds are distinct per (kind, n, rep).
kinds_tie <- c("int3", "int10", "round2", "grid1d", "grid2d", "manh3d")
cases <- if (profile %in% c("gate", "gateall")) {
  rbind(
    expand.grid(kind = kinds_tie, n = c(5, 12, 33, 100), rep = 1:3,
                stringsAsFactors = FALSE),
    expand.grid(kind = kinds_tie, n = 250, rep = 1, stringsAsFactors = FALSE),
    data.frame(kind = "int10", n = 1000, rep = 1),
    data.frame(kind = "zeros", n = c(12, 33, 100), rep = 1),
    data.frame(kind = "cont", n = c(12, 100, 2000), rep = 1))
} else {
  rbind(
    data.frame(kind = c("cont", "cont"), n = c(2000, 5000), rep = 2),
    data.frame(kind = c("int10", "round2", "grid2d", "int3"),
               n = c(5000, 5000, 2000, 2000), rep = 2))
}
cases$seed <- 1000 * match(cases$kind, c(kinds_tie, "cont", "zeros")) +
  100 * cases$rep + (cases$n %% 97) + 1
# Targeted cases, found by searching seeds for inputs on which a mutant of the
# port that survived the corpus above disagrees with the port (the port then
# has to agree with fastcluster on them):
#   int3/50   -- NN-chain restarted from the first active node after every
#                merge instead of resuming three links back (average linkage);
#   grid2d/12 -- ward.D2 heights square-rooted after the stable sort instead of
#                before it (two squared heights share a square root).
if (profile %in% c("gate", "gateall")) {
  cases <- rbind(cases,
                 data.frame(kind = c("int3", "grid2d"), n = c(50, 12), rep = NA,
                            seed = c(509302, 1158660)))
}
cases$case <- seq_len(nrow(cases))

METHODS <- c("single", "complete", "average", "mcquitty", "ward.D", "ward.D2")
if (profile != "gate") METHODS <- c(METHODS, "centroid", "median")

res <- vector("list", nrow(cases) * length(METHODS))
probe <- vector("list", nrow(cases))
ri <- 0L
for (ci in seq_len(nrow(cases))) {
  cs <- cases[ci, ]
  v <- make_condensed(cs$kind, cs$n, cs$seed)
  nn <- length(v)
  ks <- unique(c(seq_len(min(nn, 40)), round(seq(1, nn, length.out = 60)), nn))
  probe[[ci]] <- data.frame(case = cs$case, k = ks, value = sprintf("%a", v[ks]))
  d <- structure(v, Size = as.integer(cs$n), Diag = FALSE, Upper = FALSE,
                 class = "dist")
  for (mth in METHODS) {
    hc <- fastcluster::hclust(d, method = mth)
    ri <- ri + 1L
    res[[ri]] <- data.frame(case = cs$case, method = mth, row = seq_len(cs$n),
                            m1 = c(hc$merge[, 1], NA), m2 = c(hc$merge[, 2], NA),
                            height = c(sprintf("%a", hc$height), NA),
                            order = hc$order)
  }
  cat(sprintf("case %3d %-7s n=%5d seed=%d\n", cs$case, cs$kind, cs$n, cs$seed))
}

write.csv(cases[, c("case", "kind", "n", "seed")],
          file.path(outdir, paste0(prefix, "_cases.csv")), row.names = FALSE,
          quote = FALSE)
write.csv(do.call(rbind, probe),
          file.path(outdir, paste0(prefix, "_input_probe.csv")), row.names = FALSE,
          quote = FALSE)
write.csv(do.call(rbind, res),
          file.path(outdir, paste0(prefix, "_fastcluster.csv")),
          row.names = FALSE, na = "NA", quote = FALSE)
cat("done\n")
