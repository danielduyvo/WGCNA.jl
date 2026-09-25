#!/usr/bin/env Rscript
#
# Generate R↔Julia equivalence fixtures and reference outputs.
#
# Usage (from the repository root):
#   Rscript WGCNA.jl/test/equivalence/generate_fixtures.R
#
# Writes:
#   WGCNA.jl/test/equivalence/data/<name>.csv        input matrix (R column names V1..Vp)
#   WGCNA.jl/test/equivalence/ref/<name>_<op>.csv    R reference output
#
# R's `write.csv` writes "NA" for missing, which Julia's DelimitedFiles reads as a
# missing Float64 — so the fixture round-trips losslessly.

suppressPackageStartupMessages(library(WGCNA))

here <- tryCatch({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grepl("^--file=", a)])
  if (length(f)) normalizePath(dirname(f)) else normalizePath(".")
}, error = function(e) normalizePath("."))

data.dir <- file.path(here, "data")
ref.dir  <- file.path(here, "ref")
dir.create(data.dir, showWarnings = FALSE, recursive = TRUE)
dir.create(ref.dir,  showWarnings = FALSE, recursive = TRUE)

set.seed(42)

emit <- function(name, X) {
  X <- as.matrix(as.data.frame(X))
  storage.mode(X) <- "double"
  colnames(X) <- paste0("V", seq_len(ncol(X)))
  write.csv(data.frame(X, check.names = FALSE),
            file.path(data.dir, paste0(name, ".csv")),
            row.names = FALSE, na = "NA")
  X
}

save_ref <- function(name, op, M) {
  write.csv(data.frame(M, check.names = FALSE),
            file.path(ref.dir, paste0(name, "_", op, ".csv")),
            row.names = FALSE, na = "NA")
}

# --- fixture matrices --------------------------------------------------------

# 1. dense: plain numeric, no missing values.
n <- 200; p <- 40
Xdense <- matrix(rnorm(n * p), n, p)

# 2. na: sprinkle missing values at varying rates per column.
Xna <- Xdense
set.seed(7)
na_rate <- seq(0, 0.25, length.out = p)
for (j in seq_len(p)) {
  idx <- sample(n, size = max(1L, floor(n * na_rate[j])))
  Xna[idx, j] <- NA_real_
}

# 3. zero-variance: one all-constant column plus one with a single value.
Xzv <- Xdense
Xzv[, 3] <- 2.5
Xzv[, 11] <- 7.0
Xzv[1, 19] <- 0.0
Xzv[-1, 19] <- 0.0

# 4. outliers: heavy tails, to exercise the bicor winsorization.
Xout <- Xdense
set.seed(11)
for (j in seq_len(p)) {
  k <- sample(n, 5)
  Xout[k, j] <- Xout[k, j] + rnorm(5) * 50
}

# 5. tiny: catches edge cases in the C path.
Xtiny <- matrix(c(1, 2, 3, 4, 5,
                  2, 4, 6, 8, 10,
                  5, 3, 8, 1, 9,
                  0, 0, 0, 0, 1), 5, 4, byrow = FALSE)

# 6. wide: many columns, few rows (p > n) to stress dsyrk/slow-path split.
n2 <- 12; p2 <- 25
Xwide <- matrix(rnorm(n2 * p2), n2, p2)

fixtures <- list(
  dense    = Xdense,
  na       = Xna,
  zerovar  = Xzv,
  outliers = Xout,
  tiny     = Xtiny,
  wide     = Xwide
)

for (nm in names(fixtures)) {
  X <- emit(nm, fixtures[[nm]])
  save_ref(nm, "cor",   WGCNA::cor(X, use = "pairwise.complete.obs"))
  save_ref(nm, "bicor", WGCNA::bicor(X, use = "pairwise.complete.obs"))
  # use="all.obs" is only defined for complete input; WGCNA errors otherwise.
  if (!anyNA(X)) save_ref(nm, "cor_all", WGCNA::cor(X, use = "all.obs"))
  save_ref(nm, "bicor_mpo05", WGCNA::bicor(X, use = "pairwise.complete.obs", maxPOutliers = 0.05))
  cat("wrote fixture:", nm, dim(X), "\n")
}

cat("done\n")
