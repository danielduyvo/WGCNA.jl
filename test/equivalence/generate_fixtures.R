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

# 7. ties: values on a coarse grid, so pairwise distances collide often. The
# hclust references below are generated off a tie-rich dissimilarity for this
# fixture, which is the only way to pin down fastcluster's tie-breaking; the
# runif stream used for every other fixture is tie-free by construction.
Xties <- matrix(rep(c(0, 0, 1, 1, 1, 2, 2, 3, 4, 5, 6, 7), length.out = 40 * 12),
                40, 12)

fixtures <- list(
  dense    = Xdense,
  na       = Xna,
  zerovar  = Xzv,
  outliers = Xout,
  tiny     = Xtiny,
  wide     = Xwide,
  ties     = Xties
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

# --- adjacency and TOM -------------------------------------------------------
#
# adjacency() defaults to corOptions = list(use = 'p') (pairwise.complete.obs),
# so the same fixture matrices are reused. Each adjacency type is emitted for
# the power values WGCNA actually uses, then TOM is computed from the unsigned
# and signed-hybrid networks (the two used in practice) across all TOM types
# and both denominators.

adj_variants <- list(
  list(key = "adj_unsigned",  type = "unsigned",      power = 6),
  list(key = "adj_signed",    type = "signed",        power = 6),
  list(key = "adj_hybrid",    type = "signed hybrid", power = 6),
  list(key = "adj_unsigned1", type = "unsigned",      power = 1),
  list(key = "adj_bicor",     type = "unsigned",      power = 6, corFnc = "bicor")
)

tom_variants <- list(
  list(key = "tom_unsigned",       TOMType = "unsigned",         TOMDenom = "min"),
  list(key = "tom_unsigned_mean",  TOMType = "unsigned",         TOMDenom = "mean"),
  list(key = "tom_signed",         TOMType = "signed",           TOMDenom = "min"),
  list(key = "tom_signed_mean",    TOMType = "signed",           TOMDenom = "mean"),
  list(key = "tom_nowick",         TOMType = "signed Nowick",    TOMDenom = "min"),
  list(key = "tom_unsigned2",      TOMType = "unsigned 2",       TOMDenom = "min"),
  list(key = "tom_signed2",        TOMType = "signed 2",         TOMDenom = "min"),
  list(key = "tom_nowick2",        TOMType = "signed Nowick 2",  TOMDenom = "min")
)

for (nm in names(fixtures)) {
  X <- fixtures[[nm]]
  for (v in adj_variants) {
    corF <- if (is.null(v$corFnc)) "cor" else v$corFnc
    A <- suppressWarnings(WGCNA::adjacency(X, type = v$type, power = v$power, corFnc = corF))
    save_ref(nm, v$key, A)
  }
  # Distance adjacency: R's dist() propagates NA, so only compare on complete data.
  if (!anyNA(X)) {
    save_ref(nm, "adj_distance",
             suppressWarnings(WGCNA::adjacency(X, type = "distance")))
  }
  # TOM inputs: unsigned network (non-negative) and signed-hybrid network.
  base_u <- suppressWarnings(WGCNA::adjacency(X, type = "unsigned", power = 6))
  base_h <- suppressWarnings(WGCNA::adjacency(X, type = "signed hybrid", power = 6))
  for (v in tom_variants) {
    # signed-hybrid inputs are non-negative, valid for every TOM type.
    save_ref(nm, v$key, suppressWarnings(
      WGCNA::TOMsimilarity(base_h, TOMType = v$TOMType, TOMDenom = v$TOMDenom, verbose = 0)))
  }
  # Signed TOM on a keep-sign adjacency exercises the negative branch.
  # checkAdjMat only admits negative entries when TOMTypeC == 2 ("signed"),
  # so this is the one type that can receive a keep-sign network.
  keep_sign <- base_h * 2 - 1
  save_ref(nm, "ks_tom_signed", suppressWarnings(
    WGCNA::TOMsimilarity(keep_sign, TOMType = "signed", TOMDenom = "min", verbose = 0)))
  # Suppression options.
  save_ref(nm, "tom_suppress", suppressWarnings(
    WGCNA::TOMsimilarity(base_h, TOMType = "signed", TOMDenom = "min",
                         suppressTOMForZeroAdjacencies = TRUE, verbose = 0)))
  save_ref(nm, "tom_suppressneg", suppressWarnings(
    WGCNA::TOMsimilarity(base_h, TOMType = "signed Nowick", TOMDenom = "min",
                         suppressNegativeTOM = TRUE, verbose = 0)))

  # ---- M3: dist / hclust / cutree ---------------------------------------
  # A small clusterable subset keeps the dendrogram references readable while
  # still exercising all eight linkage methods.
  sub <- if (ncol(X) >= 12) X[, 1:12] else X
  # NOTE: the stats::dist() in this R installation is patched to use
  # N <- nrow(x) (canonical R uses ncol), so it treats ROWS as the objects.
  # Passing t(sub) therefore yields the canonical column-wise distances that
  # WGCNA and this Julia port implement.
  dist_cols <- function(m) stats::dist(t(sub), method = m)
  for (metric in c("euclidean", "manhattan", "binary", "maximum", "canberra")) {
    # R's binary distance is only meaningful on 0/1-ish data, so feed it a
    # binarized copy; every other metric sees the raw subset.
    if (!anyNA(sub)) {
      arg <- if (metric == "binary") t(sub) != 0 else t(sub)
      save_ref(nm, paste0("dist_", metric), as.matrix(stats::dist(arg, method = metric)))
    }
  }

  # The linkage input is a strict-monotone random dissimilarity, perturbed off
  # ties, so fastcluster's tie-breaking is not exercised: merge order and the
  # dendrogram order must then match exactly. The `ties` fixture is the
  # exception -- it clusters 1-D distances on a coarse integer grid, which is a
  # true metric carrying many exact ties, so the tie-breaking is what is under
  # test there.
  set.seed(20240607)
  np <- ncol(sub)
  dd <- if (nm == "ties") {
    xs <- rep(0:4, length.out = np)
    abs(outer(xs, xs, "-"))
  } else {
    raw <- matrix(runif(np * np) * 100, np, np)
    dm0 <- abs(raw + t(raw)) + diag(np) * 0.5
    dm0 <- (dm0 + t(dm0)) / 2
    diag(dm0) <- 0
    dm0
  }
  dm <- as.matrix(dd)
  storage.mode(dm) <- "double"
  # Julia cannot reproduce R's runif stream, so publish the exact clustering
  # input and let the Julia side cluster these same dissimilarities.
  save_ref(nm, "linkage_input", dm)
  dd <- stats::as.dist(dm)
  for (mth in c("single", "complete", "average", "mcquitty",
                "ward.D", "centroid", "median", "ward.D2")) {
    hc <- fastcluster::hclust(dd, method = mth)
    save_ref(nm, paste0("hclust_", mth, "_merge"), hc$merge)
    save_ref(nm, paste0("hclust_", mth, "_height"), hc$height)
    save_ref(nm, paste0("hclust_", mth, "_order"), hc$order)
    for (kk in c(2L, 3L, 4L, 6L)) {
      if (kk <= np) save_ref(nm, paste0("hclust_", mth, "_cut_k", kk), cutree(hc, k = kk))
    }
    # Height cut: only valid when the merge heights are non-decreasing, which
    # R's cutree requires (centroid/median/ward can invert on non-Euclidean input).
    hs <- sort(unique(hc$height))
    if (length(hs) >= 3 && !is.unsorted(hc$height)) {
      hcut <- (hs[2] + hs[3]) / 2
      save_ref(nm, paste0("hclust_", mth, "_cut_h"), cutree(hc, h = hcut))
    }
  }

  # hclust on a real metric dissimilarity, the shape WGCNA's helpers use.
  if (!anyNA(sub)) {
    de <- dist_cols("euclidean")
    hce <- fastcluster::hclust(de, method = "average")
    save_ref(nm, "hclust_euclid_average_height", hce$height)
    save_ref(nm, "hclust_euclid_average_order", hce$order)
    save_ref(nm, "hclust_euclid_average_cut_k3", cutree(hce, k = 3L))
  }
}

cat("done\n")
