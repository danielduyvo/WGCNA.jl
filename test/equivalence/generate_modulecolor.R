#!/usr/bin/env Rscript
#
# R oracle for the M5 label/color layer:
#   normalizeLabels, labels2colors, moduleNumber, cutreeStatic, cutreeStaticColor.
#
# Usage (from the repository root, AFTER generate_fixtures.R):
#   Rscript test/equivalence/generate_modulecolor.R
#
# All references are single-column CSVs with header "value": numeric results are
# integers, string results are color names. Keeping one shape lets the Julia side
# compare each family with the reader that suits it.

suppressPackageStartupMessages(library(WGCNA))

here <- tryCatch({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grepl("^--file=", a)])
  if (length(f)) normalizePath(dirname(f)) else normalizePath(".")
}, error = function(e) normalizePath("."))

ref.dir <- file.path(here, "ref")

save_vec <- function(name, v) {
  write.csv(data.frame(value = as.character(v), stringsAsFactors = FALSE),
            file.path(ref.dir, paste0(name, ".csv")),
            row.names = FALSE, na = "NA", quote = FALSE)
}

# --- normalizeLabels ---------------------------------------------------------
#
# Cases chosen to pin the tie rule: `ties` has three groups of equal size, where
# R's rank(..., ties.method = "first") orders them by ascending label. If a port
# used a different tie rule the whole numbering shifts.

lab_cases <- list(
  simple   = c(0, 1, 1, 2, 2, 2, 3),          # distinct sizes, easy
  ties     = c(1, 1, 2, 2, 3, 3),             # equal sizes -> ascending label
  ties4    = c(9, 9, 4, 4, 7, 7, 1, 1),       # equal sizes, unsorted input
  zeros    = c(0, 0, 3, 3, 3, 1, 1),          # zero preserved, not ranked
  gaps     = c(5, 5, 5, 2, 2, 9),             # non-contiguous labels
  negative = c(-1, -1, -1, 2, 2, 2, 2),       # negatives are ordinary labels
  single   = c(7, 7, 7, 7),                   # one group
  allzero  = c(0, 0, 0)                       # nothing to rank
)

for (nm in names(lab_cases)) {
  lab <- lab_cases[[nm]]
  save_vec(paste0("normlabels_", nm, "_keep"),
           WGCNA::normalizeLabels(lab, keepZero = TRUE))
  save_vec(paste0("normlabels_", nm, "_nokeep"),
           WGCNA::normalizeLabels(lab, keepZero = FALSE))
}

# --- labels2colors -----------------------------------------------------------

save_vec("colors_simple", WGCNA::labels2colors(c(0, 1, 1, 2, 2, 2, 3)))
save_vec("colors_zeroIsGrey_false",
         WGCNA::labels2colors(c(1, 1, 2, 2, 2), zeroIsGrey = FALSE))
# More labels than the 435-entry palette: exercises the ".1" suffix repetition.
save_vec("colors_overflow", WGCNA::labels2colors(c(1:436)))
# Non-contiguous labels past the palette size.
save_vec("colors_overflow_gap", WGCNA::labels2colors(c(1, 2, 500)))
# Missing labels take naColor.
save_vec("colors_na", WGCNA::labels2colors(c(1, NA, 2, 0)))
save_vec("colors_na_custom", WGCNA::labels2colors(c(1, NA, 2), naColor = "white"))
# Character labels share one code by default.
save_vec("colors_char", WGCNA::labels2colors(c("a", "b", "a", "c", "b")))
# Explicit palette.
save_vec("colors_palette",
         WGCNA::labels2colors(c(1, 2, 3, 0), colorSeq = c("red", "green", "blue")))

# Matrix shape must be preserved.
m <- matrix(c(1, 2, 2, 0, 1, 3), 2, 3)
save_vec("colors_matrix_dim", as.vector(WGCNA::labels2colors(m)))

# --- moduleNumber / cutreeStatic / cutreeStaticColor -------------------------
#
# Reuse the exact dissimilarity the M3 harness already publishes, so R and Julia
# cluster identical input. `cutree(h=...)` requires non-decreasing merge heights,
# which average linkage on this random dissimilarity guarantees.

dm <- as.matrix(read.csv(file.path(ref.dir, "dense_linkage_input.csv"),
                         check.names = FALSE))
hc <- fastcluster::hclust(stats::as.dist(dm), method = "average")
hs <- sort(unique(hc$height))
hcuts <- hs[pmax(1, floor(length(hs) * c(0.5, 0.7, 0.9)))]
mins <- c(1L, 2L, 3L)

for (hi in seq_along(hcuts)) {
  for (ms in mins) {
    tag <- sprintf("modnum_h%d_ms%d", hi, ms)
    save_vec(tag, WGCNA::moduleNumber(hc, cutHeight = hcuts[hi], minSize = ms))
    save_vec(paste0("cutreestatic_", sub("modnum_", "", tag)),
             WGCNA::cutreeStatic(hc, cutHeight = hcuts[hi], minSize = ms))
    save_vec(paste0("cutreecolor_", sub("modnum_", "", tag)),
             WGCNA::cutreeStaticColor(hc, cutHeight = hcuts[hi], minSize = ms))
  }
}

cat("modulecolor oracle: wrote", length(list.files(ref.dir, pattern = "^(normlabels|colors|modnum|cutreestatic|cutreecolor)_")), "files\n")
