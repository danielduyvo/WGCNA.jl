#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(WGCNA))

here <- tryCatch({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grepl("^--file=", a)])
  if (length(f)) normalizePath(dirname(f)) else normalizePath(".")
}, error = function(e) normalizePath("."))
ref.dir <- file.path(here, "ref")
dir.create(ref.dir, showWarnings = FALSE, recursive = TRUE)

save_mat <- function(name, M) {
  if (is.vector(M)) M <- matrix(M, ncol = 1)
  write.csv(M, file.path(ref.dir, paste0(name, ".csv")), row.names = FALSE, na = "NA")
}

X1 <- matrix(c(1,2,3,4,5,6,
                2,1,4,3,6,5,
                3,4,1,2,5,6,
                4,3,2,1,6,5), nrow = 4, byrow = TRUE)
X2 <- matrix(c(5,6,1,2,3,4,
                6,5,2,1,4,3,
                1,2,5,6,3,4,
                2,1,6,5,4,3), nrow = 4, byrow = TRUE)

save_mat("md_pmean", pmean(X1, X2))
save_mat("md_pmean_w", pmean(X1, X2, weights = c(2, 1)))
save_mat("md_pquantile", pquantile(0.3, X1, X2))
save_mat("md_pmedian", pmedian(X1, X2))

mm <- minWhichMin(X1, byRow = TRUE)
save_mat("md_minwhich_row_min", mm$min)
save_mat("md_minwhich_row_which", mm$which)

mm2 <- minWhichMin(X1, byRow = FALSE)
save_mat("md_minwhich_col_min", mm2$min)
save_mat("md_minwhich_col_which", mm2$which)

cat("multidata oracle: done\n")
EOF
echo written