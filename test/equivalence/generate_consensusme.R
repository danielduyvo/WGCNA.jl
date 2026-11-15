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
save_vec <- function(name, v) write.csv(data.frame(value = as.character(v), stringsAsFactors = FALSE),
  file.path(ref.dir, paste0(name, ".csv")), row.names = FALSE, quote = FALSE)

make_ME <- function(X, colors) {
  ME <- moduleEigengenes(expr = X, colors = colors)
  names(ME)[names(ME) == "eigengenes"] <- "data"
  ME
}

# Single set
X <- as.matrix(read.csv(file.path(here, "data", "tiny.csv")))
colors <- c("grey", "blue", "blue", "turquoise")
MEs1 <- list(make_ME(X, colors))

D1 <- consensusMEDissimilarity(MEs1, useAbs = FALSE, method = "consensus")
save_mat("cs_single_diss", D1)
MEo1 <- consensusOrderMEs(MEs1, useAbs = FALSE, greyLast = TRUE)
save_mat("cs_single_ord_eigengenes", MEo1[[1]]$data)
save_vec("cs_single_ord_levels", sub("^ME", "", colnames(MEo1[[1]]$data)))

# Two sets
X1 <- X
X2 <- X * 2
MEs2 <- list(make_ME(X1, colors), make_ME(X2, colors))
Dc <- consensusMEDissimilarity(MEs2, useAbs = FALSE, method = "consensus")
Dm <- consensusMEDissimilarity(MEs2, useAbs = FALSE, method = "majority")
Da <- consensusMEDissimilarity(MEs2, useAbs = TRUE, method = "consensus")
save_mat("cs_multi_diss_consensus", Dc)
save_mat("cs_multi_diss_majority", Dm)
save_mat("cs_multi_diss_abs", Da)
MEo2 <- consensusOrderMEs(MEs2, useAbs = FALSE, greyLast = TRUE)
save_mat("cs_multi_ord_eigengenes", MEo2[[1]]$data)
save_vec("cs_multi_ord_levels", sub("^ME", "", colnames(MEo2[[1]]$data)))

cat("done\n")