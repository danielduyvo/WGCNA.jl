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

# Case matrices (samples x genes), hardcoded so Julia uses identical input.
X1 <- matrix(c(1,2,3,4,5,6,
                2,1,4,3,6,5,
                3,4,1,2,5,6,
                4,3,2,1,6,5,
                5,6,3,4,1,2,
                6,5,4,3,2,1), nrow = 6, byrow = TRUE)
colors1 <- c(1,1,1,2,2,2)

cases <- list()

add_case <- function(tag, X, colors, ...) {
  args <- list(...)
  res <- do.call(moduleEigengenes, c(list(expr = X, colors = colors), args))
  save_mat(paste0("me_", tag, "_eigengenes"), res$eigengenes)
  save_mat(paste0("me_", tag, "_averageExpr"), res$averageExpr)
  save_mat(paste0("me_", tag, "_varExplained"), res$varExplained)
  # metadata as single-row-ish csv via save_mat on a 1x? ; store validMEs as column vector
  save_mat(paste0("me_", tag, "_validMEs"), matrix(res$validMEs, ncol = 1))
  save_mat(paste0("me_", tag, "_isPC"), matrix(res$isPC, ncol = 1))
  save_mat(paste0("me_", tag, "_isHub"), matrix(res$isHub, ncol = 1))
  save_mat(paste0("me_", tag, "_validAEs"), matrix(res$validAEs, ncol = 1))
  cat(sprintf("wrote case %s (modules=%d)\n", tag, ncol(res$eigengenes)))
}

add_case("basic", X1, colors1)
add_case("align_empty", X1, colors1, align = "")
add_case("scale_false", X1, colors1, scale = FALSE)
add_case("nPC2", X1, colors1, nPC = 2)
add_case("nPC12", X1, colors1, nPC = 12)

# single-gene module
X2 <- matrix(c(1.0,2.0,3.0,4.0,5.0,
               2.0,3.0,4.0,5.0,6.0), nrow = 5, byrow = FALSE)
# samples x genes: make 5 samples, 2 genes where gene2 alone module
X2 <- matrix(c(1.0, 2.0,
                2.0, 3.0,
                3.0, 4.0,
                4.0, 5.0,
                5.0, 6.0), nrow = 5, byrow = TRUE)
colors2 <- c(1, 2)
add_case("single_gene", X2, colors2)

# constant gene in module 2 -> subHubs fallback
X3 <- matrix(c(1.0, 2.0, 5.0,
               2.0, 4.0, 5.0,
               3.0, 5.0, 5.0,
               4.0, 8.0, 5.0,
               5.0, 9.0, 5.0), nrow = 5, byrow = TRUE)
colors3 <- c(1, 2, 2)
add_case("constant_subhubs", X3, colors3, subHubs = TRUE)

# constant gene, no subHubs, trapErrors
add_case("constant_trap", X3, colors3, subHubs = FALSE, trapErrors = TRUE)

# returnValidOnly
add_case("return_valid_only", X3, colors3, subHubs = FALSE, trapErrors = TRUE, returnValidOnly = TRUE)

# excludeGrey present
X4 <- matrix(c(1.0,2.0,3.0,4.0,
               2.0,1.0,4.0,3.0,
               3.0,4.0,1.0,2.0,
               4.0,3.0,2.0,1.0), nrow = 4, byrow = TRUE)
colors4 <- c(0, 0, 1, 1)
add_case("exclude_grey", X4, colors4, excludeGrey = TRUE)

cat("done\n")
EOF
echo written