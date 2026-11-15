#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(WGCNA))
here <- tryCatch({a<-commandArgs(trailingOnly=FALSE); f<-sub("^--file=","",a[grepl("^--file=",a)]); if(length(f)) normalizePath(dirname(f)) else normalizePath(".")}, error=function(e) normalizePath("."))
ref.dir <- file.path(here, "ref")
dir.create(ref.dir, showWarnings=FALSE, recursive=TRUE)
save_mat <- function(name, M) {
  if (is.vector(M)) M <- matrix(M, ncol=1)
  write.csv(M, file.path(ref.dir, paste0(name,".csv")), row.names=FALSE, na="NA")
}
save_vec <- function(name, v) write.csv(data.frame(value=as.character(v), stringsAsFactors=FALSE), file.path(ref.dir, paste0(name,".csv")), row.names=FALSE, quote=FALSE)

X <- matrix(c(1,2,3,4,5,
              2,3,4,5,6,
              5,5,5,5,5,
              3,4,5,6,7), nrow=5, byrow=TRUE)
# samples x genes: 5 samples, 4 genes
X <- matrix(c(1,2,5,3,
              2,3,5,4,
              3,4,5,5,
              4,5,5,6,
              5,6,5,7), nrow=5, byrow=TRUE)
colors <- c("grey","blue","blue","turquoise")

ME <- moduleEigengenes(X, colors)
MErg <- removeGreyME(ME$eigengenes)
MEord <- orderMEs(ME)

# base
save_mat("me2_base_eigengenes", ME$eigengenes)
save_mat("me2_base_averageExpr", ME$averageExpr)
save_mat("me2_base_varExplained", ME$varExplained)
save_vec("me2_base_levels", sub("^ME", "", colnames(ME$eigengenes)))
# removeGrey on eigengenes
save_mat("me2_rg_eigengenes", MErg)
save_vec("me2_rg_levels", sub("^ME", "", colnames(MErg)))
colnames(MEord$averageExpr) <- colnames(MEord$eigengenes)
colnames(MEord$varExplained) <- colnames(MEord$eigengenes)
# orderMEs
save_mat("me2_ord_eigengenes", MEord$eigengenes)
save_mat("me2_ord_averageExpr", MEord$averageExpr)
save_mat("me2_ord_varExplained", MEord$varExplained)
save_vec("me2_ord_levels", sub("^ME", "", colnames(MEord$eigengenes)))
# store levels as colnames if levels not present
cat("done\n")
EOF
cd /Users/lab/Github/open_container/WGCNA.jl.20260924 && Rscript WGCNA.jl/test/equivalence/generate_removegrey_orderme.R 2>&1 | tail