#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(WGCNA))
here <- tryCatch({a<-commandArgs(trailingOnly=FALSE); f<-sub("^--file=","",a[grepl("^--file=",a)]); if(length(f)) normalizePath(dirname(f)) else normalizePath(".")}, error=function(e) normalizePath("."))
ref.dir <- file.path(here, "ref")
dir.create(ref.dir, showWarnings=FALSE, recursive=TRUE)
save_mat <- function(name, M) {
  if (is.vector(M)) M <- matrix(M, ncol=1)
  write.csv(M, file.path(ref.dir, paste0(name,".csv")), row.names=FALSE, na="NA")
}

labels1 <- c(1,1,2,2,3,3,4,4)
labels2 <- c(1,2,2,2,3,4,4,4)

ot <- overlapTable(labels1, labels2)
save_mat("ml_countTable", ot$countTable)
save_mat("ml_pTable", ot$pTable)
save_mat("ml_expected", ot$expected)
save_mat("ml_fraction", ot$fraction)

src <- matrix(labels1, ncol=1)
ml <- matchLabels(src, labels2)
save_mat("ml_matchLabels", ml)

cat("done\n")
EOF
cd /Users/lab/Github/open_container/WGCNA.jl.20260924 && Rscript WGCNA.jl/test/equivalence/generate_matchlabels.R 2>&1 | tail