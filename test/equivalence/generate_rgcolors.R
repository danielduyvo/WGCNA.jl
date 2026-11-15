#!/usr/bin/env Rscript
source("/Users/lab/Github/open_container/WGCNA.jl.20260924/WGCNA_R/R/smaFunctions.R")
here <- tryCatch({a<-commandArgs(trailingOnly=FALSE); f<-sub("^--file=","",a[grepl("^--file=",a)]); if(length(f)) normalizePath(dirname(f)) else normalizePath(".")}, error=function(e) normalizePath("."))
ref.dir <- file.path(here, "ref")
dir.create(ref.dir, showWarnings=FALSE, recursive=TRUE)
save_vec <- function(name, v) write.csv(data.frame(value=as.character(v), stringsAsFactors=FALSE), file.path(ref.dir, paste0(name,".csv")), row.names=FALSE, quote=FALSE)
for (n in c(4, 10, 50)) save_vec(paste0("rgcolors_", n), rgcolors.func(n))
cat("done\n")
EOF
cd /Users/lab/Github/open_container/WGCNA.jl.20260924 && Rscript WGCNA.jl/test/equivalence/generate_rgcolors.R 2>&1 | tail