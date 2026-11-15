#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(WGCNA))
here <- tryCatch({a<-commandArgs(trailingOnly=FALSE); f<-sub("^--file=","",a[grepl("^--file=",a)]); if(length(f)) normalizePath(dirname(f)) else normalizePath(".")}, error=function(e) normalizePath("."))
ref.dir <- file.path(here, "ref")
dir.create(ref.dir, showWarnings=FALSE, recursive=TRUE)
save_mat <- function(name, M) {
  if (is.vector(M)) M <- matrix(M, ncol = 1)
  write.csv(M, file.path(ref.dir, paste0(name, ".csv")), row.names = FALSE, na = "NA")
}
X <- matrix(c(0.1,0.2,0.3,0.4,0.5,0.6,0.7,0.8,0.9,1.0,
              1.1,1.2,1.3,1.4,1.5,1.6,1.7,1.8,1.9,2.0,
              2.1,2.2,2.3,2.4,2.5,2.6,2.7,2.8,2.9,3.0), nrow=10, ncol=3, byrow=FALSE)
b1 <- c(1); b2 <- c(2,3)
d_signed <- branchEigengeneDissim(X, b1, b2, signed=TRUE)
d_unsigned <- branchEigengeneDissim(X, b1, b2, signed=FALSE)
save_mat("be_dissim_signed", matrix(d_signed, ncol=1))
save_mat("be_dissim_unsigned", matrix(d_unsigned, ncol=1))
no <- list(corFnc=cor, corOptions=list(use='p'), networkType="unsigned")
s_dissim <- branchEigengeneSimilarity(X, b1, b2, networkOptions=no, returnDissim=TRUE)
s_sim <- branchEigengeneSimilarity(X, b1, b2, networkOptions=no, returnDissim=FALSE)
save_mat("be_sim_dissim", matrix(s_dissim, ncol=1))
save_mat("be_sim_sim", matrix(s_sim, ncol=1))
no2 <- list(corFnc=cor, corOptions=list(use='p'), networkType="signed")
s2 <- branchEigengeneSimilarity(X, b1, b2, networkOptions=no2, returnDissim=TRUE)
save_mat("be_sim_signed_dissim", matrix(s2, ncol=1))
cat("done\n")