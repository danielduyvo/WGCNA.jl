#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(WGCNA))
here <- tryCatch({a<-commandArgs(trailingOnly=FALSE); f<-sub("^--file=","",a[grepl("^--file=",a)]); if(length(f)) normalizePath(dirname(f)) else normalizePath(".")}, error=function(e) normalizePath("."))
ref.dir <- file.path(here, "ref")
dir.create(ref.dir, showWarnings=FALSE, recursive=TRUE)
save_mat <- function(name, M) {
  if (is.vector(M)) M <- matrix(M, ncol = 1)
  write.csv(M, file.path(ref.dir, paste0(name, ".csv")), row.names = FALSE, na = "NA")
}
set.seed(42)
X <- matrix(rnorm(30), nrow=10, ncol=3)
Y <- matrix(rnorm(20), nrow=10, ncol=2)
# add some NAs
X[2,1] <- NA; Y[3,2] <- NA
write.csv(X, file.path(here, "data", "cap_X.csv"), row.names=FALSE)
write.csv(Y, file.path(here, "data", "cap_Y.csv"), row.names=FALSE)
# single
r1 <- corAndPvalue(X)
save_mat("cap_single_cor", r1$cor)
save_mat("cap_single_p", r1$p)
save_mat("cap_single_Z", r1$Z)
save_mat("cap_single_t", r1$t)
save_mat("cap_single_nObs", r1$nObs)
# cross
r2 <- corAndPvalue(X, Y)
save_mat("cap_cross_cor", r2$cor)
save_mat("cap_cross_p", r2$p)
save_mat("cap_cross_Z", r2$Z)
save_mat("cap_cross_t", r2$t)
save_mat("cap_cross_nObs", r2$nObs)
# bicor single
b1 <- bicorAndPvalue(X)
save_mat("cap_bicor_single_cor", b1$bicor)
save_mat("cap_bicor_single_p", b1$p)
# bicor cross
b2 <- bicorAndPvalue(X, Y)
save_mat("cap_bicor_cross_cor", b2$bicor)
save_mat("cap_bicor_cross_p", b2$p)
# alternative greater
r3 <- corAndPvalue(X, alternative="greater")
save_mat("cap_alt_greater_p", r3$p)
cat("done\n")