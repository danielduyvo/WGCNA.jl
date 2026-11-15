#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(WGCNA))
here <- tryCatch({a<-commandArgs(trailingOnly=FALSE); f<-sub("^--file=","",a[grepl("^--file=",a)]); if(length(f)) normalizePath(dirname(f)) else normalizePath(".")}, error=function(e) normalizePath("."))
ref.dir <- file.path(here, "ref")
dir.create(ref.dir, showWarnings=FALSE, recursive=TRUE)
save_mat <- function(name, M) {
  if (is.vector(M)) M <- matrix(M, ncol=1)
  write.csv(M, file.path(ref.dir, paste0(name,".csv")), row.names=FALSE, na="NA")
}

set.seed(42)
mat <- matrix(runif(6*6, -1, 1), 6, 6)
mat <- (mat + t(mat))/2
diag(mat) <- 1
save_mat("m8_input_mat", mat)
matrixToNetwork_fixed <- function(mat, symmetrizeMethod="average", signed=TRUE, min=NULL, max=NULL, power=12, diagEntry=1) {
  sm <- match.arg(symmetrizeMethod, c("average","min","max"))
  mat <- as.matrix(mat)
  if (!signed) mat <- abs(mat)
  if (sm == "average") mat <- (mat + t(mat))/2
  else if (sm == "min") mat <- pmin(mat, t(mat), na.rm=TRUE)
  else mat <- pmax(mat, t(mat), na.rm=TRUE)
  if (is.null(min)) min <- min(mat, na.rm=TRUE) else mat[mat < min] <- min
  if (is.null(max)) max <- max(mat, na.rm=TRUE) else mat[mat > max] <- max
  adj <- ((mat - min)/(max - min))^power
  diag(adj) <- diagEntry
  adj
}
mn <- matrixToNetwork_fixed(mat, symmetrizeMethod="average", signed=TRUE, power=2, diagEntry=1)
save_mat("m8_matrixToNetwork", mn)

sim <- matrix(runif(6*6, -1,1), 6, 6); sim <- (sim+t(sim))/2; diag(sim) <- 1
save_mat("m8_input_sim", sim)
af <- adjacency.fromSimilarity(sim, type="unsigned", power=6)
save_mat("m8_adjacencyFromSimilarity", af)

checkSimilarity(sim)

datExpr <- matrix(rnorm(20*8), 20, 8)
save_mat("m8_input_datExpr", datExpr)
sc <- softConnectivity(datExpr, type="unsigned", power=6, blockSize=100)
save_mat("m8_softConnectivity", sc)

adj_s <- adjacency.fromSimilarity(sim, type="unsigned", power=6)
scs <- colSums(adj_s) - 1
save_mat("m8_softConnectivityFromSimilarity", scs)

colors <- c(rep("turquoise",3), rep("blue",3), "grey", "turquoise")
adj <- adjacency(datExpr[,1:7], type="unsigned", power=6)
ic <- intramodularConnectivity(adj, colors[1:7])
save_mat("m8_intramodularConnectivity_kTotal", ic$kTotal)
save_mat("m8_intramodularConnectivity_kWithin", ic$kWithin)
save_mat("m8_intramodularConnectivity_kOut", ic$kOut)
save_mat("m8_intramodularConnectivity_kDiff", ic$kDiff)

ice <- intramodularConnectivity.fromExpr(datExpr[,1:7], colors[1:7], networkType="unsigned", power=6)
save_mat("m8_icFromExpr_kTotal", ice$kTotal)
save_mat("m8_icFromExpr_kWithin", ice$kWithin)

datME <- moduleEigengenes(datExpr, colors)$eigengenes
sk <- signedKME(datExpr, datME)
save_mat("m8_signedKME", as.matrix(sk))

set.seed(1)
datExpr2 <- matrix(rnorm(30*15), 30, 15)
save_mat("m8_input_datExpr2", datExpr2)
ps <- pickSoftThreshold(datExpr2, powerVector=c(1,2,3,4,5,6), networkType="unsigned", verbose=0)
save_mat("m8_pickSoftThreshold_fit", ps$fitIndices)

set.seed(144)
datExpr3 <- matrix(rnorm(30*15), 30, 15)
save_mat("m8_input_datExpr3", datExpr3)
ph <- pickHardThreshold(datExpr3, cutVector=seq(0.3,0.7,by=0.1))
save_mat("m8_pickHardThreshold_fit", ph$fitIndices)
save_mat("m8_pickHardThreshold_cutEstimate", ph$cutEstimate)

cat("done\n")
