# Times of mutualInfoAdjacency in R. Writes the data for bench_mutualinfo.jl to the folder given first; the second is the R library
# with infotheo, minet and entropy.
a <- commandArgs(TRUE); .libPaths(c(a[2], .libPaths())); suppressMessages(library(WGCNA))
set.seed(1); X <- matrix(rnorm(100 * 1000), 100); X[, 1:400] <- X[, 1:400] + rnorm(100)
write.table(signif(X, 7), file.path(a[1], "mi.txt"), row.names = FALSE, col.names = FALSE); X <- as.matrix(read.table(file.path(a[1], "mi.txt")))
for (p in c(200, 1000)) cat(sprintf("mutualInfoAdjacency 100 x %-5d %8.3f s\n", p, min(sapply(seq_len(if (p > 200) 1 else 3), function(i) system.time(mutualInfoAdjacency(X[, 1:p]))[[3]]))))
