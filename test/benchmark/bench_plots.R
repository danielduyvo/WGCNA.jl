# Times of the plotting functions in R, drawing into a PDF. Writes the data for bench_plots.jl to the folder given.
suppressMessages(library(WGCNA)); out <- commandArgs(TRUE)[1]
set.seed(1); X <- matrix(rnorm(50 * 5000), 50); X[, 1:2000] <- X[, 1:2000] + rnorm(50)
write.table(signif(X, 7), file.path(out, "x.txt"), row.names = FALSE, col.names = FALSE)
X <- as.matrix(read.table(file.path(out, "x.txt")))
pdf(file.path(out, "bench.pdf"))
tick <- function(k, e) { f <- substitute(e); env <- parent.frame(); t <- min(sapply(1:3, function(i) system.time(eval(f, env))[[3]])); cat(sprintf("%-40s %8.4f s\n", k, t)) }
h <- fastcluster::hclust(dist(t(X)), "average"); h1 <- fastcluster::hclust(D <- dist(t(X[, 1:1000])), "average"); D <- as.matrix(D)
C <- cbind(labels2colors(rep(1:20, 250)), labels2colors(rep(1:10, 500)), rep(c("red", "white"), 2500)); N <- matrix(rnorm(1e6), 10000)
tick("numbers2colors 10000 x 100", numbers2colors(N))
plot(X[1, 1:500], X[2, 1:500]); tick("labelPoints 500", labelPoints(X[1, 1:500], X[2, 1:500], paste0("gene", 1:500)))
tick("plotDendroAndColors 5000, 3 rows", plotDendroAndColors(h, C, dendroLabels = FALSE))
tick("TOMplot 1000", TOMplot(D, h1, C[1:1000, 1])); invisible(dev.off())
