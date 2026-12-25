# modulePreservation on 4000 genes, 60 samples, 20 modules. Time per permutation is the difference between two runs.
suppressWarnings(suppressPackageStartupMessages(library(WGCNA)))
sim <- function(seed, n, p, k) { set.seed(seed); m <- rep(0:k, length.out = p); E <- matrix(rnorm(n * (k + 1)), n); X <- round(E[, m + 1] * rep(ifelse(m > 0, .5 + m / (2 * k), 0), each = n) + matrix(rnorm(n * p), n), 3); colnames(X) <- paste0("g", 1:p); X }
p <- 4000; k <- 20; md <- multiData(A = sim(1, 60, p, k), B = sim(2, 60, p, k)); m <- rep(0:k, length.out = p)
f <- function(np) system.time(capture.output(r <<- modulePreservation(md, list(A = m, B = m), nPermutations = np, savePermutedStatistics = FALSE, verbose = 0)))[3]
t2 <- f(2); t8 <- f(8); cat(sprintf("R: 2 permutations %.2f s, 8 permutations %.2f s, so %.2f s each and %.0f s for 100; Zsummary[1:4] %s\n", t2, t8, (t8 - t2) / 6, t2 + 98 * (t8 - t2) / 6, paste(sprintf("%.6f", r$preservation$Z[[1]][[2]]$Zsummary.pres[1:4]), collapse = " ")))
print(gc()[, 6])
