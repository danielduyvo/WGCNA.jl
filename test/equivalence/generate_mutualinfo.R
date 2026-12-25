#!/usr/bin/env Rscript
# Mutual information networks. Needs infotheo, minet and entropy, here in R_library next to the repository
# (or in the folder named by WGCNA_R_LIBRARY), so that the R library of the user stays as it is.
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
.libPaths(c(Sys.getenv("WGCNA_R_LIBRARY", file.path(here, "..", "..", "..", "R_library")), .libPaths()))
source(file.path(here, "refio.R"))
inp <- function(k, x) { put("in", k, x); invisible(x) }
run <- function(k, ...) { r <- quiet(mutualInfoAdjacency(...)); for (f in names(r)) put("mi", paste(k, f), r[[f]]) }
methods <- c("MM", "ML", "shrink", "SG")

set.seed(8); n <- 60; b <- rnorm(n)
X <- cbind(b, b + rnorm(n), b^2 + 0.3 * rnorm(n), rnorm(n), rexp(n), -b, round(2 * b), 5, c(9, rep(0, n - 1)))
# Values on the edges of bins: columns whose bins depend on compiled C rounding once in min + b * width.
plain <- function(z, k) { w <- (max(z) - min(z)) / k; sapply(z, function(v) { b <- 0; while (!(min(z) + b * w <= v && v < min(z) + (b + 1) * w)) b <- b + 1; min(b, k - 1) + 1 }) }
tie <- matrix(sample(0:30, 40 * 2000, TRUE) / 10 + 0.1, 40)
tie <- tie[, c(1:3, head(which(colSums(sapply(1:2000, function(i) plain(tie[, i], 9)) != as.matrix(infotheo::discretize(as.data.frame(tie), "equalwidth", 9))) > 0), 12))]
stopifnot(ncol(tie) > 3)
edge <- cbind(c(-0.09, 0.14, 0.02500000000000001, 0.1, 0.1, 0.02), c(1:6))     # the third value is just below an edge
inp("edge", edge); inp("X", X); inp("tie", tie); inp("small", X[1:5, 1:4]); inp("shift", 1e6 + X[, 1:4] * 1e-3)
for (m in methods) { run(paste("X", m), X, TRUE, m); run(paste("small", m), X[1:5, 1:4], TRUE, m) }
for (k in c(2, 5.9, 30, 200)) for (m in methods) run(paste("X", k, m), X, TRUE, m, k)
for (k in 3:9) run(paste("tie", k), tie, TRUE, "ML", k)
run("edge", edge, TRUE, "ML", 6); run("shift", 1e6 + X[, 1:4] * 1e-3); run("other", X, TRUE, "none")

# Whole numbers, with missing values. infotheo turns missing values into a bin of their own; that is put right here.
Xn <- X; Xn[cbind(sample(n, 40, TRUE), sample(9, 40, TRUE))] <- NA; Xn[1:30, 4] <- NA; Xn[31:n, 5] <- NA; inp("Xn", Xn)
bins <- infotheo::discretize(as.data.frame(Xn), "equalwidth", 7); bins[is.na(Xn)] <- NA
Z <- cbind(sample(3, n, TRUE), sample(-2:2, n, TRUE), 1:n, rep(1:2, n / 2), rep(1:6, each = n / 6), 1, NA, rep(c(NA, 1:3), n / 4), c(4, rep(NA, n - 1)))
Z <- cbind(Z, Z[, 1] * 10 + (runif(n) < 0.1)); inp("Z", Z)
for (m in methods) { run(paste("Xn", m), bins, FALSE, m); run(paste("Z", m), Z, FALSE, m) }

r <- inp("r", matrix(c(1, -1, 0, 0.5, -0.5, 0.999, 1.01, NA, 1e-9), 3)); for (m in c(4, 50, 1000)) put("af", as.character(m), quiet(AFcorMI(r, m)))
finish("mutualinfo")
