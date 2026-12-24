#!/usr/bin/env Rscript
# empiricalBayesLM and the bicovariance weights behind its automatic weighting.
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "refio.R"))
set.seed(41)
n <- 30; p <- 25
batch <- rep(0:1, length.out = n); age <- rnorm(n, 5, 2); z <- rnorm(n)
D <- 8 + outer(batch, rnorm(p, 1, 0.8)) + outer(age, rnorm(p, 0.3, 0.2)) + outer(z, rnorm(p, 0.5, 0.3)) +
  matrix(rnorm(n * p), n, p) %*% diag(runif(p, 0.5, 2))
D[3, 4] <- 60; D[17, 9] <- -40
DN <- D; DN[sample(n * p, 20)] <- NA
DC <- D; DC[, 6] <- 4; DC[, 12] <- NA
W <- matrix(1 + runif(n * p), n, p); WS <- matrix(runif(n * p, 0.1, 1), n, p)
R1 <- cbind(batch, age)
for (o in c("D", "DN", "DC", "W", "WS", "R1", "batch", "z")) put("input", o, get(o))
eb <- function(case, d, rem, ..., skip = character(0)) {
  r <- quiet(empiricalBayesLM(d, rem, ...))
  for (f in setdiff(names(r), c("initialWeights", skip))) if (!is.null(r[[f]])) put(case, f, r[[f]])
}
eb("basic", D, R1)
eb("one", D, batch)
eb("retained", D, R1, retainedCovariates = z)
eb("bicov", D, R1, automaticWeights = "bicov")
eb("bicovout", D, R1, automaticWeights = "bicov", aw.maxPOutliers = 0.02)
eb("weights", D, R1, weights = W)
eb("empirical", D, R1, weights = WS, weightType = "empirical")
eb("robust", D, R1, robustPriors = TRUE)
eb("fitto", D, R1, retainedCovariates = z, fitToSamples = 1:18)
eb("means", D, R1, scaleMeanToSamples = 1:10, scaleMeanOfSamples = 5:20)
eb("missing", DN, R1, retainedCovariates = z)
eb("missingbicov", DN, R1, automaticWeights = "bicov")
# R's `beta.all[varYZero] = 0` corrupts coefficients when a column is constant.
eb("constant", DC, R1, skip = c("coefficients", "coefficients.scaled", "coefficients.OLS", "coefficients.OLS.scaled"))
eb("olsonly", D, R1, getEBadjustedData = FALSE)
BZ <- D; BZ[, 2] <- c(rep(1, 25), 2:6); put("input", "BZ", BZ)            # zero MAD
bw <- function(tag, x, ...) put(paste0("bw.", tag), "out", quiet(bicovWeights(x, ...)))
bw("plain", D); bw("mpo", D, maxPOutliers = 0.05); bw("mpolow", D, maxPOutliers = 0.02, outlierReferenceWeight = 0.1)
bw("missing", DN, defaultWeight = 0.5); bw("zeromad", BZ); bw("nofallback", BZ, pearsonFallback = FALSE)
finish("eblm")
