#!/usr/bin/env Rscript
# goodGenes / goodSamples families, one set and several, with and without weights.
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "refio.R"))
err <- function(e) tryCatch({ r <- NULL; capture.output(r <- suppressWarnings(e)); r }, error = function(x) NULL)
set.seed(23)
n <- 10; p <- 14
mk <- function(frac) {
  x <- matrix(rnorm(n * p), n, p); x[sample(n * p, frac * n * p)] <- NA
  x[1:5, 1] <- NA; x[1:4, 2] <- NA; x[1:6, 3] <- NA         # exactly half, just under, just over half missing
  x[, 4] <- 2; x[, 5] <- 2 + c(1e-13, rep(0, n - 1)); x[, 6] <- NA
  x
}
X <- list(a = mk(0), b = mk(0.15), c = mk(0.3))
wts <- lapply(X, function(x) { w <- matrix(rbeta(n * p, 0.6, 1) * 5, n, p); w[1:3, 7] <- 0; w[, 8] <- 0; w })
wts$b[4, 9] <- NA; wts$c[2, 1] <- NA                          # c: a missing weight in the first gene
wts$a[1:5, 10] <- c(0.1, 0.0999, 0.1001, 0.05, 0.1); wts$a[6:n, 10] <- 1   # on the relative-weight cutoff
us <- rep(c(TRUE, TRUE, TRUE, TRUE, FALSE), 2); ug <- rep(c(TRUE, TRUE, FALSE, TRUE, TRUE, TRUE, TRUE), 2)
out <- function(k, f, r) put(k, f, if (is.null(r)) "error" else as.numeric(unlist(r)))
for (k in names(X)) {
  x <- X[[k]]; w <- wts[[k]]
  put(k, "x", x); put(k, "w", w)
  for (ww in 0:1) for (mf in c(0.5, 0.3)) for (mn in c(2, 4, 7)) {
    W <- if (ww) w else NULL; t <- paste(ww, mf, mn, sep = "/")
    out(k, paste0("gg/", t), err(goodGenes(x, W, minFraction = mf, minNSamples = mn, minNGenes = 2)))
    out(k, paste0("ggu/", t), err(goodGenes(x, W, us, ug, minFraction = mf, minNSamples = mn, minNGenes = 2)))
    out(k, paste0("gs/", t), err(goodSamples(x, W, minFraction = mf, minNSamples = 2, minNGenes = mn)))
    out(k, paste0("gsu/", t), err(goodSamples(x, W, us, ug, minFraction = mf, minNSamples = 2, minNGenes = mn)))
    out(k, paste0("gsg/", t), err(goodSamplesGenes(x, W, minFraction = mf, minNSamples = mn, minNGenes = 2)))
  }
  out(k, "tol", err(goodGenes(x, tol = 1, minNGenes = 1)))
}
put("us", "v", as.numeric(us)); put("ug", "v", as.numeric(ug))
sets <- list(ab = c("a", "b"), abc = c("a", "b", "c"), bc = c("b", "c"))
for (s in names(sets)) {
  M <- list2multiData(X[sets[[s]]]); MW <- list2multiData(wts[sets[[s]]]); U <- rep(list(us), length(M))
  for (ww in 0:1) for (mf in c(0.5, 0.3)) for (mn in c(1, 2, 4)) {
    W <- if (ww) MW else NULL; t <- paste(ww, mf, mn, sep = "/")
    out(s, paste0("gg/", t), err(goodGenesMS(M, W, minFraction = mf, minNGenes = mn)))
    out(s, paste0("ggu/", t), err(goodGenesMS(M, W, U, ug, minFraction = mf, minNGenes = mn)))
    out(s, paste0("gs/", t), err(goodSamplesMS(M, W, minFraction = mf, minNSamples = 1, minNGenes = mn)))
    out(s, paste0("gsu/", t), err(goodSamplesMS(M, W, U, ug, minFraction = mf, minNSamples = 1, minNGenes = mn)))
    out(s, paste0("gsg/", t), err(goodSamplesGenesMS(M, W, minFraction = mf, minNSamples = 1, minNGenes = mn)))
  }
}
clean <- matrix(rnorm(60), 10, 6); put("clean", "x", clean)
out("clean", "gsg", err(goodSamplesGenes(clean))); out("clean", "gsgMS", err(goodSamplesGenesMS(multiData(clean, clean[1:6, ]))))
finish("goodgenes")
