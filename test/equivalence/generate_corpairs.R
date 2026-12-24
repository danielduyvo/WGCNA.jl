#!/usr/bin/env Rscript
# cor and bicor on one and two matrices where pairs are undefined, MADs vanish, or
# only one side is robust.
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "refio.R"))
set.seed(91)
n <- 14
full <- matrix(rnorm(n * 6), n, 6)
miss <- full; miss[sample(n * 6, 9)] <- NA
odd <- miss
odd[, 2] <- c(rep(1, 9), rnorm(5))          # zero MAD
odd[, 3] <- c(rep(2, 6), rnorm(8))          # constant wherever column 4 is observed
odd[, 4] <- c(rnorm(6), rep(NA, 8))
odd[, 5] <- c(rep(NA, 6), rnorm(8))         # never observed together with column 4
odd[, 6] <- 3                               # constant
zmad <- full; zmad[, 2] <- c(rep(1, 9), rnorm(5))
lin <- cbind(1:n, 3 * (1:n) + 0.1, -(1:n) / 7, (1:n)^2)
D <- list(full = full, miss = miss, odd = odd, zmad = zmad, lin = lin)
Y <- list(full = full[, 1:3] + 0.3 * full[, 4:6], miss = miss[, 3:6], odd = odd[, 6:2], zmad = zmad[, 1:3], lin = lin[, 2:4])
for (k in names(D)) {
  x <- D[[k]]; y <- Y[[k]]
  put(k, "x", x); put(k, "y", y)
  put(k, "cor", quiet(WGCNA::cor(x, use = "p"))); put(k, "cor2", quiet(WGCNA::cor(x, y, use = "p")))
  for (fb in c("individual", "all", "none")) for (m in c(1, 0.1)) {
    tag <- paste(fb, m, sep = "/")
    put(k, paste0("bicor/", tag), quiet(bicor(x, use = "p", pearsonFallback = fb, maxPOutliers = m)))
    for (rb in c("TT", "TF", "FT", "FF"))
      put(k, paste0("bicor2/", tag, "/", rb), quiet(bicor(x, y, use = "p", pearsonFallback = fb, maxPOutliers = m,
        robustX = substr(rb, 1, 1) == "T", robustY = substr(rb, 2, 2) == "T")))
  }
  put(k, "bicor/robustXF", quiet(bicor(x, use = "p", robustX = FALSE)))
}
finish("corpairs")
