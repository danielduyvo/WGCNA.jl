#!/usr/bin/env Rscript
# impute.knn, and the callers that reach it through missing data.
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "refio.R"))
library(impute)
mk <- function(p, n, frac, seed, digits = NULL) {
  set.seed(seed)
  f <- matrix(rnorm(4 * n), 4, n)
  x <- f[sample(4, p, TRUE), ] * runif(p, 0.5, 1.5) + matrix(rnorm(p * n, sd = 0.4), p, n)
  if (!is.null(digits)) x <- round(x, digits)
  x[sample(p * n, round(frac * p * n))] <- NA
  x
}
run <- function(case, x, ...) {
  put(case, "x", x); a <- list(...)
  for (nm in names(a)) put(case, nm, a[[nm]])
  put(case, "out", quiet(impute.knn(x, ...)$data))
}
run("basic", mk(40, 12, 0.05, 1))
run("k3", mk(40, 12, 0.1, 2), k = 3)
run("ties", mk(40, 6, 0.1, 3, digits = 0), k = 4)            # equal distances
x <- mk(30, 10, 0.05, 4); x[3, 1:7] <- NA; x[9, 2:8] <- NA
run("rowmax", x)                                             # mean-imputed rows
x <- mk(12, 8, 0.02, 5); x[1:9, 2] <- NA
run("colheavy", x, k = 2)                                    # no neighbour observed
x <- mk(30, 8, 0.08, 6); x[11, ] <- x[4, ]; x[4, 3] <- NA; x[11, 3] <- NA
run("duprows", x)                                            # distance 0 to an earlier row
run("split", mk(160, 10, 0.06, 7), k = 5, maxp = 50)         # recursive two-means
run("splitsmall", mk(60, 8, 0.06, 8), k = 10, maxp = 15)     # clusters of k rows or fewer
run("splitties", mk(90, 5, 0.06, 9, digits = 0), k = 4, maxp = 30)

e <- t(mk(30, 14, 0.05, 11)); col <- rep(c("blue", "brown", "turquoise"), each = 10)
me <- quiet(moduleEigengenes(e, col))
put("eigengenes", "x", e); put("eigengenes", "colors", col)
put("eigengenes", "ME", me$eigengenes); put("eigengenes", "AE", me$averageExpr)
put("eigengenes", "VE", me$varExplained)
small <- e[, 1:12]; sc <- c(rep("blue", 6), rep("red", 5), "tan"); small[2, 12] <- NA
me <- quiet(moduleEigengenes(small, sc))                     # single-gene module with NA
put("singlegene", "x", small); put("singlegene", "colors", sc)
put("singlegene", "ME", me$eigengenes); put("singlegene", "isHub", me$isHub)
hx <- e[, 1:8]; hx[, 5:8] <- -hx[, 1:4] + 0.3 * hx[, 5:8]    # hub path, mixed signs
me <- quiet(moduleEigengenes(hx, rep("blue", 8), impute = FALSE))
put("hub", "x", hx); put("hub", "ME", me$eigengenes); put("hub", "VE", me$varExplained); put("hub", "isHub", me$isHub)
for (n in c(1, 3)) put(paste0("removepc", n), "out", quiet(removePrincipalComponents(e, n)))
put("removepc", "x", e)
finish("impute")
