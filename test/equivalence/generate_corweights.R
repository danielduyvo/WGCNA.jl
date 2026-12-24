#!/usr/bin/env Rscript
# cor with weights and cosine, bicor with cosine, adjacency with weights.
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "refio.R"))
set.seed(17)
n <- 13
full <- matrix(rnorm(n * 5), n, 5)
miss <- full; miss[sample(n * 5, 7)] <- NA; miss[, 5] <- 2
W <- matrix(runif(n * 5), n, 5)
Wna <- W; Wna[2, 1] <- NA; Wna[5, 3] <- Inf; Wna[7, ] <- 0; Wna[, 4] <- 0  # column 4 has no weight at all
D <- list(full = full, miss = miss)
WW <- list(mat = W, vec = W[, 2], na = Wna)
Y <- list(full = full[, 1:3] + 0.4 * full[, 3:5], miss = miss[, c(5, 2, 3)])
for (k in names(D)) {
  x <- D[[k]]; y <- Y[[k]]
  put(k, "x", x); put(k, "y", y)
  for (q in c(0, 0.08, 0.2)) for (cs in c(FALSE, TRUE)) {
    tag <- paste(q, as.integer(cs), sep = "/")
    for (w in names(WW)) {
      put(k, paste0("wcor/", w, "/", tag), quiet(WGCNA::cor(x, use = "p", weights.x = WW[[w]], quick = q, cosine = cs)))
      wy <- if (w == "vec") W[, 3] else WW[[w]][, 1:3]
      for (s in c("xy", "x", "y")) for (cy in c(FALSE, TRUE))
        put(k, paste("wcor2", w, tag, s, as.integer(cy), sep = "/"), quiet(WGCNA::cor(x, y, use = "p",
          weights.x = if (s != "y") WW[[w]], weights.y = if (s != "x") wy, quick = q, cosineX = cs, cosineY = cy)))
    }
    put(k, paste0("cor/", tag), quiet(WGCNA::cor(x, use = "p", quick = q, cosine = cs)))
    for (cy in c(FALSE, TRUE)) put(k, paste("cor2", tag, as.integer(cy), sep = "/"),
      quiet(WGCNA::cor(x, y, use = "p", quick = q, cosineX = cs, cosineY = cy)))
    for (m in c(1, 0.1)) {
      put(k, paste("bicor", tag, m, sep = "/"), quiet(bicor(x, use = "p", quick = q, cosine = cs, maxPOutliers = m)))
      for (cy in c(FALSE, TRUE)) for (rx in c(FALSE, TRUE)) put(k, paste("bicor2", tag, m, as.integer(cy), as.integer(rx), sep = "/"),
        quiet(bicor(x, y, use = "p", quick = q, cosineX = cs, cosineY = cy, maxPOutliers = m, robustX = rx)))
    }
  }
  put(k, "nonrobust", quiet(bicor(x, use = "p", quick = 0.2, cosine = TRUE, robustX = FALSE)))
  for (ty in c("unsigned", "signed", "signed hybrid")) for (w in c("mat", "na")) {
    put(k, paste("adj", ty, w, "all", sep = "/"), quiet(adjacency(x, type = ty, weights = WW[[w]])))
    put(k, paste("adj", ty, w, "sel", sep = "/"), quiet(adjacency(x, type = ty, weights = WW[[w]], selectCols = c(4, 2), power = 3)))
  }
}
put("w", "mat", W); put("w", "vec", W[, 2]); put("w", "vecy", W[, 3])
fin <- Wna; fin[is.infinite(fin)] <- NA; put("w", "na", fin)
put("full", "cor1", cor1(full))
put("full", "adj/distance", adjacency(full, type = "distance"))
# Constant and inexact in binary: the variance is rounding noise of either sign, so only the
# absence of an error is compared.
cc <- sapply(3:20, function(m) c(rep(0.1, m), rep(NA, 20 - m))); put("const", "x", cc)
finish("corweights")
