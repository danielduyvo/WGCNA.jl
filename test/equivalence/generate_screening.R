#!/usr/bin/env Rscript
# standardScreeningBinaryTrait and TrueTrait.
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "refio.R"))
set.seed(21)
n <- 40; p <- 60
y <- rep(c(0, 1), c(17, 23))
X <- matrix(rnorm(n * p), n, p) + outer(y, c(rnorm(20, 0, 1.2), rep(0, 40)))
X[, 31:40] <- round(X[, 31:40])                 # ties, for AUC and Kruskal
XN <- X; XN[sample(n * p, 100)] <- NA
XN[1:16, 5] <- NA                               # one value left in the first group
XN[, 6] <- NA; XN[y == 0, 7] <- NA              # empty column, empty group
XN[, 8] <- 3                                    # constant: t.test fails
yn <- y; yn[c(4, 30)] <- NA
ys <- ifelse(y == 0, "case", "ctrl")
one <- function(case, X, y, ...) {
  put(case, "X", X); put(case, "y", y)
  r <- quiet(standardScreeningBinaryTrait(X, y, ...))
  names(r) <- sub("^(t.Student|pvalueStudent|FoldChange)\\..*", "\\1", names(r))
  for (f in setdiff(names(r), "ID")) put(case, f, r[[f]])
}
one("plain", X, y)
one("full", X, y, kruskalTest = TRUE, qValues = TRUE)
one("vareq", X, y, var.equal = TRUE, getAreaUnderROC = FALSE)
one("bicor", X, y, corFnc = bicor, corOptions = list(use = "p", maxPOutliers = 0.1))
one("strings", X, ys)
one("missing", XN, y, kruskalTest = TRUE)
one("missingy", X, yn, kruskalTest = TRUE)

set.seed(22)
tr <- rnorm(30, 50, 10)
D <- sapply(1:6, function(i) i + (0.5 + i / 5) * tr + rnorm(30, sd = 4 + i))
yt <- tr + rnorm(30, sd = 5); Dt <- D[1:9, ] + 0.7
DN <- D; DN[cbind(c(3, 8, 20), c(1, 4, 6))] <- NA; DtN <- Dt; DtN[2, 3] <- NA
yN <- yt; yN[c(5, 11)] <- NA
flat <- function(case, r) {
  for (part in names(r)) {
    if (is.data.frame(r[[part]])) { for (f in names(r[[part]])) if (f != "Variable") put(case, paste(part, f, sep = "/"), r[[part]][[f]]) }
    else put(case, part, r[[part]])
  }
}
tt <- function(case, X, y, Xt = NULL, ...) {
  put(case, "X", X); put(case, "y", y); if (!is.null(Xt)) put(case, "Xt", Xt)
  flat(case, quiet(TrueTrait(X, y, datXtest = Xt, ...)))
}
tt("tt.basic", D, yt)
tt("tt.all", D, yt, Dt, LeaveOneOut.CV = TRUE, addLinearModel = TRUE)
tt("tt.cor", D, yt, Dt, corFnc = "cor")
tt("tt.missing", DN, yN, DtN, addLinearModel = TRUE)
tt("tt.noskip", DN, yt, DtN, skipMissingVariables = FALSE)
# (R's addLinearModel fails without datXtest.)
W <- cbind(D, D[, 1] - D[, 2])
tt("tt.wide", W, yt, W[1:7, ] + 0.3, addLinearModel = TRUE)             # aliased column
tt("tt.few", D[1:3, ], yt[1:3])
finish("screening")
