#!/usr/bin/env Rscript
# pickHardThreshold: defaults, bicor, similarity input, extra concepts.
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "refio.R"))
set.seed(101)
n <- 25; p <- 120
f <- rnorm(n); X <- outer(f, rexp(p, 1.2)) + matrix(rnorm(n * p), n, p)
S <- abs(WGCNA::cor(X)); diag(S) <- 0.5
S[1, 2] <- S[2, 1] <- 0.15; S[3, 4] <- S[4, 3] <- 0.1 + 0.05     # ties with a cut
put("input", "X", X); put("input", "S", S)
ph <- function(case, ...) { r <- quiet(pickHardThreshold(...)); put(case, "fit", r$fitIndices); put(case, "cut", r$cutEstimate) }
ph("default", X)
ph("bicor", X, corFnc = "bicor", moreNetworkConcepts = TRUE, cutVector = seq(0.2, 0.6, 0.1), RsquaredCut = 0.3)
ph("similarity", S, dataIsExpr = FALSE, RsquaredCut = 0.5)
ph("nocut", X, RsquaredCut = 0.9999, removeFirst = TRUE, nBreaks = 8)
finish("pickhard")
