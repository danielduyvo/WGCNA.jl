#!/usr/bin/env Rscript
# qvalue over smoothers and options; corAndPvalue and overlapTable extremes.
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "refio.R"))
set.seed(5)
P <- list(quad = ((1:200) / 201)^2, mix = c(rbeta(60, 0.3, 8), runif(240)), unif = runif(150),
          ties = round(runif(120), 2), tiedlow = c(rep(0.5, 12), round(rbeta(150, 0.4, 3), 2)), small = c(1e-300, 1e-20, runif(20)))
for (nm in names(P)) {
  p <- P[[nm]]; put(nm, "p", p)
  q <- function(tag, ...) {
    r <- tryCatch(qvalue(p, ...), error = function(e) NULL)
    put(nm, paste0(tag, ".pi0"), if (is.null(r)) NA else r$pi0)
    if (!is.null(r)) put(nm, paste0(tag, ".q"), r$qvalues)
  }
  q("default"); q("df5", smooth.df = 5); q("df2", smooth.df = 2.2); q("log", smooth.log.pi0 = TRUE)
  q("lam60", lambda = seq(0, 0.9, length.out = 60)); q("lam7", lambda = c(0.05, 0.1, 0.3, 0.35, 0.5, 0.7, 0.8))
  q("fixed", lambda = 0.5); q("robust", robust = TRUE)
  set.seed(77); q("boot", pi0.method = "bootstrap")
}
x <- 1:60; X <- cbind(x, x + 0.01 * sin(x), sin(x), -x + cos(x))
put("cor", "X", X)
for (a in c("two.sided", "less", "greater")) {
  r <- corAndPvalue(X, alternative = a); diag(r$p) <- NA; put("cor", a, r$p)
}
set.seed(8)
l1 <- sample(0:5, 3000, TRUE); l2 <- ifelse(runif(3000) < 0.7, l1, sample(0:4, 3000, TRUE))
put("overlap", "l1", l1); put("overlap", "l2", l2)
o <- overlapTable(l1, l2); put("overlap", "p", o$pTable); put("overlap", "count", o$countTable)
put("overlap", "logp", overlapTable(l1, l2, log.p = TRUE)$pTable)
finish("qvalue")
