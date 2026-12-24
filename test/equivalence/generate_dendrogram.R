#!/usr/bin/env Rscript
# Branch selection and reordering, and hub genes.
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "refio.R"))
set.seed(51)
n <- 25; p <- 40
f <- matrix(rnorm(n * 4), n, 4); col <- rep(c("blue", "brown", "grey", "red"), c(12, 10, 8, 10))
X <- f[, match(col, unique(col))] * 0.9 + matrix(rnorm(n * p), n, p)
o <- sample(p); X <- X[, o]; col <- col[o]; colnames(X) <- sprintf("g%02d", 1:p)
h <- hclust(as.dist(1 - cor(X)), method = "average")
put("input", "X", X); put("input", "colors", col); put("input", "genes", colnames(X)); put("input", "order", h$order)
prs <- cbind(sample(p, 60, TRUE), sample(p, 60, TRUE)); prs <- prs[prs[, 1] != prs[, 2], ]
# Every leaf joined on its own to a cluster, where R returns the other branch.
s <- which(h$merge[, 1] < 0 & h$merge[, 2] > 0)
prs <- rbind(prs, cbind(-h$merge[s, 1], -h$merge[s, 1] %% p + 1))
put("input", "pairs", prs)
nm <- colnames(X)
for (i in seq_len(nrow(prs))) {
  a <- nm[prs[i, 1]]; b <- nm[prs[i, 2]]; k <- paste0("pair", i)
  put(k, "select", selectBranch(h, a, b)); put(k, "reflect", reflectBranch(h, a, b)$order)
  put(k, "both", reflectBranch(h, a, b, both = TRUE)$order); put(k, "swap", swapTwoBranches(h, a, b)$order)
  put(k, "swappos", swapTwoBranches(h, prs[i, 1], prs[i, 2])$order)      # positions, not leaves
}
for (t in c("signed", "unsigned")) {
  put("hub", paste0("top.", t), chooseTopHubInEachModule(X, col, type = t))
  put("hub", paste0("all.", t), chooseTopHubInEachModule(X, col, omitColors = NA, power = 4, type = t))
  for (s in 1:4) { set.seed(s); put("hub", paste0("one.", t, s), chooseOneHubInEachModule(X, col, numGenes = 4, type = t)) }
}
ord <- function(case, ...) {
  r <- quiet(orderBranchesUsingHubGenes(h, ...))
  put(case, "order", r$geneTree$order); put(case, "log", unname(r$changeLog))
}
lab <- nm[c(3, 9, 14, 20, 27, 33, 38)]; A <- adjacency(X[, lab], type = "signed", power = 2)
put("input", "adj", A); put("input", "lab", lab)
for (s in 1:3) {
  set.seed(s); ord(paste0("adj", s), adj = A)
  set.seed(s); ord(paste0("reflect", s), adj = A, useReflections = TRUE, iter = 60)
  set.seed(s); ord(paste0("nonopt", s), adj = A, allowNonoptimalSwaps = TRUE, iter = 40)
}
put("input", "lab2", lab[1:2])                 # diag() of a scalar
set.seed(4); ord("two", adj = A[1:2, 1:2], allowNonoptimalSwaps = TRUE, iter = 40)
for (s in 1:12) { set.seed(s); r <- try(quiet(orderBranchesUsingHubGenes(h, X, col)), silent = TRUE)
  put("expr", paste0("order", s), if (inherits(r, "try-error")) h$order else r$geneTree$order) }
finish("dendrogram")
