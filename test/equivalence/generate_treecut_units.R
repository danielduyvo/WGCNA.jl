#!/usr/bin/env Rscript
# Expected labels for small dendrograms, so the Julia unit tests can assert exact
# R behaviour without depending on the generated fixture sweep.
#
#   Rscript test/equivalence/generate_treecut_units.R
#
# The trees are produced by hclust() on explicit distance matrices rather than
# hand-written merge matrices. That is deliberate: a hand-built matrix can look
# valid and still be rejected by R's C-level cutree (a merge matrix that returns
# three groups for k = 1 is the tell), and a test built on such a tree would be
# asserting nonsense on both sides. hclust() output is valid by construction.
#
# Every candidate is gated on cutree(k=1) == rep(1, n) and
# cutree(k=n) == seq_len(n) before it is used.
#
# Only literal expected label vectors are printed; they are pasted into
# test/runtests.jl.

suppressMessages(library(dynamicTreeCut))

valid_tree <- function(hc) {
    n <- length(hc$order)
    identical(as.vector(cutree(hc, k = 1L)), rep(1L, n)) &&
        identical(as.vector(cutree(hc, k = n)), seq_len(n))
}

tree_from_dist <- function(D, method) {
    hc <- hclust(as.dist(D), method = method)
    stopifnot(valid_tree(hc))
    hc
}

# A: two tight pairs, far apart. Cuts either inside the pairs or between them.
DA <- matrix(c(0, 1, 9, 9,
               1, 0, 9, 9,
               9, 9, 0, 1,
               9, 9, 1, 0), 4, 4, byrow = TRUE)
A <- tree_from_dist(DA, "complete")

# This R build patches stats::dist to use N <- nrow(x), i.e. rows are the
# objects. Matrices below are written variables-by-objects, so they go through
# objdist(), matching generate_fixtures.R:182.
objdist <- function(X) stats::dist(t(X))

# C: three tight groups plus two stragglers, clustered by average linkage. The
# stragglers are absorbed at heights well below the group merges, so the
# per-leaf absorption heights dip and the deep split logic has something to find.
set.seed(20260926)
DC <- as.matrix(objdist(cbind(
    matrix(rnorm(3 * 3) * 0.2, 3, 3),
    matrix(rnorm(3 * 3) * 0.2 + 10, 3, 3),
    matrix(rnorm(3 * 3) * 0.2 + 20, 3, 3),
    matrix(rnorm(3 * 1) * 0.2 + 5, 3, 1))))
C <- tree_from_dist(DC, "average")

# D: the smallest possible tree, one merge.
DD <- matrix(c(0, 1, 1, 0), 2, 2)
D <- tree_from_dist(DD, "complete")

fmt <- function(x) paste0("Int[", paste(x, collapse = ", "), "]")

emit <- function(tag, hc, cut, mcs, ds) {
    r <- tryCatch(cutreeDynamicTree(hc, maxTreeHeight = cut, deepSplit = ds,
                                    minModuleSize = mcs),
                  error = function(e) paste0("ERROR: ", conditionMessage(e)))
    if (is.character(r)) cat(sprintf("%-32s %s\n", tag, r))
    else cat(sprintf("%-32s %s\n", tag, fmt(r)))
}

emit_tree <- function(nm, hc, cuts, mcss, dss) {
    cat("## ", nm, " n=", length(hc$order), " max(height)=",
        format(max(hc$height), digits = 10), "\n", sep = "")
    # Emit merge one row per line. as.vector() is column-major, and transcribing
    # that back into rows by hand is easy to get wrong, so print rows directly.
    cat("## merge rows:\n")
    for (i in seq_len(nrow(hc$merge)))
        cat("##   [", hc$merge[i, 1], " ", hc$merge[i, 2], "]\n", sep = "")
    cat("## height = ", paste(format(hc$height, digits = 10), collapse = ", "), "\n", sep = "")
    cat("## order = ", paste(hc$order, collapse = ", "), "\n", sep = "")
    for (mcs in mcss) for (cut in cuts) for (ds in dss)
        emit(paste0(nm, " cut", cut, " mcs", mcs, " ds", if (isTRUE(ds)) "T" else "F"),
             hc, cut, mcs, ds)
    cat("\n")
}

emit_tree("A", A, c(0.5, 1.5, 5.0, 9.5), c(2, 3), list(TRUE, FALSE))
emit_tree("C", C, c(0.5, 1, 2, 4, 8, 100), c(2, 3), list(TRUE, FALSE))
emit_tree("D", D, c(0.5, 1.5), c(2), list(TRUE, FALSE))

# E: the deep-split discriminator found by the random search at the bottom of
# this file. It is reconstructed from the recorded merge/height/order rather than
# from a distance matrix, and put through the same validity gate: R's C-level
# cutree silently mis-cuts a malformed merge matrix, so any hand-built tree has
# to be checked before it is trusted.
from_merge <- function(merge, height, order) {
    # merge arrives column-major (that is how it was printed), so byrow = FALSE.
    hc <- structure(list(merge = matrix(as.integer(merge), nrow = length(height)),
                         height = as.numeric(height), order = as.integer(order),
                         labels = NULL, method = "complete",
                         dist.method = "euclidean"), class = "hclust")
    stopifnot(valid_tree(hc))
    hc
}
E <- from_merge(c(-3, -9, -5, -1, -4, -2, -7, 6, 3, 5, 8, -12, 1, -10, -11, -8,
                  -6, 2, 7, 4, 9, 10),
                c(0.2651497922, 0.5171609003, 0.9495154810, 0.9988875977,
                  1.1001966665, 1.1575155595, 1.2631635222, 2.2950834268,
                  2.4277432019, 3.4393910876, 3.9195989050),
                c(2, 6, 7, 9, 3, 12, 4, 8, 5, 10, 1, 11))
emit_tree("E", E, max(E$height) * c(0.25, 0.5, 0.75, 1.0, 1.5), c(2, 3), list(TRUE, FALSE))

# cutreeDynamic's own deepSplit default for method="tree" is FALSE, and asking
# for hybrid without a distance matrix warns and falls back to tree.
cat("## dispatcher\n")
cat("A disp cut1.5 mcs2            ",
    fmt(cutreeDynamic(A, cutHeight = 1.5, minClusterSize = 2, method = "tree")), "\n")
cat("A disp cut1.5 mcs2 dsT        ",
    fmt(cutreeDynamic(A, cutHeight = 1.5, minClusterSize = 2, method = "tree",
                      deepSplit = TRUE)), "\n")
cat("A hybrid-noDistM              ",
    fmt(suppressWarnings(cutreeDynamic(A, cutHeight = 1.5, minClusterSize = 2,
                                       method = "hybrid"))), "\n")
cat("A disp cutNULL mcs2           ",
    fmt(cutreeDynamic(A, cutHeight = NULL, minClusterSize = 2, method = "tree")), "\n")
cat("\n## NULL cut heights (internal 0.99 * max)\n")
for (nm in c("A", "C", "D", "E")) {
    hc <- get(nm)
    for (ds in list(TRUE, FALSE))
        cat(sprintf("%s NULL mcs2 ds%-4s %s\n", nm, if (isTRUE(ds)) "T" else "F",
                    fmt(cutreeDynamicTree(hc, maxTreeHeight = NULL, deepSplit = ds,
                                          minModuleSize = 2))))
}

# A real hclust tree on which deepSplit actually changes the answer, so the unit
# tests pin the refinement itself and not just the shared prefix.
cat("\n## deep split search over real hclust trees\n")
set.seed(4242)
found <- 0
for (trial in 1:600) {
    n <- sample(6:12, 1)
    D <- objdist(matrix(rnorm(3 * n), 3, n))
    for (mth in c("average", "complete", "single")) {
        hc <- tryCatch(hclust(D, method = mth), error = function(e) NULL)
        if (is.null(hc) || !valid_tree(hc)) next
        mh <- max(hc$height)
        for (mcs in c(2, 3, 4)) for (cf in seq(0.05, 1, by = 0.05)) {
            a <- tryCatch(cutreeDynamicTree(hc, cf * mh, TRUE, mcs), error = function(e) NULL)
            b <- tryCatch(cutreeDynamicTree(hc, cf * mh, FALSE, mcs), error = function(e) NULL)
            if (is.null(a) || is.null(b) || identical(a, b)) next
            if (length(setdiff(unique(a), 0)) < 2) next
            found <- found + 1
            cat("## trial", trial, "n=", n, "method=", mth, "minModuleSize=", mcs,
                "cutFrac=", cf, "\n")
            cat("merge = ", paste(as.vector(hc$merge), collapse = ", "), "\n")
            cat("height = ", paste(format(hc$height, digits = 10), collapse = ", "), "\n")
            cat("order = ", paste(hc$order, collapse = ", "), "\n")
            cat("dsT = ", fmt(a), "\n")
            cat("dsF = ", fmt(b), "\n")
            if (found >= 2) quit(save = "no")
        }
    }
}
if (found == 0) cat("none found\n")
