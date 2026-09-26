#!/usr/bin/env Rscript
# R oracle for dynamicTreeCut's hybrid method, cutreeHybrid, reached through
# cutreeDynamic(method = "hybrid", distM = ...). This is the method WGCNA's
# blockwiseModules actually uses, and the one that consults a dissimilarity
# matrix rather than only the tree.
#
#   Rscript generate_hybrid.R
#
# The clustering is done here and merge/height/order plus the dissimilarity
# matrix are written out, so the Julia side cuts the *identical* inputs instead
# of depending on R's RNG stream. Hybrid is far more sensitive to the tree than
# the tree method is: the branch-reassembly loop reads merge codes and heights
# directly, so a different tree would surface as a spurious algorithm mismatch.

suppressMessages(library(dynamicTreeCut))

EQ <- "test/equivalence"
REFDIR <- file.path(EQ, "ref")
dir.create(REFDIR, showWarnings = FALSE, recursive = TRUE)

# This R build patches stats::dist to use N <- nrow(x), i.e. it treats *rows*
# as the objects, whereas canonical R uses columns (generate_fixtures.R:182).
# X below is always variables-by-objects and objdist() supplies the transpose.
objdist <- function(X) stats::dist(t(X))

make_tree <- function(kind, n, seed) {
    set.seed(seed)
    D <- switch(kind,
        gaussian = objdist(matrix(rnorm(n * 12), 12, n)),
        blobs = {
            # Separated blobs plus stragglers, so branches are compact enough
            # to pass the core-scatter test and there are leftover objects for
            # the PAM stage to place. This is the fixture that exercises the
            # reassembly decisions rather than the trivial single-branch case.
            nblk <- 5
            per <- max(4, n %/% nblk)
            X <- do.call(cbind, lapply(seq_len(nblk), function(b)
                matrix(rnorm(per * 12) + b * 6, 12, per)))
            if (ncol(X) < n)
                X <- cbind(X, matrix(rnorm((n - ncol(X)) * 12), 12, n - ncol(X)))
            objdist(X)
        },
        lumpy = {
            # One dominant blob plus a long tail of singletons: a large
            # asymmetry in branch size, which is what drives the small/large
            # score comparison and the failed-size labels.
            per <- n %/% 2
            X <- cbind(matrix(rnorm(per * 12) + 10, 12, per),
                       matrix(rnorm((n - per) * 12), 12, n - per))
            objdist(X)
        },
        ties = objdist(matrix(sample(0:4, 12 * n, replace = TRUE), 12, n)))
    hc <- hclust(D, method = "average")
    list(D = D, hc = hc)
}

FIXTURES <- list(
    list(name = "hy_blobs", kind = "blobs",    n = 60),
    list(name = "hy_gauss", kind = "gaussian", n = 50),
    list(name = "hy_lumpy", kind = "lumpy",    n = 60),
    list(name = "hy_ties",  kind = "ties",     n = 45),
    list(name = "hy_small", kind = "blobs",    n = 24)
)

# Fractions of the tree's own height, so the sweep spans below-most-merges,
# mid-tree and whole-tree-single-branch on every fixture. 2.0 exercises R's
# `if (cutHeight > max(height)) cutHeight = max(height)` clamp.
CUT_FRACS <- c(0.05, 0.15, 0.30, 0.55, 0.85, 2.0)
MINCLUSTER <- c(4L, 10L, 25L)
# Hybrid reads deepSplit as a rung on the core-scatter ladder, not as a switch:
# FALSE/TRUE are the logical extremes and 1..4 the numeric rungs WGCNA uses.
DEEPSPLIT <- list(FALSE, TRUE, 0L, 1L, 2L, 3L, 4L)
PAM <- list(TRUE, FALSE)
USEMEDOIDS <- c(FALSE, TRUE)
RESPECTSMALL <- c(TRUE, FALSE)

tagcut <- function(frac) gsub("\\.", "_", format(frac))
tagds <- function(ds) if (is.logical(ds)) tolower(as.character(ds)) else as.character(ds)
tagb <- function(b) if (b) "T" else "F"

manifest <- list()
nerr <- 0L

# record() stores the label vector plus the exact cut height R used. For a NULL
# cutHeight the manifest keeps "auto" so Julia has to reproduce R's internal
# 0.99 * (max - refHeight) + refHeight derivation from refMerge, rather than
# being handed the number.
record <- function(fx, nm, mcs, cut, res, ds, pam, med, prd, rsc,
                   mcsScatter = NA_real_, minGap = NA_real_) {
    file <- paste0(nm, ".csv")
    write.csv(data.frame(label = as.integer(res)), file.path(REFDIR, file),
              row.names = FALSE)
    manifest[[length(manifest) + 1L]] <<- data.frame(
        fixture = fx$name, case = nm, minModuleSize = mcs,
        cutHeight = if (is.null(cut)) NA_real_ else cut,
        cutHeightAuto = as.integer(is.null(cut)),
        deepSplit = as.integer(ds),
        deepSplitIsLogical = as.integer(is.logical(ds)),
        pamStage = as.integer(pam), useMedoids = as.integer(med),
        pamRespectsDendro = as.integer(prd),
        respectSmallClusters = as.integer(rsc),
        maxCoreScatter = mcsScatter, minGap = minGap,
        file = file, stringsAsFactors = FALSE)
}

summaries <- character()
for (fx in FIXTURES) {
    nm <- fx$name
    tt <- make_tree(fx$kind, fx$n, 2000 + nchar(nm))
    hc <- tt$hc
    D <- as.matrix(tt$D)
    maxh <- max(hc$height)
    n <- fx$n

    write.csv(hc$merge, file.path(REFDIR, sprintf("%s_merge.csv", nm)), row.names = FALSE)
    write.csv(hc$height, file.path(REFDIR, sprintf("%s_height.csv", nm)), row.names = FALSE)
    write.csv(hc$order, file.path(REFDIR, sprintf("%s_order.csv", nm)), row.names = FALSE)
    write.csv(D, file.path(REFDIR, sprintf("%s_dist.csv", nm)), row.names = FALSE)

    nmod <- function(lbl) length(setdiff(unique(lbl[!is.na(lbl)]), 0L))

    # The main sweep: cut height x minClusterSize x deepSplit, with the PAM
    # stage at its WGCNA defaults.
    for (mcs in MINCLUSTER) for (frac in CUT_FRACS) for (ds in DEEPSPLIT) {
        cut <- frac * maxh
        cname <- sprintf("%s_mcs%d_f%s_ds%s", nm, mcs, tagcut(frac), tagds(ds))
        res <- tryCatch(
            suppressWarnings(cutreeDynamic(hc, cutHeight = cut, deepSplit = ds,
                                           minClusterSize = mcs, method = "hybrid",
                                           distM = D, verbose = 0)),
            error = function(e) { nerr <<- nerr + 1L; rep(NA_integer_, n) })
        record(fx, cname, mcs, cut, res, ds = ds, pam = TRUE, med = FALSE,
               prd = TRUE, rsc = TRUE)
        summaries <- c(summaries,
                       sprintf("%-34s modules=%d", cname, nmod(res)))
    }

    # cutHeight = NULL, so Julia must reproduce R's own derivation from refHeight.
    for (mcs in MINCLUSTER) for (ds in list(1L, FALSE)) {
        cname <- sprintf("%s_auto_mcs%d_ds%s", nm, mcs, tagds(ds))
        res <- tryCatch(
            suppressWarnings(cutreeDynamic(hc, cutHeight = NULL, deepSplit = ds,
                                           minClusterSize = mcs, method = "hybrid",
                                           distM = D, verbose = 0)),
            error = function(e) { nerr <<- nerr + 1L; rep(NA_integer_, n) })
        record(fx, cname, mcs, NULL, res, ds = ds, pam = TRUE, med = FALSE,
               prd = TRUE, rsc = TRUE)
        # Record the value R derived, so the generator can assert the formula.
        refMerge <- max(1L, round(length(hc$height) * 0.05))
        refH <- hc$height[refMerge]
        summaries <- c(summaries,
                       sprintf("%-34s modules=%d  RderivedCut=%.10g", cname, nmod(res),
                               0.99 * (maxh - refH) + refH))
    }

    # PAM variants: medoid instead of centroid, and dropping the rule that PAM
    # may only reach modules on an object's own branch.
    for (mcs in c(4L, 10L)) for (frac in c(0.15, 0.55)) for (med in USEMEDOIDS) {
        cut <- frac * maxh
        cname <- sprintf("%s_pammed_mcs%d_f%s_med%s", nm, mcs, tagcut(frac), tagb(med))
        res <- tryCatch(
            suppressWarnings(cutreeDynamic(hc, cutHeight = cut, deepSplit = 1L,
                                           minClusterSize = mcs, method = "hybrid",
                                           distM = D, pamStage = TRUE,
                                           useMedoids = med, verbose = 0)),
            error = function(e) { nerr <<- nerr + 1L; rep(NA_integer_, n) })
        record(fx, cname, mcs, cut, res, ds = 1L, pam = TRUE, med = med,
               prd = TRUE, rsc = TRUE)
        summaries <- c(summaries, sprintf("%-34s modules=%d", cname, nmod(res)))
    }

    # pamStage = FALSE leaves the leftover objects unlabelled, and
    # respectSmallClusters = FALSE drops the failed-size groups entirely.
    for (mcs in c(4L, 10L)) for (pam in PAM) for (rsc in RESPECTSMALL) {
        cut <- 0.3 * maxh
        cname <- sprintf("%s_pam%s_rsc%s_mcs%d", nm, tagb(pam), tagb(rsc), mcs)
        res <- tryCatch(
            suppressWarnings(cutreeDynamic(hc, cutHeight = cut, deepSplit = 1L,
                                           minClusterSize = mcs, method = "hybrid",
                                           distM = D, pamStage = pam,
                                           respectSmallClusters = rsc,
                                           verbose = 0)),
            error = function(e) { nerr <<- nerr + 1L; rep(NA_integer_, n) })
        record(fx, cname, mcs, cut, res, ds = 1L, pam = pam, med = FALSE,
               prd = TRUE, rsc = rsc)
        summaries <- c(summaries, sprintf("%-34s modules=%d", cname, nmod(res)))
    }

    # pamRespectsDendro = FALSE lets PAM assign across branches.
    for (mcs in c(4L, 10L)) for (prd in c(TRUE, FALSE)) {
        cut <- 0.3 * maxh
        cname <- sprintf("%s_prd%s_mcs%d", nm, tagb(prd), mcs)
        res <- tryCatch(
            suppressWarnings(cutreeDynamic(hc, cutHeight = cut, deepSplit = 1L,
                                           minClusterSize = mcs, method = "hybrid",
                                           distM = D, pamRespectsDendro = prd,
                                           verbose = 0)),
            error = function(e) { nerr <<- nerr + 1L; rep(NA_integer_, n) })
        record(fx, cname, mcs, cut, res, ds = 1L, pam = TRUE, med = FALSE,
               prd = prd, rsc = TRUE)
        summaries <- c(summaries, sprintf("%-34s modules=%d", cname, nmod(res)))
    }

    # The explicit scatter/gap overrides WGCNA exposes, and maxPamDist.
    for (mcs in c(4L, 10L)) for (mcs2 in c(0.5, 0.9, 0.99)) {
        cut <- 0.3 * maxh
        cname <- sprintf("%s_mcsg%s_mcs%d", nm, tagcut(mcs2), mcs)
        res <- tryCatch(
            suppressWarnings(cutreeDynamic(hc, cutHeight = cut, deepSplit = 1L,
                                           minClusterSize = mcs, method = "hybrid",
                                           distM = D, maxCoreScatter = mcs2,
                                           minGap = 0.05, verbose = 0)),
            error = function(e) { nerr <<- nerr + 1L; rep(NA_integer_, n) })
        record(fx, cname, mcs, cut, res, ds = 1L, pam = TRUE, med = FALSE,
               prd = TRUE, rsc = TRUE, mcsScatter = mcs2, minGap = 0.05)
        summaries <- c(summaries, sprintf("%-34s modules=%d", cname, nmod(res)))
    }
    for (mcs in c(4L, 10L)) for (frac in c(0.15, 0.55)) {
        cut <- frac * maxh
        cname <- sprintf("%s_mpd_mcs%d_f%s", nm, mcs, tagcut(frac))
        res <- tryCatch(
            suppressWarnings(cutreeDynamic(hc, cutHeight = cut, deepSplit = 1L,
                                           minClusterSize = mcs, method = "hybrid",
                                           distM = D, maxPamDist = cut, verbose = 0)),
            error = function(e) { nerr <<- nerr + 1L; rep(NA_integer_, n) })
        record(fx, cname, mcs, cut, res, ds = 1L, pam = TRUE, med = FALSE,
               prd = TRUE, rsc = TRUE)
        summaries <- c(summaries, sprintf("%-34s modules=%d", cname, nmod(res)))
    }
}

man <- do.call(rbind, manifest)
write.csv(man, file.path(REFDIR, "hybrid_manifest.csv"), row.names = FALSE)

cat("\n")
cat("cases:", nrow(man), " R errors:", nerr, "\n")
nmodcol <- sapply(man$file, function(f) {
    v <- read.csv(file.path(REFDIR, f))$label
    length(setdiff(unique(v[!is.na(v)]), 0L))
})
cat("cases producing 0 modules:", sum(nmodcol == 0), "\n")
cat("cases producing 1 module :", sum(nmodcol == 1), "\n")
cat("cases producing >1 module:", sum(nmodcol > 1), "\n")
cat("max modules in a case    :", max(nmodcol), "\n")
cat("distinct module counts   :", paste(sort(unique(nmodcol)), collapse = ", "), "\n")
per_fixture <- table(sub("_.*$", "", man$case))
print(per_fixture)
cat("\nsample of R results (first 12):\n")
cat(paste(head(summaries, 12), collapse = "\n"), "\n")
