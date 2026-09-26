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

# External branch-split criteria. R reaches these through do.call, so a callback
# is handed its arguments by name: `tree` always, `dissimMat` only when the
# criterion says it wants distances, plus `branch1` (the larger branch) and
# `branch2`. The comparator in compare_hybrid.jl rebuilds these same two by
# name, which is what pins the calling convention rather than just the result.
ext_nearest <- function(branch1, branch2, tree, dissimMat) {
    min(dissimMat[branch1, branch2, drop = FALSE])
}
ext_wide <- function(branch1, branch2, tree) {
    # Merge only when the combined branches are large, so the criterion ignores
    # the distances entirely and must be callable without dissimMat.
    length(branch1) + length(branch2)
}
EXTFNC <- list(nearest = ext_nearest, wide = ext_wide)
# Hybrid reads deepSplit as a rung on the core-scatter ladder, not as a switch:
# FALSE/TRUE are the logical extremes and 1..4 the numeric rungs WGCNA uses.
DEEPSPLIT <- list(FALSE, TRUE, 0L, 1L, 2L, 3L, 4L)
PAM <- list(TRUE, FALSE)
USEMEDOIDS <- c(FALSE, TRUE)
RESPECTSMALL <- c(TRUE, FALSE)

tagcut <- function(frac) gsub("\\.", "_", format(frac))
tagmcs <- function(m) gsub("\\.", "p", format(m))
tagds <- function(ds) if (is.logical(ds)) tolower(as.character(ds)) else as.character(ds)
tagb <- function(b) if (b) "T" else "F"

manifest <- list()
nerr <- 0L

# record() stores the label vector plus the exact cut height R used. For a NULL
# cutHeight the manifest keeps "auto" so Julia has to reproduce R's internal
# 0.99 * (max - refHeight) + refHeight derivation from refMerge, rather than
# being handed the number.
record <- function(fx, nm, mcs, cut, res, ds, pam, med, prd, rsc,
                   mcsScatter = NA_real_, minGap = NA_real_,
                   extFnc = "", extMin = NA_real_, extNeedsDist = NA_integer_,
                   absSplit = NA_real_, extSpec = "") {
    file <- paste0(nm, ".csv")
    write.csv(data.frame(label = as.integer(res)), file.path(REFDIR, file),
              row.names = FALSE)
    # deepSplit is written as the literal R spelling, not an integer. Hybrid reads
    # it as a continuous position on the core-scatter ladder, so a fractional
    # value is legal and interpolates between defaults; recording only
    # as.integer(ds) would lose that and make a truncating port look correct.
    manifest[[length(manifest) + 1L]] <<- data.frame(
        fixture = fx$name, case = nm, minModuleSize = mcs,
        cutHeight = if (is.null(cut)) NA_real_ else cut,
        cutHeightAuto = as.integer(is.null(cut)),
        deepSplit = if (is.logical(ds)) as.character(ds) else format(ds),
        pamStage = as.integer(pam), useMedoids = as.integer(med),
        pamRespectsDendro = as.integer(prd),
        respectSmallClusters = as.integer(rsc),
        maxCoreScatter = mcsScatter, minGap = minGap,
        minAbsSplitHeight = absSplit,
        extFnc = extFnc, extMin = extMin, extNeedsDist = extNeedsDist,
        extSpec = extSpec,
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

    # Fractional deepSplit. Hybrid treats the value as a continuous position on
    # the core-scatter ladder and interpolates the default thresholds at it, so
    # these are legal inputs whose answers differ from the neighbouring integers.
    # A port that rounds or truncates deepSplit would pass every integer case
    # above and still be wrong here, which is exactly what this block is for.
    for (mcs in MINCLUSTER) for (ds in c(0.5, 1.5, 2.25, 2.9, 3.5)) {
        cut <- 0.55 * maxh
        cname <- sprintf("%s_mcs%d_f0_55_dsf%s", nm, mcs,
                         gsub("\\.", "p", format(ds)))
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

    # External branch splits. R only consults a criterion when its own size,
    # scatter, gap and height gates have all declined to merge and both branches
    # are still basic, so maxAbsCoreScatter/minAbsGap are pushed out of reach
    # here to guarantee the criterion is reached. `minGap` is recorded because
    # that is the column the comparator replays it through.
    # The criterion is only reached once *both* branches clear the size gate, so
    # minClusterSize has to stay small or it goes unconsulted on most fixtures and
    # the whole family compares equal to its own baseline. The thresholds
    # straddle the observed criterion values (nearest-pair distance ~2.9-19.3,
    # combined branch size ~8-27) so some cases merge and some refuse; 21 of the
    # 60 cases below land on a different labelling than the same run without a
    # criterion, which is what makes the family worth replaying.
    #
    # minClusterSize is 4 and not 2 because R 1.63.1 cannot complete the smaller
    # case: when a criterion merges before any of its own size/scatter/gap gates
    # has run, R reads a `SmallerFailSize` it never assigned and dies with
    # "object 'SmallerFailSize' not found". Julia seeds that flag with R's own
    # FALSE default instead, so it returns a labelling where R errors; that is
    # the one deliberate behavioural difference in this path.
    for (mcs in c(4L)) for (fn in c("nearest", "wide"))
      for (emin in c(3.0, 10.0, 12, 24)) for (frac in c(0.30, 0.55)) {
        if (fn == "nearest" && emin > 12) next
        if (fn == "wide" && emin < 10) next
        cut <- frac * maxh
        needs <- fn == "nearest"
        cname <- sprintf("%s_ext%s_e%s_f%s_mcs%d", nm, fn,
                         gsub("\\.", "_", format(emin)), tagcut(frac), mcs)
        res <- tryCatch(
            suppressWarnings(do.call(cutreeDynamic, c(
                list(hc, cutHeight = cut, deepSplit = 1L, minClusterSize = mcs,
                     method = "hybrid", distM = D, verbose = 0,
                     maxAbsCoreScatter = 1e6, minAbsGap = -1e6,
                     minAbsSplitHeight = -1e6,
                     externalBranchSplitFnc = list(EXTFNC[[fn]]),
                     minExternalSplit = emin,
                     externalSplitFncNeedsDistance = needs), list()))),
            error = function(e) { nerr <<- nerr + 1L; rep(NA_integer_, n) })
        record(fx, cname, mcs, cut, res, ds = 1L, pam = TRUE, med = FALSE,
               prd = TRUE, rsc = TRUE, mcsScatter = 1e6, minGap = -1e6,
               extFnc = fn, extMin = emin, extNeedsDist = as.integer(needs),
               absSplit = -1e6)
        summaries <- c(summaries,
                       sprintf("%-40s modules=%d", cname, nmod(res)))
    }

    # More than one criterion. R walks them in order and stops at the first that
    # says merge, so both the order and the short-circuit are observable: with
    # the merging criterion first the second is never called at all, and with the
    # refusing one first the second does get its turn. At threshold 3.0 the
    # nearest-pair criterion merges on these fixtures (observed ~2.9-3.9) while
    # the combined-size one refuses (observed >= 8), which is what makes the two
    # orderings produce different labellings.
    for (spec in c("nearest:3.0|wide:3.0", "wide:3.0|nearest:3.0",
                   "nearest:1000|wide:1000", "wide:1000|nearest:1000")) {
        parts <- strsplit(spec, "\\|")[[1]]
        fns <- vapply(parts, function(pp) sub(":.*$", "", pp), character(1))
        thrs <- as.numeric(vapply(parts, function(pp) sub("^[^:]*:", "", pp),
                                  character(1)))
        for (frac in c(0.30, 0.55)) {
            cut <- frac * maxh
            cname <- sprintf("%s_ext2_%s_f%s", nm,
                             gsub("[|:.]", "_", spec), tagcut(frac))
            res <- tryCatch(
                suppressWarnings(do.call(cutreeDynamic, c(
                    list(hc, cutHeight = cut, deepSplit = 1L, minClusterSize = 4L,
                         method = "hybrid", distM = D, verbose = 0,
                         maxAbsCoreScatter = 1e6, minAbsGap = -1e6,
                         minAbsSplitHeight = -1e6,
                         externalBranchSplitFnc = lapply(fns, function(f)
                             EXTFNC[[f]]),
                         minExternalSplit = thrs,
                         externalSplitFncNeedsDistance = fns == "nearest",
                         externalSplitOptions = rep(list(list()), length(fns)),
                         assumeSimpleExternalSpecification = FALSE), list()))),
                error = function(e) { nerr <<- nerr + 1L; rep(NA_integer_, n) })
            record(fx, cname, 4L, cut, res, ds = 1L, pam = TRUE, med = FALSE,
                   prd = TRUE, rsc = TRUE, mcsScatter = 1e6, minGap = -1e6,
                   absSplit = -1e6, extSpec = spec)
            summaries <- c(summaries,
                           sprintf("%-44s modules=%d", cname, nmod(res)))
        }
    }

    # Fractional minClusterSize. R never narrows the argument: the size gate is
    # `branch.size < minClusterSize` and `.CoreSize` is built from
    # `minClusterSize/2 + 1`, both float, so a fractional value is legal and
    # lands between the neighbouring integers. A port that narrowed to an
    # Integer would reject these, and one that truncated them would pass every
    # integer case above and still be wrong. 2 and 2.25 are kept as a pair on
    # purpose: they straddle the first branch size that clears the gate, so
    # rounding or truncating either way changes the labels.
    for (mcs in c(2, 2.25, 2.5, 3.5, 4.5)) {
        for (frac in c(0.30, 0.55)) {
            cut <- frac * maxh
            cname <- sprintf("%s_mcsf%s_f%s", nm, tagmcs(mcs), tagcut(frac))
            res <- tryCatch(
                suppressWarnings(cutreeDynamic(hc, cutHeight = cut, deepSplit = 1L,
                                               minClusterSize = mcs,
                                               method = "hybrid",
                                               distM = D, verbose = 0)),
                error = function(e) { nerr <<- nerr + 1L; rep(NA_integer_, n) })
            record(fx, cname, mcs, cut, res, ds = 1L, pam = TRUE, med = FALSE,
                   prd = TRUE, rsc = TRUE)
            summaries <- c(summaries,
                           sprintf("%-34s modules=%d", cname, nmod(res)))
        }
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
