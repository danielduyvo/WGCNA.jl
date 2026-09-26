#!/usr/bin/env Rscript
# R oracle for dynamicTreeCut::cutreeDynamic, the function WGCNA's
# blockwiseModules calls to turn a dendrogram into module labels.
#
#   Rscript generate_treecut.R
#
# The clustering itself is done here and the resulting merge/height/order are
# written out, so the Julia side cuts the *identical* dendrogram rather than
# depending on R's RNG stream. That matters: cutreeDynamicTree is driven by
# absorbed-leaf heights, so any difference in the tree would show up as a
# spurious algorithm mismatch.

suppressMessages(library(dynamicTreeCut))

EQ <- "test/equivalence"
DATADIR <- file.path(EQ, "data")
REFDIR <- file.path(EQ, "ref")
dir.create(DATADIR, showWarnings = FALSE, recursive = TRUE)
dir.create(REFDIR, showWarnings = FALSE, recursive = TRUE)

# This R build patches stats::dist to use N <- nrow(x), i.e. it treats *rows*
# as the objects, whereas canonical R uses columns. The existing generator
# handles that by transposing (generate_fixtures.R:182), so `X` below is always
# variables-by-objects and objdist() supplies the transpose. Only the resulting
# dendrogram crosses to Julia, so the convention cannot leak into the fixtures.
objdist <- function(X) stats::dist(t(X))

make_tree <- function(kind, n, seed) {
    set.seed(seed)
    D <- switch(kind,
        gaussian = {
            X <- matrix(rnorm(n * 12), 12, n)
            objdist(X)
        },
        chain = {
            # Comb: points march away from the origin, so single linkage joins
            # them in a long line and absorbed-leaf heights rise monotonically.
            x <- seq_len(n)
            objdist(rbind(x, rep(0, n)))
        },
        blobs = {
            # Separated blobs, optionally with stragglers beyond the last one.
            # Deep dips in the absorbed-height sequence are what deepSplit
            # hunts for, so this is the fixture that actually exercises it.
            nblk <- 6
            per <- max(2, n %/% nblk)
            X <- do.call(cbind, lapply(seq_len(nblk), function(b)
                matrix(rnorm(per * 12) + b * 8, 12, per)))
            if (ncol(X) < n)
                X <- cbind(X, matrix(rnorm((n - ncol(X)) * 12), 12, n - ncol(X)))
            objdist(X)
        },
        ties = {
            # Coarse integers: many exact distance collisions.
            X <- matrix(sample(0:4, 12 * n, replace = TRUE), 12, n)
            objdist(X)
        })
    hc <- hclust(D, method = "average")
    list(D = D, hc = hc)
}

FIXTURES <- list(
    list(name = "tc_gauss",  kind = "gaussian", n = 150, method = "average"),
    list(name = "tc_blobs",  kind = "blobs",    n = 180, method = "average"),
    list(name = "tc_chain",  kind = "chain",    n = 120, method = "single"),
    list(name = "tc_ties",   kind = "ties",     n = 100, method = "average"),
    list(name = "tc_ward",   kind = "gaussian", n = 160, method = "ward.D"),
    list(name = "tc_small",  kind = "blobs",    n = 40,  method = "average")
)

# Cut heights as a fraction of the tree's own height, so the same sweep spans
# singleton-dominated and single-branch extremes on every fixture. NULL is kept
# because it selects the internal 0.99 * max(height) default.
CUT_FRACS <- c(0.01, 0.02, 0.05, 0.10, 0.20, 0.40, 0.70, 2.0)
MINCLUSTER <- c(10L, 20L, 30L)
DEEPSPLIT <- list(FALSE, TRUE, 1L, 4L)

tagcut <- function(frac) gsub("\\.", "_", format(frac))
tagmcs <- function(m) gsub("\\.", "p", format(m))
tagds <- function(ds) if (is.logical(ds)) tolower(as.character(ds)) else as.character(ds)

# Every reference case is recorded in a manifest holding the *actual* cut height
# R used. Recomputing `frac * max(height)` on the Julia side would depend on
# format()-vs-string float round-tripping for the filename and on identical
# floating-point multiply, both of which are avoidable sources of false failure.
manifest <- list()

record <- function(kind, case, nm, mcs, cut, res, ds) {
    file <- paste0(case, ".csv")
    write.csv(data.frame(label = res), file.path(REFDIR, file), row.names = FALSE)
    manifest[[length(manifest) + 1L]] <<- data.frame(
        fixture = nm, kind = kind, minModuleSize = mcs,
        cutHeight = if (is.null(cut)) NA_real_ else cut,
        deepSplit = as.integer(ds),
        deepSplitIsLogical = as.integer(is.logical(ds)),
        file = file)
}

summaries <- character()
for (fx in FIXTURES) {
    nm <- fx$name
    tt <- make_tree(fx$kind, fx$n, 1000 + nchar(nm))
    hc <- tt$hc
    maxh <- max(hc$height)

    # row.names = FALSE everywhere: the Julia reader takes these files verbatim,
    # so a stray index column would be silently read as a data column.
    write.csv(hc$merge, file.path(REFDIR, sprintf("%s_merge.csv", nm)), row.names = FALSE)
    write.csv(hc$height, file.path(REFDIR, sprintf("%s_height.csv", nm)), row.names = FALSE)
    write.csv(hc$order, file.path(REFDIR, sprintf("%s_order.csv", nm)), row.names = FALSE)
    write.csv(as.matrix(tt$D), file.path(REFDIR, sprintf("%s_dist.csv", nm)), row.names = FALSE)

    nmod <- function(lbl) {
        lbl <- lbl[!is.na(lbl)]
        length(setdiff(unique(lbl), 0L))
    }

    for (mcs in MINCLUSTER) {
        for (frac in CUT_FRACS) {
            cut <- frac * maxh
            for (ds in DEEPSPLIT) {
                res <- tryCatch(
                    cutreeDynamicTree(hc, maxTreeHeight = cut, deepSplit = ds,
                                      minModuleSize = mcs),
                    error = function(e) rep(NA_integer_, fx$n))
                record("tree", sprintf("%s_tree_mcs%d_f%s_ds%s",
                                       nm, mcs, tagcut(frac), tagds(ds)),
                       nm, mcs, cut, res, ds)
            }
            # method="tree" through the dispatcher: its own default deepSplit is
            # FALSE, which is the path WGCNA's blockwiseModules actually takes.
            res <- tryCatch(
                cutreeDynamic(hc, cutHeight = cut, minClusterSize = mcs,
                              method = "tree"),
                error = function(e) rep(NA_integer_, fx$n))
            record("disp", sprintf("%s_disp_mcs%d_f%s", nm, mcs, tagcut(frac)),
                   nm, mcs, cut, res, FALSE)
        }
    }
    # Fractional minModuleSize. R keeps the argument as a plain number -- the
    # static-cut gate is `sort1 >= minsize1`, the refinement gate is
    # `module.size < minModuleSize`, and the attach size is `2 * minModuleSize`
    # -- so a fractional value is legal and lands between the neighbouring
    # integers. A port that narrowed the argument to an Integer would reject
    # these, and one that truncated them would pass every integer case above and
    # still be wrong. 2 and 2.5 are kept as a pair on purpose: they straddle the
    # first branch size that clears the gate, so rounding either way shows up.
    for (mcs in c(2, 2.5, 3.5, 4.5)) {
        for (frac in c(0.30, 0.55)) {
            cut <- frac * maxh
            res <- tryCatch(
                cutreeDynamicTree(hc, maxTreeHeight = cut, deepSplit = TRUE,
                                  minModuleSize = mcs),
                error = function(e) rep(NA_integer_, fx$n))
            record("tree", sprintf("%s_tree_mcsf%s_f%s_dsT",
                                   nm, tagmcs(mcs), tagcut(frac)),
                   nm, mcs, cut, res, TRUE)
        }
    }

    # cutHeight = NULL exercises the internal 0.99 * max(height) clamp.
    for (mcs in MINCLUSTER) {
        for (ds in DEEPSPLIT) {
            res <- tryCatch(cutreeDynamicTree(hc, maxTreeHeight = NULL, deepSplit = ds,
                                               minModuleSize = mcs),
                            error = function(e) rep(NA_integer_, fx$n))
            record("tree", sprintf("%s_tree_mcs%d_fnull_ds%s", nm, mcs, tagds(ds)),
                   nm, mcs, NULL, res, ds)
        }
    }

    # A single summarizing line so the sweep's coverage is visible without
    # listing several hundred reference files.
    cov <- vapply(CUT_FRACS, function(frac)
        nmod(cutreeDynamicTree(hc, maxTreeHeight = frac * maxh, deepSplit = TRUE,
                               minModuleSize = 20L)), integer(1))
    summaries <- c(summaries,
                   sprintf("%-10s n=%3d maxh=%8.3f  modules at cutFrac=%s : %s",
                           nm, fx$n, maxh,
                           paste(tagcut(CUT_FRACS), collapse = ","),
                           paste(cov, collapse = ",")))
}

mf <- do.call(rbind, manifest)
mf$fixture <- factor(mf$fixture, levels = vapply(FIXTURES, `[[`, "", "name"))
mf <- mf[order(mf$fixture, mf$kind, mf$minModuleSize, mf$cutHeight, mf$deepSplit), ]
write.csv(mf, file.path(REFDIR, "treecut_manifest.csv"), row.names = FALSE)
cat(sprintf("manifest rows: %d\n", nrow(mf)))
cat(summaries, sep = "\n")
cat("\ntreecut fixtures written\n")
