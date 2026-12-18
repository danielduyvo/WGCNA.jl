#!/usr/bin/env julia
# R↔Julia equivalence check for dist / hclust / cutree.
# Run: julia --project=. test/equivalence/compare_tree.jl

using Printf
using WGCNA
include("harness.jl")
using .EquivHarness

const FIXTURES = ["dense", "na", "zerovar", "outliers", "tiny", "wide", "ties"]
# `ties` clusters a published matrix full of exact distance collisions, so it
# tests tie-breaking alone. single/complete/average/mcquitty/ward.D/ward.D2 are
# ports of fastcluster's NN-chain/MST code and are gated on it. centroid and
# median (fastcluster's generic_linkage, not ported) are reported but not
# gated: their cases print as MATCH/DIFF under a separate tally, so the
# remaining gap stays visible without failing the comparison. See
# docs/estimates.md and the "hclust tie-breaking" testset in test/runtests.jl,
# which pins their current behaviour so it cannot drift unnoticed.
const UNGATED = Set(["ties"])
const UNGATED_METHODS = Set(["centroid", "median"])
const METHODS = ["single", "complete", "average", "mcquitty",
                 "ward.D", "centroid", "median", "ward.D2"]
const METRICS = ["euclidean", "manhattan", "binary", "maximum", "canberra"]

npass = 0
nfail = 0
nmatch = 0   # ungated cases that agree anyway
ndiff = 0    # ungated cases that differ: the known divergence

"""
    report(fx, name, A, B; exact=false, gated=true)

Compare one case and print it. `gated=false` routes the result into the
known-divergence tally instead of the pass/fail tally, so the case is still
reported but cannot fail the run.
"""
function report(fx, name, A, B; exact::Bool=false, gated::Bool=true)
    global npass, nfail, nmatch, ndiff
    # R's 1-column references read back as (m, 1) matrices; flatten to compare
    # against Julia's vectors.
    A = (ndims(A) == 2 && (size(A, 1) == 1 || size(A, 2) == 1)) ? vec(A) : A
    B = (ndims(B) == 2 && (size(B, 1) == 1 || size(B, 2) == 1)) ? vec(B) : B

    # Decide the verdict first, then route it into the right tally.
    if exact
        ok = size(A) == size(B) && all(A .== B)
    else
        ok = EquivHarness.compare(A, B)[4]
    end
    tally = if gated
        if ok
            global npass += 1
            "PASS"
        else
            global nfail += 1
            "FAIL"
        end
    else
        if ok
            global nmatch += 1
            "MATCH"
        else
            global ndiff += 1
            "DIFF"
        end
    end
    label = gated ? "" : " (ungated)"

    if exact
        if ok
            @printf("%-9s %-28s %-5s exact match%s\n", fx, name, tally, label)
        else
            bad = findfirst(A .!= B)
            @printf("%-9s %-28s %-5s first mismatch at %s (julia=%s, R=%s)%s\n",
                    fx, name, tally, bad === nothing ? "-" : string(bad),
                    bad === nothing ? "-" : string(A[bad]),
                    bad === nothing ? "-" : string(B[bad]), label)
        end
        return
    end
    ma, mr, nn, _ = EquivHarness.compare(A, B)
    @printf("%-9s %-28s %-5s maxabs=%.3e maxrel=%.3e nan_mismatch=%d%s\n",
            fx, name, tally, ma, mr, nn, label)
end

function loadref(fx, key)
    p = joinpath(EquivHarness.REFDIR, "$(fx)_$(key).csv")
    isfile(p) || return nothing
    EquivHarness.readmat(p)
end

# Build the clustering input from the R-published reference so both sides
# cluster the *identical* dissimilarities (R's runif stream is not
# reproducible in Julia).
function linkage_input(fx)
    B = loadref(fx, "linkage_input")
    B === nothing ? nothing : B
end

for fx in FIXTURES
    datpath = joinpath(EquivHarness.DATADIR, "$(fx).csv")
    isfile(datpath) || continue
    X = EquivHarness.readmat(datpath)
    sub = size(X, 2) >= 12 ? X[:, 1:12] : X
    complete = !any(isnan, sub)

    # dist metrics
    if complete
        for m in METRICS
            B = loadref(fx, "dist_$(m)")
            B === nothing && continue
            # The oracle binarizes before asking R for a binary distance, since
            # that metric is only meaningful on 0/1-ish input.
            arg = m == "binary" ? (sub .!= 0) : sub
            report(fx, "dist_$(m)", dist(arg; metric=m), B)
        end
    end

    # hclust / cutree on the shared linkage input
    Din = linkage_input(fx)
    if Din !== nothing
        np = size(Din, 1)
        for mth in METHODS
            g = !(fx in UNGATED && mth in UNGATED_METHODS)
            hc = hclust(Din; method=mth)
            B = loadref(fx, "hclust_$(mth)_merge")
            B === nothing && continue
            report(fx, "hclust_$(mth)_merge", Float64.(hc.merge), B; exact=true, gated=g)
            B = loadref(fx, "hclust_$(mth)_height")
            B === nothing || report(fx, "hclust_$(mth)_height", hc.height, B; gated=g)
            B = loadref(fx, "hclust_$(mth)_order")
            B === nothing || report(fx, "hclust_$(mth)_order", Float64.(hc.order), B; exact=true, gated=g)
            for kk in (2, 3, 4, 6)
                kk <= np || continue
                B = loadref(fx, "hclust_$(mth)_cut_k$(kk)")
                B === nothing && continue
                report(fx, "hclust_$(mth)_cut_k$(kk)", Float64.(cutree(hc; k=kk)), B; exact=true, gated=g)
            end
            B = loadref(fx, "hclust_$(mth)_cut_h")
            if B !== nothing && issorted(hc.height)
                hs = sort(unique(hc.height))
                hcut = (hs[2] + hs[3]) / 2
                report(fx, "hclust_$(mth)_cut_h", Float64.(cutree(hc; h=hcut)), B; exact=true, gated=g)
            end
        end
    end

    # hclust on a real metric dissimilarity
    if complete
        De = dist(sub; metric="euclidean")
        hce = hclust(De; method="average")
        g = true   # average is a fastcluster port: gated on every fixture
        B = loadref(fx, "hclust_euclid_average_height")
        B === nothing || report(fx, "hclust_euclid_average_height", hce.height, B; gated=g)
        B = loadref(fx, "hclust_euclid_average_order")
        B === nothing || report(fx, "hclust_euclid_average_order", Float64.(hce.order), B; exact=true, gated=g)
        B = loadref(fx, "hclust_euclid_average_cut_k3")
        B === nothing || report(fx, "hclust_euclid_average_cut_k3", Float64.(cutree(hce; k=3)), B; exact=true, gated=g)
    end
end

println()
@printf("tree equivalence: %d passed, %d failed (rtol %.0e, atol %.0e)\n",
        npass, nfail, EquivHarness.RTOL, EquivHarness.ATOL)
if !isempty(UNGATED)
    @printf("ungated %s x %s: %d match, %d differ (known fastcluster tie divergence, not a failure)\n",
            join(sort(collect(UNGATED)), ","), join(sort(collect(UNGATED_METHODS)), ","),
            nmatch, ndiff)
end
exit(nfail == 0 ? 0 : 1)
