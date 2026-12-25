# Dynamic tree cutting: a port of the `dynamicTreeCut` R package (1.63.1) that
# WGCNA 1.74 hard-depends on (`DESCRIPTION`: `Depends: dynamicTreeCut (>= 1.62)`).
# `blockwiseModules` and `hierarchicalConsensusModules` both call
# `cutreeDynamic` to turn a dendrogram into module labels, so this is on the
# critical path of module detection, not an optional extra.
#
# The oracle is the R source itself. The R function names are carried over in
# comments so the two can be read side by side:
#
#   cutreeDynamic        -> cutreeDynamic
#   cutreeDynamicTree    -> cutree_dynamic_tree
#   cutreeHybrid         -> cutree_hybrid            (method = "hybrid")
#   .cutTreeStatic       -> _cut_tree_static
#   .locateCluster       -> _locate_cluster
#   .processIndividualCluster -> _process_individual_cluster
#   .assignModuleNumber  -> _assign_module_number
#   .shiftSequence       -> _shift_sequence
#   .runlengthSign       -> _runlength_sign
#
# R indexes from 1 everywhere and this code follows suit, so the arithmetic
# transfers literally rather than being silently reinterpreted.

import LinearAlgebra: diag

# R tests `deepSplit == FALSE`, and R's `==` coerces `FALSE` to `0`, so numeric
# `0` disables deep splitting just as `FALSE` does. A bare `deepSplit === false`
# would disagree with R for the `deepSplit = 0` spelling, which is a natural way
# to write the default for `method = "tree"`.
function _r_is_false(x)
    x === false && return true
    x isa Real && return iszero(x)
    throw(ArgumentError("deepSplit must be a logical or a number, got $(typeof(x))"))
end

# ---------------------------------------------------------------------------
# small shared helpers
# ---------------------------------------------------------------------------

# R: `sort1 = -sort(-table(labelpred))`, then `modulename = as.numeric(names(sort1))`.
#
# `table()` yields one entry per distinct value in *increasing* value order, and
# `sort` is stable, so values with equal counts come out in increasing value
# order. Reproducing that tie order matters: it is what decides which label gets
# module number 1, and therefore what the returned label vector looks like.
function _labels_by_desc_count(labelpred::AbstractVector{<:Integer})
    counts = Dict{Int,Int}()
    for v in labelpred
        counts[v] = get(counts, v, 0) + 1
    end
    labs = sort!(collect(keys(counts)))                       # increasing value order
    perm = sortperm([-counts[l] for l in labs]; alg=MergeSort) # stable => ties keep value order
    return labs[perm], [counts[l] for l in labs[perm]]
end

# R: `.shiftSequence(mysequence, delta)`. Shifting by -1, which is the only
# direction used, moves everything one place left and repeats the final element,
# i.e. `out[i] = x[i+1]` with `out[n] = x[n]`.
function _shift_sequence(x::AbstractVector, delta::Int)
    n = length(x)
    delta > 0 && return vcat(x[1:delta], x[1:(n - delta)])
    p = -delta
    return vcat(x[(p + 1):n], x[(n - p + 1):n])
end

# R: `.runlengthSign(mysequence, leftOrright, mysign)`. Counts how many leading
# elements fail the sign test after optionally reversing, which is how
# `.processIndividualCluster` measures the length of a descending tail.
function _runlength_sign(x::AbstractVector, leftOrright::Int, mysign::Int)
    pseq = leftOrright < 0 ? reverse(x) : collect(x)
    nz = mysign < 0 ? (pseq .> 0) : (pseq .< 0)
    idx = findfirst(nz)
    return idx === nothing ? 0 : idx - 1
end

# ---------------------------------------------------------------------------
# .cutTreeStatic
# ---------------------------------------------------------------------------

# Cut the tree at a fixed height, keep the branches at least `minsize1` long,
# and relabel them 1..no_modules by descending size. Everything else is -1.
function _cut_tree_static(hc::HclustResult, heightcutoff::Float64, minsize1::Real)
    labelpred = cutree(hc; h=heightcutoff)
    modulename, counts = _labels_by_desc_count(labelpred)
    no_modules = count(>=(minsize1), counts)
    colorhelp = fill(-1, length(labelpred))
    for i in 1:no_modules
        colorhelp[labelpred .== modulename[i]] .= i
    end
    return colorhelp
end

# ---------------------------------------------------------------------------
# .locateCluster
# ---------------------------------------------------------------------------

# Turn a per-leaf label vector into the half-open index ranges of its maximal
# runs of equal non-zero label, in leaf order. Returns `nothing` when there are
# none, mirroring R's `NULL`.
function _locate_cluster(clusterlabels::AbstractVector{<:Integer})
    n = length(clusterlabels)
    shifted = vcat(clusterlabels[1], clusterlabels[1:(n - 1)])
    labeldiff = abs.(clusterlabels .- shifted)
    # The ends of the vector have no neighbour to differ from, so a non-zero
    # label there is forced to count as a boundary.
    clusterlabels[1] > 0 && (labeldiff[1] = 1)
    clusterlabels[n] > 0 && (labeldiff[n] = 1)
    flagpoints = findall(>(0), labeldiff)
    isempty(flagpoints) && return nothing
    # R's `1:(no.points-1)` would walk off the end for a single boundary; treat
    # that as "no complete run", which is the only sensible reading.
    length(flagpoints) < 2 && return nothing

    rows = Tuple{Int,Int}[]
    for i in 1:(length(flagpoints) - 1)
        idx = flagpoints[i]
        clusterlabels[idx] > 0 || continue
        if flagpoints[i + 1] == n
            push!(rows, (idx, flagpoints[i + 1]))
            break
        end
        push!(rows, (idx, flagpoints[i + 1] - 1))
    end
    return isempty(rows) ? nothing : rows
end

# ---------------------------------------------------------------------------
# .assignModuleNumber
# ---------------------------------------------------------------------------

# Relabel the surviving modules 1..no_modules by descending size, dropping any
# below `minsize1`. Unlike `.cutTreeStatic` the untouched leaves are 0, not -1.
function _assign_module_number(labelpred::AbstractVector{<:Integer}, minsize1::Real)
    modulename, counts = _labels_by_desc_count(labelpred[labelpred .> 0])
    no_modules = count(>=(minsize1), counts)
    colorhelp = zeros(Int, length(labelpred))
    for i in 1:no_modules
        colorhelp[labelpred .== modulename[i]] .= i
    end
    return colorhelp
end

# ---------------------------------------------------------------------------
# .processIndividualCluster
# ---------------------------------------------------------------------------

# Deep-split one already-identified cluster, expressed as a per-leaf table whose
# second column is the height at which each leaf was absorbed.
#
# `CH` is (n x 3): absorbed-height bookkeeping, height, and the static label.
# Only column 2 is read, but the recursion passes the whole table through, so it
# is carried whole to keep the port literal.
#
# `useMean` picks the comparison height: 0 = mean, 1 = midpoint toward the max,
# -1 = midpoint toward the min. It is also the recursion's termination guard --
# R escalates 0 -> 1 -> -1 and stops, so the depth is bounded at three.
function _process_individual_cluster(CH::Matrix{Float64}, cminModuleSize::Real,
                                     cminAttachModuleSize::Real,
                                     minTailRunlength::Int, useMean::Int)
    no_cnodes = size(CH, 1)
    h = view(CH, :, 2)
    cmeanhei = mean(h)
    comphei = useMean == 1  ? (cmeanhei + maximum(h)) / 2 :
              useMean == -1 ? (cmeanhei + minimum(h)) / 2 : cmeanhei

    heidiff = h .- comphei
    heidiff_shift = _shift_sequence(heidiff, -1)
    # A cut sits at a local minimum: currently below the comparison height and
    # about to rise above it. The two ends are cuts by construction.
    cuts_bool = (heidiff .< 0) .& (heidiff_shift .> 0)
    cuts_bool[1] = true
    cuts_bool[no_cnodes] = true

    if count(cuts_bool) == 2
        # Nothing to split at this comparison height. R escalates to a more
        # aggressive threshold before giving up, which is what lets a cluster
        # with a single dip still be found.
        return useMean == 0  ? _process_individual_cluster(CH, cminModuleSize, cminAttachModuleSize, minTailRunlength, 1) :
               useMean == 1  ? _process_individual_cluster(CH, cminModuleSize, cminAttachModuleSize, minTailRunlength, -1) :
               [(1, no_cnodes)]
    end

    cutindex = findall(cuts_bool)
    no_cutps = length(cutindex)
    cuts_bool2 = copy(cuts_bool)
    for i in 2:(no_cutps - 1)
        runlen = _runlength_sign(heidiff[(cutindex[i - 1] + 1):cutindex[i]], -1, -1)
        # A dip narrower than minTailRunlength is noise, not a sub-cluster.
        runlen < minTailRunlength && (cuts_bool2[cutindex[i]] = false)
    end

    # Drop boundaries whose right-hand branch is both lower than the branch to
    # its left and too small to stand on its own -- i.e. it should have been
    # absorbed rather than split off. Walks left to right, so removing a
    # boundary exposes the next candidate on the following turn.
    if count(cuts_bool2) > 3
        curj = 2
        while true
            cutindex2 = findall(cuts_bool2)
            curj > length(cutindex2) - 1 && break
            pre_sdx, pre_edx = cutindex2[curj - 1] + 1, cutindex2[curj]
            cur_sdx, cur_edx = cutindex2[curj] + 1, cutindex2[curj + 1]
            pre_hei = mean(h[pre_sdx:pre_edx])
            cur_hei = mean(h[cur_sdx:cur_edx])
            if cur_hei < pre_hei && (cur_edx - cur_sdx + 1) < cminAttachModuleSize
                cuts_bool2[cutindex2[curj]] = false
            else
                curj += 1
            end
        end
    end

    # A trailing branch smaller than the minimum module size is not a module.
    cutindex2 = findall(cuts_bool2)
    if length(cutindex2) > 2 &&
       (cutindex2[end] - cutindex2[end - 1] + 1) < cminModuleSize
        cuts_bool2[cutindex2[end - 1]] = false
    end

    # Boundaries are inclusive starts; the sub-clusters are the spans between
    # consecutive ones, hence the +/-1 shift.
    cutindex2 = findall(cuts_bool2)
    cutindex2[1] -= 1
    no_cutps2 = length(cutindex2)
    new_clupos = no_cutps2 > 2 ?
        [(cutindex2[k] + 1, cutindex2[k + 1]) for k in 1:(no_cutps2 - 1)] :
        [(1, no_cnodes)]

    # A single surviving span means the split did not actually separate
    # anything; escalate as above rather than reporting a no-op split.
    if length(new_clupos) == 1
        if useMean == 0
            new_clupos = _process_individual_cluster(CH, cminModuleSize, cminAttachModuleSize, minTailRunlength, 1)
        elseif useMean == 1
            new_clupos = _process_individual_cluster(CH, cminModuleSize, cminAttachModuleSize, minTailRunlength, -1)
        end
    end
    return new_clupos
end

# ---------------------------------------------------------------------------
# cutreeDynamicTree
# ---------------------------------------------------------------------------

# `method = "tree"`: static cut, then repeatedly deep-split each surviving
# branch until the number of branches stops changing (or `deepSplit` is off).
function cutree_dynamic_tree(hc::HclustResult, maxTreeHeight::Union{Real,Nothing},
                             deepSplit, minModuleSize::Real)
    n = length(hc.order)
    # R's cutree() rejects a merge matrix with no rows, so a single-leaf
    # "dendrogram" is an error there rather than a degenerate result.
    n >= 2 || throw(ArgumentError(
        "cutreeDynamicTree needs at least 2 leaves, got $n"))
    minModuleSize >= 1 || throw(ArgumentError(
        "minModuleSize must be at least 1, got $minModuleSize"))
    maxhei = maximum(hc.height)
    heightcutoff = if maxTreeHeight === nothing || Float64(maxTreeHeight) > maxhei
        0.99 * maxhei
    else
        Float64(maxTreeHeight)
    end
    static_cut = _cut_tree_static(hc, heightcutoff, minModuleSize)

    # For each leaf, the height at which it was absorbed, in dendrogram order.
    # R builds this by sorting both merge columns together by child code and
    # reversing the leaf block; the child codes are all distinct, so that
    # reduces to "leaf i, height of the merge that consumed it".
    allcodes = vcat(hc.merge[:, 1], hc.merge[:, 2])
    allheights = repeat(hc.height, 2)
    ord = sortperm(allcodes; alg=MergeSort)
    demdrohei = zeros(Float64, n, 3)
    for i in 1:n
        r = ord[n - i + 1]
        demdrohei[i, 1] = -allcodes[r]
        demdrohei[i, 2] = allheights[r]
    end
    demdrohei[:, 3] = static_cut
    demdrohei = demdrohei[hc.order, :]

    # R indexes the third column as `as.integer(staticCutCluster)`; the Julia
    # matrix is Float64, so narrow it rather than loosening the signature.
    clupos = _locate_cluster(Int.(view(demdrohei, :, 3)))
    clupos === nothing && return zeros(Int, n)

    # `fld` on a Real truncates toward zero, which is what R's integer
    # division would have done had it used one; see the note on
    # `minTailRunlength` below.
    minTailRunlength = trunc(Int, minModuleSize / 3) + 1
    attach = 2 * minModuleSize
    deep = !_r_is_false(deepSplit)

    # Refinement loop: split every branch, and if that produced a different
    # number of branches, go round again on the new set. `clupos` is rebuilt
    # from `static_clupos` each pass, so the loop is a fixed point search.
    static_clupos = clupos
    while true
        clupos = Tuple{Int,Int}[]
        for (sdx, edx) in static_clupos
            sub = demdrohei[sdx:edx, :]
            sub[:, 1] .-= sdx - 1
            iclupos = _process_individual_cluster(sub, minModuleSize, attach,
                                                  minTailRunlength, 0)
            for (a, b) in iclupos
                push!(clupos, (a + sdx - 1, b + sdx - 1))
            end
        end
        deep || break
        length(clupos) == length(static_clupos) && break
        static_clupos = clupos
    end

    module_assign = zeros(Int, n)
    module_cnt = 1
    for (sdx, edx) in clupos
        (edx - sdx + 1) < minModuleSize && continue
        @views module_assign[sdx:edx] .= module_cnt
        module_cnt += 1
    end
    reduced_order = _assign_module_number(module_assign, minModuleSize)
    # Undo the dendrogram-order permutation applied above.
    return reduced_order[sortperm(hc.order; alg=MergeSort)]
end

# ---------------------------------------------------------------------------
# public entry points
# ---------------------------------------------------------------------------

"""
    cutreeDynamicTree(dendro::HclustResult; maxTreeHeight=1, deepSplit=true,
                      minModuleSize=50) -> Vector{Int}

Dynamic tree cutting restricted to the static-pruning stage, i.e. R's
`cutreeDynamicTree`. `dendro` is the `HclustResult` returned by [`hclust`](@ref),
which is exactly the `hclust` object `dynamicTreeCut` expects. It must have at
least two leaves, as R's `cutree` rejects a one-row merge matrix.

The tree is first cut flat at `maxTreeHeight`, or at `0.99 * maximum(height)` if
`maxTreeHeight` is `nothing` or above the tree. Every branch at least
`minModuleSize` long becomes a seed. Each seed is then recursively split
wherever its absorbed-leaf heights dip below a comparison height, subject to a
minimum tail length, a minimum module size, and a rule that a branch which is
both lower than and much smaller than the branch to its left is absorbed rather
than split off. With `deepSplit=true` the split-and-recheck repeats until the
branch count is stable; the comparison height escalates mean -> midpoint-toward-
max -> midpoint-toward-min, so the recursion is bounded at three levels.

`deepSplit` follows R's `deepSplit == FALSE` test, so `false` and `0` both mean
off and any other number means on.

Returns one module number per leaf, `0` for leaves in no module. Modules are
numbered by descending size, ties broken by ascending label value, matching R.

One deliberate divergence: R raises "incorrect number of dimensions" from
`.processIndividualCluster` when `minModuleSize = 1` produces singleton branches,
whereas this returns a valid labelling. `minModuleSize = 1` is not a meaningful
setting -- every leaf becomes its own module -- and WGCNA never uses it.

Complexity: O(n) per split pass over O(n) leaves, so O(n^2) worst case, and
O(n) memory.
"""
function cutreeDynamicTree(dendro::HclustResult;
                           maxTreeHeight::Union{Real,Nothing}=1,
                           deepSplit=true,
                           minModuleSize::Real=50)
    return cutree_dynamic_tree(dendro, maxTreeHeight, deepSplit, minModuleSize)
end

# ---------------------------------------------------------------------------
# method = "hybrid": cutreeHybrid
# ---------------------------------------------------------------------------

# R: `defMCS` / `defMG`, the ladder of core-scatter tolerances indexed by the
# deepSplit setting. `defMG` is the matching gap ladder, three quarters of the
# complementary scatter.
const _DEFMCS = (0.64, 0.73, 0.82, 0.91, 0.95)
const _DEFMG = ((1.0 - _DEFMCS[1]) * 3 / 4, (1.0 - _DEFMCS[2]) * 3 / 4,
                (1.0 - _DEFMCS[3]) * 3 / 4, (1.0 - _DEFMCS[4]) * 3 / 4,
                (1.0 - _DEFMCS[5]) * 3 / 4)
const _NSPLITDEFAULTS = 5

# R: `rank(x, ties.method = "first")`. Ranks run 1..n from the smallest value up,
# and tied values are separated by *position*, not collapsed to their mean. The
# two-line `small`/`large` selection in the merge loop is decided by these ranks,
# so the tie rule is load-bearing whenever two branches are exactly equal in
# size. A stable sort assigns exactly these ranks: the k-th member of a tied
# group is the k-th by index.
function _rank_first(x::AbstractVector{<:Real})
    n = length(x)
    r = Vector{Int}(undef, n)
    for (k, i) in enumerate(sortperm(x; alg=MergeSort))
        r[i] = k
    end
    return r
end

# R: `.interpolate(data, index)`. Clamps outside the ladder and linearly
# interpolates inside it.
function _interpolate(data::NTuple{N,Float64}, index::Real) where {N}
    i = round(Int, index)
    i < 1 && return data[1]
    i >= N && return data[N]
    r = index - i
    return data[i] * (1 - r) + data[i + 1] * r
end

# R: `.CoreSize(BranchSize, minClusterSize)`. A branch's core is roughly half its
# minimum size, inflated by the square root of the excess.
function _core_size(branchsize::Int, minclustersize::Real)
    base = minclustersize / 2 + 1
    base < branchsize || return branchsize
    return trunc(Int, base + sqrt(branchsize - base))
end

# R: `mean(colSums(distM[Core, Core]) / (coresize - 1))`, the average distance
# from a core member to the rest of its core. This is the "core scatter" the
# merge criteria compare against `maxAbsCoreScatter`. Note it divides by
# `coresize - 1`, not by `coresize`, and includes the zero diagonal.
function _core_scatter_of(distM::AbstractMatrix{Float64}, sngs::AbstractVector{Int},
                          minclustersize::Real)
    coresize = _core_size(length(sngs), minclustersize)
    core = sngs[1:coresize]
    sub = @view distM[core, core]
    return sum(sum(sub; dims=1)) / (coresize * (coresize - 1))
end

# R: `table(x)` / the levels of `factor(x)`: the distinct values of `g` in
# increasing order and how many entries each takes. Both the PAM stage and the
# final size ranking index by level *position*, not by value, so the ordering
# here is load-bearing.
function _group_counts(g::AbstractVector{<:Integer})
    levs = sort!(unique(g))
    counts = zeros(Int, length(levs))
    for gi in g
        counts[searchsortedfirst(levs, gi)] += 1
    end
    return levs, counts
end

# R: `tapply(x, factor(f), mean)`, i.e. the mean of `x` within each distinct
# value of `f`, with the groups returned in increasing value order and the group
# labels alongside. The PAM stage picks the nearest cluster by
# `which.min(tapply(...))`, so both the ordering and the tie-breaking of these
# group means are observable in the output.
function _group_means(x::AbstractVector{<:Real}, g::AbstractVector{<:Integer})
    levs, counts = _group_counts(g)
    sums = zeros(Float64, length(levs))
    for (i, gi) in pairs(g)
        sums[searchsortedfirst(levs, gi)] += x[i]
    end
    return levs, sums ./ counts
end

# One branch of the merge tree. R keeps a `branch` list of equal-length vectors
# preallocated to `nMergeBelowCut` and grows entries with a chunked `extender`;
# a growable Julia vector per field is equivalent without the padding. Note R's
# padding is invisible: it assigns through the padded vector in
# `onBranch[branch.singletons[[small]]] = large`, and R silently drops the zero
# padding indices, so the effect is exactly `1:nSingletons`.
mutable struct _HybridBranch
    isBasic::Bool
    isTopBasic::Bool
    failSize::Bool
    size::Int
    nMerge::Int
    nSingletons::Int
    nBasicClusters::Int
    mergedInto::Int
    attachHeight::Float64              # NaN until R's NA is overwritten
    singletons::Vector{Int}
    basicClusters::Vector{Int}
    mergingHeights::Vector{Float64}
    singletonHeights::Vector{Float64}
end

_HybridBranch() =
    _HybridBranch(true, true, false, 2, 1, 2, 0, 0, NaN, Int[], Int[], Float64[], Float64[])

"""
    cutree_hybrid(dendro::HclustResult, distM::AbstractMatrix; kwargs...)

Port of `dynamicTreeCut:::cutreeHybrid`, the engine behind
`cutreeDynamic(method = "hybrid")` and therefore the default that WGCNA's
`blockwiseModules` uses.

Walks the merge tree once, maintaining *branches*: a basic branch is one that has
never been split, and holds its members in singleton-absorption order, which is
what makes "the first `k` members of a branch" meaningful as a core. At each
merge of two existing branches the smaller is merged into the larger unless one
of five criteria says otherwise: it is basic, it is at least `minClusterSize`,
its core scatter is under `maxAbsCoreScatter`, the gap between the merge height
and that scatter is over `minAbsGap`, and the merge is above `minAbsSplitHeight`.
When a merge is refused the two branches are remembered as a composite, and
surviving branches that pass the scatter and size tests become modules. A final
PAM stage hands leftover and failed-size objects to the nearest module, bounded
by that module's diameter or by `maxPamDist`.

`distM` is indexed by *object* position, the same order `dendro.merge` uses for
its leaf codes, so it lines up with a dissimilarity matrix over the original
objects rather than with dendrogram order.

`deepSplit` selects a rung on the core-scatter ladder (see [`_DEFMCS`](@ref)):
`1` is WGCNA's default, `FALSE` is the most permissive, and `TRUE` is the
strictest. Unlike the tree method this is a number rather than a switch.

Returns a named tuple with the module labels plus the `cores`, `smallLabels` and
`onBranch` bookkeeping that `cutreeHybrid` also returns.
"""
function cutree_hybrid(dendro::HclustResult, distM::AbstractMatrix{<:Real};
                       cutHeight::Union{Real,Nothing}=nothing,
                       minClusterSize::Real=20,
                       deepSplit=1,
                       maxCoreScatter::Union{Real,Nothing}=nothing,
                       minGap::Union{Real,Nothing}=nothing,
                       maxAbsCoreScatter::Union{Real,Nothing}=nothing,
                       minAbsGap::Union{Real,Nothing}=nothing,
                       minSplitHeight::Union{Real,Nothing}=nothing,
                       minAbsSplitHeight::Union{Real,Nothing}=nothing,
                       externalBranchSplitFnc=(),
                       minExternalSplit=(),
                       externalSplitOptions=(),
                       externalSplitFncNeedsDistance=(),
                       assumeSimpleExternalSpecification::Bool=true,
                       pamStage::Bool=true,
                       pamRespectsDendro::Bool=true,
                       useMedoids::Bool=false,
                       maxPamDist::Union{Real,Nothing}=nothing,
                       respectSmallClusters::Bool=true)
    merge = dendro.merge
    height = dendro.height
    nmerge = length(height)
    nmerge < 1 && throw(ArgumentError(
        "The given dendrogram is suspicious: number of merges is zero."))
    npoints = nmerge + 1
    if size(distM) != (npoints, npoints)
        throw(ArgumentError("distM has incorrect dimensions: expected " *
                            "$(npoints)x$(npoints), got " *
                            "$(size(distM, 1))x$(size(distM, 2))."))
    end
    # R uses minClusterSize as a plain number throughout -- `minClusterSize/2 + 1`
    # in `.CoreSize` and `branch.size < minClusterSize` in the score vector are
    # both float operations -- so a fractional value is legal and lands between
    # the neighbouring integers. Narrowing to Int here would reject inputs R
    # accepts and would change which branches clear the size gate.
    #
    # A negative size is the one deliberate divergence: R does not check for it,
    # and instead dies later inside `if (NaN > maxAbsCoreScatter)` with
    # "missing value where TRUE/FALSE needed" once the core size goes to zero.
    # Failing at the argument is the same verdict with a message that says which
    # argument is wrong.
    (minClusterSize >= 0) || throw(ArgumentError(
        "minClusterSize must be non-negative, got $minClusterSize"))
    mcs = Float64(minClusterSize)
    # R zeroes the diagonal of the caller's matrix in place. Here a copy is made if
    # that is needed; a matrix that is ready to use is only read.
    Dd = iszero(diag(distM)) ? convert(Matrix{Float64}, distM) :
         (M = Matrix{Float64}(distM); for i in axes(M, 1); M[i, i] = 0.0; end; M)

    # R: refQuantile = 0.05, refMerge = max(1, round(nMerge * refQuantile)).
    refmerge = max(1, round(Int, 0.05 * nmerge))
    refheight = height[refmerge]
    maxheight = maximum(height)

    if cutHeight === nothing
        cutHeight = 0.99 * (maxheight - refheight) + refheight
    elseif cutHeight > maxheight
        cutHeight = maxheight
    end
    ch = Float64(cutHeight)
    mpd = maxPamDist === nothing ? ch : Float64(maxPamDist)

    nmergebelowcut = count(h -> h <= ch, height)
    # R returns early, before any branch is built.
    if nmergebelowcut < mcs
        return (labels=zeros(Int, npoints), cores=zeros(Int, npoints),
                smallLabels=zeros(Int, npoints), onBranch=zeros(Int, npoints),
                nBranches=0, RootBranch=0, isCluster=falses(0),
                cutHeight=ch, maxCoreScatter=NaN, minGap=NaN,
                maxAbsCoreScatter=NaN, minAbsGap=NaN, nMergesBelowCut=nmergebelowcut)
    end

    # R: `if (is.logical(deepSplit)) deepSplit = as.integer(deepSplit) * 3`, then
    # `deepSplit = deepSplit + 1`. A logical FALSE/TRUE lands on rungs 1 and 4; a
    # number is used as a rung position directly and shifted by one.
    #
    # The rung is a *continuous* position, not an index: R range-checks the
    # shifted value and then feeds it to `.interpolate`, which interpolates
    # linearly and clamps at both ends. So `deepSplit = 1.5` is legal and lands
    # halfway between the first and second default thresholds. Truncating to an
    # integer here would silently pick a different threshold for every fractional
    # input, so the shift and the range check both stay in floating point.
    ds = deepSplit isa Bool ? (deepSplit ? 3.0 : 0.0) : Float64(deepSplit)
    ds += 1
    (1 <= ds <= _NSPLITDEFAULTS) || throw(ArgumentError(
        # R builds this with paste(), which puts a space before the closing paren.
        "Parameter deepSplit (value $ds ) out of range: allowable range is 0 " *
        "through $(_NSPLITDEFAULTS - 1)"))

    mcscore = maxCoreScatter === nothing ? _interpolate(_DEFMCS, ds) : Float64(maxCoreScatter)
    mg = minGap === nothing ? _interpolate(_DEFMG, ds) : Float64(minGap)
    macs = maxAbsCoreScatter === nothing ? refheight + mcscore * (ch - refheight) :
            Float64(maxAbsCoreScatter)
    mag = minAbsGap === nothing ? mg * (ch - refheight) : Float64(minAbsGap)
    msh = minSplitHeight === nothing ? 0.0 : Float64(minSplitHeight)
    mash = minAbsSplitHeight === nothing ? refheight + msh * (ch - refheight) :
            Float64(minAbsSplitHeight)

    extf = collect(externalBranchSplitFnc)
    nexts = collect(minExternalSplit)
    nextext = length(extf)
    if nextext > 0 && length(nexts) < 1
        throw(ArgumentError("'minExternalBranchSplit' must be given."))
    end
    # R indexes `externalSplitOptions[[es]]` while grafting on `tree` and
    # `dissimMat`, so a list shorter than the criteria is a subscript-out-of-bounds
    # deep inside the setup rather than anything the caller can act on. Check the
    # two lengths up front, where the message can name the argument.
    nextext > 0 && length(nexts) < nextext && throw(ArgumentError(
        "'minExternalSplit' has $(length(nexts)) entries for $nextext " *
        "external split criteria."))
    nextopts = collect(externalSplitOptions)
    if nextext > 0 && !(assumeSimpleExternalSpecification && nextext == 1) &&
       length(nextopts) < nextext
        throw(ArgumentError(
            "'externalSplitOptions' has $(length(nextopts)) entries for " *
            "$nextext external split criteria."))
    end
    extopts = if assumeSimpleExternalSpecification && nextext == 1
        Any[externalSplitOptions]
    else
        Any[e for e in externalSplitOptions]
    end
    extneeds = collect(externalSplitFncNeedsDistance)

    # R: `do.call(externalBranchSplitFnc[[es]], c(args, list(branch1=..., branch2=...)))`
    # where `args` is the per-criterion option list with `$tree` and (unless
    # the criterion opts out) `$dissimMat` grafted on beforehand. Because
    # `do.call` dispatches on names, the callback is reached entirely through its
    # parameter names: `tree` is always available, `dissimMat` only when the
    # criterion wants distances, and `branch1`/`branch2` name the larger and
    # smaller branch. A positional port would hand the callback the wrong
    # arguments in the common named-options case, so named options are passed as
    # keywords here too; bare positional options are appended ahead of the
    # branches, which is the order R's `do.call` fills remaining formals in.
    extargs = Vector{Any}[]
    extkw = Vector{Vector{Pair{Symbol,Any}}}()
    for es in 1:nextext
        o = extopts[es]
        pos = Any[]
        kwp = Pair{Symbol,Any}[]
        if o isa NamedTuple
            append!(kwp, collect(Base.pairs(o)))
        elseif o isa AbstractDict
            append!(kwp, [Symbol(k) => v for (k, v) in o])
        elseif o isa Pair
            push!(kwp, Symbol(first(o)) => last(o))
        elseif o isa Tuple || o isa AbstractVector
            append!(pos, o)
        else
            push!(pos, o)
        end
        # `dissimMat` is withheld when the criterion explicitly says it does not
        # need distances; R only adds it when the flag is TRUE or absent. The
        # working copy is handed over rather than the caller's own matrix: R
        # passes the original after having zeroed its diagonal in place, while
        # here the copy exists precisely so the caller's data is left alone. The
        # values a criterion reads are identical either way.
        if isempty(extneeds) || extneeds[es]
            push!(kwp, :dissimMat => Dd)
        end
        push!(kwp, :tree => dendro)
        push!(extargs, pos)
        push!(extkw, kwp)
    end


    # R initializes `branch.failSize` to FALSE and then reads a loop-scoped
    # `SmallerFailSize` that only the two score branches ever assign. R happens
    # to get away with it because the first merge is always two singletons and
    # always clears the size gate, but an external split can merge before any
    # score branch has run, and then R would read an unset variable. Seeding it
    # with R's own FALSE default keeps the common path identical and gives the
    # external path a defined answer instead of an undefined-variable error.
    SmallerFailSize = false

    IndMergeToBranch = zeros(Int, nmerge)
    onBranch = zeros(Int, npoints)
    branches = _HybridBranch[]
    sizehint!(branches, nmergebelowcut)
    RootBranch = 0

    for m in 1:nmerge
        height[m] <= ch || continue
        c1 = merge[m, 1]
        c2 = merge[m, 2]
        h = height[m]
        if c1 < 0 && c2 < 0
            b = _HybridBranch()
            b.singletons = [-c1, -c2]
            b.mergingHeights = [h, h]
            b.singletonHeights = [h, h]
            push!(branches, b)
            nb = length(branches)
            IndMergeToBranch[m] = nb
            RootBranch = nb
        elseif sign(c1) * sign(c2) < 0
            # One fresh leaf joining an existing branch.
            clust = IndMergeToBranch[max(c1, c2)]
            clust == 0 && throw(ErrorException(
                "Internal error: a previous merge has no associated cluster. Sorry!"))
            gene = -min(c1, c2)
            b = branches[clust]
            if b.isBasic
                push!(b.singletons, gene)
                push!(b.singletonHeights, h)
            else
                onBranch[gene] = clust
            end
            push!(b.mergingHeights, h)
            b.size += 1
            b.nMerge += 1
            b.nSingletons += 1
            IndMergeToBranch[m] = clust
            RootBranch = clust
        else
            # Two existing branches meet. The smaller one is either absorbed or
            # remembered as a composite, per R's five-point score.
            cl1 = IndMergeToBranch[c1]
            cl2 = IndMergeToBranch[c2]
            s1 = branches[cl1].size
            s2 = branches[cl2].size
            # R ranks with ties.method = "first", so equal sizes put cl1 first and
            # make *it* the small branch. A strict `<` would send ties the other
            # way and renumber every branch created afterwards.
            small, large, szsmall, szlarge =
                s1 <= s2 ? (cl1, cl2, s1, s2) : (cl2, cl1, s2, s1)

            SmAveDist = branches[small].isBasic ?
                _core_scatter_of(Dd, branches[small].singletons, mcs) : 0.0
            LgAveDist = branches[large].isBasic ?
                _core_scatter_of(Dd, branches[large].singletons, mcs) : 0.0
            # A non-finite distance makes the core scatter NaN, and R then rejects
            # the comparison outright ("missing value where TRUE/FALSE needed"),
            # which is how an all-NaN distM fails. Julia's `NaN > x` is quietly
            # false instead, so without this the same input would silently return
            # an all-zero labelling. Note this only fires when the scatter is
            # actually consulted: a stray NaN that never reaches a core is fine in
            # R too, and stays fine here.
            (isnan(SmAveDist) || isnan(LgAveDist)) && throw(ArgumentError(
                "distM produced a non-finite core scatter; R fails this input " *
                "with \"missing value where TRUE/FALSE needed\". Check distM for " *
                "missing or infinite entries."))

            smaller_scores = (branches[small].isBasic, branches[small].size < mcs,
                              SmAveDist > macs, h - SmAveDist < mag, h < mash)
            if smaller_scores[1] * sum(smaller_scores[2:end]) > 0
                DoMerge = true
                SmallerFailSize = !(smaller_scores[3] || smaller_scores[4])
            else
                larger_scores = (branches[large].isBasic, branches[large].size < mcs,
                                 LgAveDist > macs, h - LgAveDist < mag, h < mash)
                if larger_scores[1] * sum(larger_scores[2:end]) > 0
                    DoMerge = true
                    SmallerFailSize = !(larger_scores[3] || larger_scores[4])
                    small, large = large, small
                    szsmall, szlarge = szlarge, szsmall
                else
                    DoMerge = false
                end
            end

            if !DoMerge && nextext > 0 && branches[small].isBasic &&
               branches[large].isBasic
                branch1 = branches[large].singletons[1:szlarge]
                branch2 = branches[small].singletons[1:szsmall]
                es = 0
                while es < nextext && !DoMerge
                    es += 1
                    extsplit = extf[es](extargs[es]...; branch1=branch1,
                                        branch2=branch2, extkw[es]...)
                    DoMerge = extsplit < nexts[es]
                end
            end

            if DoMerge
                bs = branches[small]
                bl = branches[large]
                bs.failSize = SmallerFailSize
                bs.mergedInto = large
                bs.attachHeight = h
                bs.isTopBasic = false
                if bl.isBasic
                    nss = bs.nSingletons
                    append!(bl.singletons, bs.singletons[1:nss])
                    append!(bl.singletonHeights, bs.singletonHeights[1:nss])
                    bl.nSingletons += nss
                else
                    bs.isBasic || throw(ErrorException(
                        "Internal error: merging two composite clusters. Sorry!"))
                    for g in bs.singletons[1:bs.nSingletons]
                        onBranch[g] = large
                    end
                end
                push!(bl.mergingHeights, h)
                bl.nMerge += 1
                bl.size = bs.size + bl.size
                IndMergeToBranch[m] = large
                RootBranch = large
            else
                if branches[large].isBasic && !branches[small].isBasic
                    small, large = large, small
                    szsmall, szlarge = szlarge, szsmall
                end
                if branches[large].isBasic || (pamStage && pamRespectsDendro)
                    nb = _HybridBranch()
                    nb.attachHeight = h
                    nb.isBasic = false
                    nb.isTopBasic = false
                    if branches[small].isBasic
                        append!(nb.basicClusters, small)
                    else
                        append!(nb.basicClusters, branches[small].basicClusters)
                    end
                    if branches[large].isBasic
                        push!(nb.basicClusters, large)
                    else
                        append!(nb.basicClusters, branches[large].basicClusters)
                    end
                    nb.mergingHeights = [h, h]
                    nb.nMerge = 2
                    nb.size = szsmall + szlarge
                    nb.nBasicClusters = length(nb.basicClusters)
                    push!(branches, nb)
                    nbi = length(branches)
                    branches[small].attachHeight = h
                    branches[large].attachHeight = h
                    branches[small].mergedInto = nbi
                    branches[large].mergedInto = nbi
                    IndMergeToBranch[m] = nbi
                    RootBranch = nbi
                else
                    bl = branches[large]
                    if branches[small].isBasic
                        append!(bl.basicClusters, small)
                    else
                        append!(bl.basicClusters, branches[small].basicClusters)
                    end
                    bl.nBasicClusters = length(bl.basicClusters)
                    bl.size += branches[small].size
                    push!(bl.mergingHeights, h)
                    bl.nMerge += 1
                    branches[small].attachHeight = h
                    branches[small].mergedInto = large
                    IndMergeToBranch[m] = large
                    RootBranch = large
                end
            end
        end
    end

    nbranches = length(branches)
    isCluster = falses(nbranches)
    SmallLabels = zeros(Int, npoints)
    for clust in 1:nbranches
        b = branches[clust]
        isnan(b.attachHeight) && (b.attachHeight = ch)
        if b.isTopBasic
            cs = _core_scatter_of(Dd, b.singletons, mcs)
            isCluster[clust] = b.isTopBasic && b.size >= mcs && cs < macs &&
                               (b.attachHeight - cs > mag)
        end
        b.failSize && (SmallLabels[b.singletons[1:b.nSingletons]] .= clust)
    end
    respectSmallClusters || fill!(SmallLabels, 0)

    Colors = zeros(Int, npoints)
    coreLabels = zeros(Int, npoints)
    branchLabels = zeros(Int, nbranches)
    color = 0
    for clust in 1:nbranches
        isCluster[clust] || continue
        color += 1
        sngs = branches[clust].singletons[1:branches[clust].nSingletons]
        Colors[sngs] .= color
        SmallLabels[sngs] .= 0
        core = sngs[1:_core_size(length(sngs), mcs)]
        coreLabels[core] .= color
        branchLabels[clust] = color
    end
    nProperLabels = color
    smalllevels = sort!(unique(SmallLabels))
    nonzero = smalllevels[smalllevels .!= 0]

    if pamStage && any(==(0), Colors) && nProperLabels > 0
        if useMedoids
            Medoids = zeros(Int, nProperLabels)
            ClusterRadii = zeros(Float64, nProperLabels)
            for cl in 1:nProperLabels
                InCluster = findall(==(cl), Colors)
                sub = @view Dd[InCluster, InCluster]
                w = argmin(vec(sum(sub; dims=1)))
                Medoids[cl] = InCluster[w]
                ClusterRadii[cl] = maximum(@view sub[:, w])
            end
            if respectSmallClusters
                for sclust in nonzero
                    InCluster = findall(==(sclust), SmallLabels)
                    labelsOnBranch = _labels_on_branch(onBranch, branchLabels,
                                                       branches, InCluster,
                                                       pamRespectsDendro,
                                                       nProperLabels)
                    if isempty(labelsOnBranch)
                        Colors[InCluster] .= -1
                    elseif length(InCluster) > 1
                        sub = @view Dd[InCluster, InCluster]
                        smed = InCluster[argmin(vec(sum(sub; dims=1)))]
                        dtm = @view Dd[Medoids[labelsOnBranch], smed]
                        closest = argmin(dtm)
                        closestLabel = labelsOnBranch[closest]
                        if dtm[closest] < ClusterRadii[closestLabel] || dtm[closest] < mpd
                            Colors[InCluster] .= closestLabel
                        else
                            Colors[InCluster] .= -1
                        end
                    end
                end
            end
            for obj in findall(==(0), Colors)
                labelsOnBranch = _labels_on_branch(onBranch, branchLabels, branches,
                                                   [obj], pamRespectsDendro,
                                                   nProperLabels)
                isempty(labelsOnBranch) && continue
                dtm = @view Dd[Medoids[labelsOnBranch], obj]
                nearest = argmin(dtm)
                nearestMed = labelsOnBranch[nearest]
                if dtm[nearest] < ClusterRadii[nearestMed] || dtm[nearest] < mpd
                    Colors[obj] = nearestMed
                end
            end
        else
            ClusterDiam = zeros(Float64, nProperLabels)
            for cl in 1:nProperLabels
                InCluster = findall(==(cl), Colors)
                nIn = length(InCluster)
                if nIn > 1
                    sub = @view Dd[InCluster, InCluster]
                    ClusterDiam[cl] = maximum(vec(sum(sub; dims=1)) ./ (nIn - 1))
                end
            end
            ColorsX = copy(Colors)
            if respectSmallClusters
                if pamRespectsDendro
                    for sclust in nonzero
                        InCluster = findall(==(sclust), SmallLabels)
                        onBr = unique(onBranch[InCluster])
                        length(onBr) > 1 && throw(ErrorException(
                            "Internal error: objects in a small cluster are marked " *
                            "to belong\nto several large branches: " *
                            join(onBr, ", ")))
                        onBr[1] == 0 && continue
                        labelsOnBranch = branchLabels[branches[onBr[1]].basicClusters]
                        useObjects = [i for i in 1:npoints
                                      if ColorsX[i] in labelsOnBranch]
                        meanDist = vec(mean(@view(Dd[InCluster, useObjects]); dims=1))
                        levs, mmd = _group_means(meanDist, ColorsX[useObjects])
                        nearest = argmin(mmd)
                        nearestLabel = levs[nearest]
                        if mmd[nearest] < ClusterDiam[nearestLabel] || mmd[nearest] < mpd
                            Colors[InCluster] .= nearestLabel
                        else
                            Colors[InCluster] .= -1
                        end
                    end
                else
                    labelsOnBranch = collect(1:nProperLabels)
                    useObjects = findall(!=(0), ColorsX)
                    for sclust in nonzero
                        InCluster = findall(==(sclust), SmallLabels)
                        meanDist = vec(mean(@view(Dd[InCluster, useObjects]); dims=1))
                        levs, mmd = _group_means(meanDist, ColorsX[useObjects])
                        nearest = argmin(mmd)
                        nearestLabel = levs[nearest]
                        if mmd[nearest] < ClusterDiam[nearestLabel] || mmd[nearest] < mpd
                            Colors[InCluster] .= nearestLabel
                        else
                            Colors[InCluster] .= -1
                        end
                    end
                end
            end
            Unlabeled = findall(==(0), Colors)
            if !isempty(Unlabeled)
                if pamRespectsDendro
                    for obj in Unlabeled
                        onBr = onBranch[obj]
                        onBr > 0 || continue
                        labelsOnBranch = branchLabels[branches[onBr].basicClusters]
                        useObjects = [i for i in 1:npoints
                                      if ColorsX[i] in labelsOnBranch]
                        vals = @view Dd[useObjects, obj]
                        levs, means = _group_means(vals, ColorsX[useObjects])
                        nearest = argmin(means)
                        nearestLabel = levs[nearest]
                        if means[nearest] < ClusterDiam[nearestLabel] || means[nearest] < mpd
                            Colors[obj] = nearestLabel
                        end
                    end
                else
                    useObjects = findall(!=(0), ColorsX)
                    for obj in Unlabeled
                        vals = @view Dd[useObjects, obj]
                        levs, means = _group_means(vals, ColorsX[useObjects])
                        nearest = argmin(means)
                        nearestLabel = levs[nearest]
                        if means[nearest] < ClusterDiam[nearestLabel] || means[nearest] < mpd
                            Colors[obj] = nearestLabel
                        end
                    end
                end
            end
        end
    end

    for i in eachindex(Colors)
        Colors[i] < 0 && (Colors[i] = 0)
    end
    UnlabeledExist = any(==(0), Colors)
    # R: NumLabs = as.numeric(as.factor(Colors)), Sizes = table(NumLabs). factor
    # orders numeric levels ascending, so Sizes is indexed by increasing label
    # *value* while SizeRank is indexed by *level position*. Those differ as
    # soon as a label other than the lowest is present, and using the value as
    # the index breaks outright when every object is unlabelled, because R's
    # factor puts 0 at position 1 rather than at value 0.
    levs, Sizes = _group_counts(Colors)
    SizeRank = if UnlabeledExist
        # R's scalar `SizeRank = 1` covers the all-unlabelled case, where every
        # level is 1 and subtracting 1 leaves all zeros.
        length(Sizes) > 1 ? vcat(1, _rank_first(-Sizes[2:end]) .+ 1) : Int[1]
    else
        _rank_first(-Sizes)
    end
    OrdNumLabs = [SizeRank[searchsortedfirst(levs, c)] for c in Colors]
    labels = OrdNumLabs .- (UnlabeledExist ? 1 : 0)
    ordCoreLabels = copy(labels)
    for i in eachindex(coreLabels)
        coreLabels[i] == 0 && (ordCoreLabels[i] = 0)
    end

    return (labels=labels, cores=ordCoreLabels, smallLabels=SmallLabels,
            onBranch=onBranch, nBranches=nbranches, RootBranch=RootBranch,
            isCluster=isCluster, cutHeight=ch, maxCoreScatter=mcscore,
            minGap=mg, maxAbsCoreScatter=macs, minAbsGap=mag,
            nMergesBelowCut=nmergebelowcut)
end

# R's `labelsOnBranch` resolution, used by both PAM variants: which proper labels
# are reachable from these objects, via the composite branch they were recorded
# on. Objects never attached to a branch have no candidates and stay unlabelled.
function _labels_on_branch(onBranch::Vector{Int}, branchLabels::Vector{Int},
                           branches::Vector{_HybridBranch}, InCluster::Vector{Int},
                           pamRespectsDendro::Bool, nProperLabels::Int)
    if !pamRespectsDendro
        return collect(1:nProperLabels)
    end
    onBr = unique(onBranch[InCluster])
    length(onBr) > 1 && throw(ErrorException(
        "Internal error: objects in a small cluster are marked to belong\n" *
        "to several large branches: " * join(onBr, ", ")))
    isempty(onBr) && return Int[]
    onBr[1] == 0 && return Int[]
    return branchLabels[branches[onBr[1]].basicClusters]
end

"""
    cutreeDynamic(dendro::HclustResult; cutHeight=nothing, minClusterSize=20,
                  method="hybrid", deepSplit=nothing, distM=nothing, ...) -> Vector{Int}

Port of `dynamicTreeCut::cutreeDynamic`, the function WGCNA's `blockwiseModules`
and `hierarchicalConsensusModules` call to turn a dendrogram into module labels.

`method="tree"` runs the static pruning plus deep-split refinement (see
[`cutreeDynamicTree`](@ref)). `method="hybrid"` runs the branch-reassembly
algorithm, which additionally consults `distM` to judge how compact each branch
is and to hand leftovers to the nearest module (see [`cutree_hybrid`](@ref)).
`method` may be any unique abbreviation of `"hybrid"` or `"tree"`, matching R's
`charmatch`.

As in R, asking for `method="hybrid"` without a `distM` is a warning followed by
a fallback to the tree method rather than an error, because WGCNA's callers rely
on that fallback. `distM` must be a square matrix with one row and column per
leaf, indexed by object rather than by dendrogram order.

`deepSplit` defaults to `1` for hybrid and `false` for tree, matching R. Note
these are different scales: hybrid reads it as a rung on the core-scatter
ladder, tree as an on/off switch. Remaining keyword arguments are forwarded to
[`cutree_hybrid`](@ref) for the hybrid method and ignored for the tree method,
which is what R does.

`maxDistToLabel` is R's deprecated spelling of `maxPamDist`. When it is given it
overrides `maxPamDist` rather than merging with it, which is what R does, so
passing both leaves `maxDistToLabel` in charge.
"""
function cutreeDynamic(dendro::HclustResult;
                       cutHeight::Union{Real,Nothing}=nothing,
                       minClusterSize::Real=20,
                       method::AbstractString="hybrid",
                       deepSplit=nothing,
                       distM=nothing,
                       maxDistToLabel::Union{Real,Nothing}=nothing,
                       verbose::Integer=2, kwargs...)
    # R: met = charmatch(method, methods), then `if (is.na(met)) stop(...)`.
    methods = ("hybrid", "tree")
    exact = findfirst(==(method), methods)
    matches = exact === nothing ?
              findall(m -> startswith(m, method), methods) : Int[exact]
    length(matches) == 1 || throw(ArgumentError(
        "Invalid method argument. Accepted values are (unique abbreviations of) " *
        join(methods, ", ")))
    met = matches[1]

    # R warns and downgrades rather than failing, and WGCNA depends on it.
    if met == 1 && distM === nothing
        @warn "cutreeDynamic: method \"hybrid\" requires a valid dissimilarity matrix " *
              "\"distM\". Defaulting to method \"tree\"."
        met = 2
    end

    # R: `if (!is.null(maxDistToLabel)) { printFlush(...); maxPamDist = maxDistToLabel }`
    # The deprecated name wins outright, even when maxPamDist was also supplied.
    if maxDistToLabel !== nothing
        @warn "cutreeDynamic: maxDistToLabel is deprecated. Please use maxPamDist " *
              "instead"
        # `kwargs` is a Base.Pairs, which has no `merge`; rebuild it by
        # re-attaching the overridden value to the captured pairs.
        kwargs = (; kwargs..., maxPamDist=maxDistToLabel)
    end

    if met == 1
        # R's default for hybrid is deepSplit = 1, not FALSE.
        ds = deepSplit === nothing ? 1 : deepSplit
        # R's default here is the cut height as given. cutreeHybrid alone would use it only
        # after lowering it to the top of the tree, and leave more genes unassigned.
        get(kwargs, :maxPamDist, nothing) === nothing && (kwargs = (; kwargs..., maxPamDist=cutHeight))
        return cutree_hybrid(dendro, distM; cutHeight=cutHeight,
                             minClusterSize=minClusterSize, deepSplit=ds,
                             kwargs...).labels
    end

    # deepSplit defaults to FALSE for method = "tree" in R.
    ds = deepSplit === nothing ? false : deepSplit
    return cutree_dynamic_tree(dendro, cutHeight, ds, minClusterSize)
end

