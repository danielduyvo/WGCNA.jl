# Hierarchical agglomerative clustering.
#
# Faithful port of the clustering primitives WGCNA depends on:
#   * `hclust`  -> fastcluster 1.3.0 (`R/hclust.R` + `src/hclust.c`)
#   * `cutree`  -> `stats::cutree` on an `hclust` result
#
# WGCNA calls `hclust` in `blockwiseModules`/`blockwiseConsensusModules` on
# `1 - TOM`, and `cutree` in `Functions.R:833`. Neither is defined in WGCNA
# itself: `hclust` comes from fastcluster and `cutree` from stats.
#
# Merge-matrix convention (R's, *not* the `n + row` convention that is often
# assumed): row `s` records the two clusters merged at step `s`, a negative
# entry `-i` denotes singleton/leaf `i`, and a positive entry `s` denotes the
# cluster created by row `s` of the same matrix. Column 1 is always the smaller
# entry.

const _HCLUST_METHODS = ("single", "complete", "average", "mcquitty",
                         "ward.D", "centroid", "median", "ward.D2")

const _MC_SINGLE = 1
const _MC_COMPLETE = 2
const _MC_AVERAGE = 3
const _MC_MCQUITTY = 4
const _MC_WARD_D = 5
const _MC_CENTROID = 6
const _MC_MEDIAN = 7
const _MC_WARD_D2 = 8

"""
    HclustResult

Result of [`hclust`](@ref), mirroring the fields of R's `hclust` object:

| field        | R field        | meaning                                    |
|:-------------|:---------------|:-------------------------------------------|
| `merge`      | `merge`        | `(n-1) x 2` matrix, see the note above     |
| `height`     | `height`       | merge heights, non-decreasing              |
| `order`      | `order`        | leaves in left-to-right dendrogram order   |
| `labels`     | `labels`       | column labels, empty when none were given  |
| `method`     | `method`       | linkage method                             |
| `distmethod` | `dist.method`  | metric the input was built with, if known  |
"""
struct HclustResult
    merge::Matrix{Int}
    height::Vector{Float64}
    order::Vector{Int}
    labels::Vector{String}
    method::String
    distmethod::Union{String,Nothing}
end

Base.length(hc::HclustResult) = size(hc.merge, 2) == 2 ? size(hc.merge, 1) + 1 : 0

# Lance-Williams update: distance from the merged cluster (n = na + nb) to a
# third cluster of size nm. `dab` is the height of the merge just performed.
@inline function _lw_update(code::Int, na::Int, nb::Int, nm::Int,
                            dab::Float64, da::Float64, db::Float64)
    nk = na + nb
    if code == _MC_SINGLE
        return min(da, db)
    elseif code == _MC_COMPLETE
        return max(da, db)
    elseif code == _MC_AVERAGE
        return (na * da + nb * db) / nk
    elseif code == _MC_MCQUITTY
        return (da + db) / 2
    elseif code == _MC_WARD_D
        return ((na + nm) * da + (nb + nm) * db - nm * dab) / (nk + nm)
    elseif code == _MC_CENTROID
        return (na * da + nb * db) / nk - (na * nb / (nk * nk)) * dab
    elseif code == _MC_MEDIAN
        return 0.5 * (da + db) - 0.25 * dab
    else # ward.D2
        v = ((na + nm) * da * da + (nb + nm) * db * db - nm * dab * dab) / (nk + nm)
        return v <= 0.0 ? 0.0 : sqrt(v)
    end
end

"""
    hclust(d; method="complete", members=nothing, labels=nothing,
           distmethod=nothing) -> HclustResult

Agglomerative hierarchical clustering of a symmetric dissimilarity matrix,
matching fastcluster's `hclust` (which WGCNA uses in place of `stats::hclust`).

`method` is one of `"single"`, `"complete"`, `"average"`, `"mcquitty"`,
`"ward.D"`, `"centroid"`, `"median"`, `"ward.D2"`; partial names are accepted
as in R's `pmatch`. `members` optionally gives the initial number of
observations behind each row of `d`, which the size-weighted updates need.

The implementation is a nearest-neighbour-candidate reduction: each active
cluster tracks its nearest active neighbour, the global minimum is found by
scanning those cached values, and after each merge every surviving cluster's
distance to the new cluster is recomputed. That keeps the cost at
**O(n^2) time and O(n^2) space** for `n` objects, matching fastcluster's
asymptotics, without relying on the partial-nearest-neighbour invariants that
would allow a smaller constant.

Ties: the global minimum is resolved toward the lowest cluster id, and the
partner is that cluster's cached nearest neighbour. For distinct dissimilarities
this reproduces fastcluster's merge order exactly. When several distances are
exactly equal, fastcluster's choice of *partner* depends on its internal
nearest-neighbour bookkeeping, so merge indices can differ even though the
resulting heights and the induced partitions are the same.
"""
function hclust(d::AbstractMatrix{Float64};
                method::AbstractString="complete",
                members::Union{AbstractVector{<:Integer},Nothing}=nothing,
                labels::Union{AbstractVector,Nothing}=nothing,
                distmethod::Union{AbstractString,Nothing}=nothing)
    size(d, 1) == size(d, 2) || throw(ArgumentError("d must be a square dissimilarity matrix."))
    n = size(d, 1)
    n >= 2 || throw(ArgumentError("d must have at least two objects."))
    code = _resolve_hclust_method(method)
    if members !== nothing
        length(members) == n ||
            throw(ArgumentError("members must have length $(n)."))
    end
    for j in 1:n, i in 1:(j - 1)
        isfinite(d[i, j]) || throw(ArgumentError("d contains a non-finite dissimilarity at ($(i), $(j))."))
    end

    ncl = Vector{Int}(undef, 2n - 1)
    if members === nothing
        fill!(ncl, 1)
    else
        ncl[1:n] = Int.(members)
        @inbounds for i in (n + 1):(2n - 1)
            ncl[i] = 0
        end
    end

    merge = Matrix{Int}(undef, n - 1, 2)
    height = Vector{Float64}(undef, n - 1)

    if n == 2
        merge[1, 1] = -1
        merge[1, 2] = -2
        height[1] = d[1, 2]
        return _finish_hclust(merge, height, n, labels, _HCLUST_METHODS[code], distmethod)
    end

    # Working upper triangle over compact slots 1..m, mapping slot -> node id.
    # `nnd`/`nnc` are indexed by NODE id rather than by slot, so compacting a
    # slot away never invalidates a cached nearest-neighbour pointer. That was
    # the bug in the earlier slot-indexed version: a relocated slot kept a
    # pointer to the slot it had vacated, so `nnd` held a real distance while
    # `nnc` named a stale partner, and non-minimal pairs got merged silently.
    D = Matrix{Float64}(undef, n, n)
    @inbounds for j in 1:n, i in 1:(j - 1)
        D[i, j] = d[i, j]
    end
    node = collect(1:n)
    pos = zeros(Int, 2n - 1)
    @inbounds for s in 1:n
        pos[s] = s
    end
    nnd = fill(Inf, 2n - 1)
    nnc = zeros(Int, 2n - 1)
    m = n

    # Recompute one slot's nearest neighbour. Ties go to the lower *node id*,
    # matching the rule the merge selection below uses. Node ids are stable
    # under compaction, slots are not: a slot-order tie-break would have to be
    # re-resolved after every relocation, because moving the node in the last
    # slot down into a freed slot can demote it below a tied rival. With ids the
    # cached pointer survives a merge untouched, which is what lets the update
    # loop settle ties in O(1).
    @inline function rescan!(sn::Int, m::Int)
        best = Inf
        bt = 0
        snode = node[sn]
        @inbounds for t in 1:m
            t == sn && continue
            v = t < sn ? D[t, sn] : D[sn, t]
            if v < best || (v == best && bt != 0 && node[t] < node[bt])
                best = v
                bt = t
            end
        end
        nnd[snode] = best
        nnc[snode] = bt == 0 ? 0 : node[bt]
        nothing
    end

    @inbounds for s in 1:m
        rescan!(s, m)
    end

    @inbounds for step in 1:(n - 1)
        sa = 1
        bestv = nnd[node[1]]
        bestnode = node[1]
        for s in 2:m
            v = nnd[node[s]]
            nd = node[s]
            if v < bestv || (v == bestv && nd < bestnode)
                sa = s
                bestv = v
                bestnode = nd
            end
        end
        dab = nnd[node[sa]]
        sb = pos[nnc[node[sa]]]
        # R orders each pair by the *internal* node index, where leaf i has
        # index i and the cluster from row s has index n + s. Every leaf
        # therefore precedes every merged cluster, and leaves stay in ascending
        # order: (-11, -12), never (-12, -11). Since leaf ids are 1:n and
        # internal ids are n+1:2n-1, comparing node ids is that ordering.
        # The order also fixes which cluster plays role i in the Lance-Williams
        # update; the Ward coefficients are asymmetric, so the roles are pinned
        # to the node ids here, before any physical slot bookkeeping.
        ia = node[sa]
        ib = node[sb]
        if ib < ia
            ia, ib = ib, ia
        end
        merge[step, 1] = ia <= n ? -ia : ia - n
        merge[step, 2] = ib <= n ? -ib : ib - n
        height[step] = dab

        newnode = n + step
        na = ncl[ia]
        nb = ncl[ib]
        ncl[newnode] = na + nb

        # Physical layout: the merged cluster takes over one of the two slots
        # and the other is compacted away. Which one is reused is a free choice
        # -- the output row and the Lance-Williams roles are already settled by
        # node id -- so keep the new node out of the last slot, otherwise
        # compaction would relocate the very cluster being created.
        pa = pos[ia]
        pb = pos[ib]
        keep = pa
        freed = pb
        if keep == m
            keep = pb
            freed = pa
        end

        # Only nodes whose cached nearest neighbour was consumed by this merge
        # need a full rescan. Everything else is settled in O(1) straight from
        # the Lance-Williams update: a cluster other than the old partner is
        # strictly farther than `nnd` (otherwise `nnd` was not the minimum), and
        # strictly closer than `nnd` can only be the one brand-new cluster,
        # which is then the unique minimum. Ties need no work either -- see
        # below. The merge itself is O(n) to update distances plus a rescan per
        # consumed neighbour, and the nearest-neighbour chain bounds the total
        # number of consumed pointers at O(n), so the pass is O(n^2), not the
        # O(n^3) of a full rescan every step.
        touched = Int[]
        for s in 1:m
            (s == pa || s == pb) && continue
            cnode = node[s]
            da = s < pa ? D[s, pa] : D[pa, s]
            db = s < pb ? D[s, pb] : D[pb, s]
            dm = _lw_update(code, na, nb, ncl[cnode], dab, da, db)
            if s < keep
                D[s, keep] = dm
            else
                D[keep, s] = dm
            end
            old = nnc[cnode]
            if old == ia || old == ib
                push!(touched, cnode)
            elseif dm < nnd[cnode]
                # Strictly closer: the new cluster is the unique minimum.
                nnd[cnode] = dm
                nnc[cnode] = newnode
            end
            # dm == nnd needs no action. Ties go to the lower node id and
            # `newnode` is the highest id in existence, so the surviving
            # partner still wins and the cache stays valid. dm > nnd likewise
            # leaves the old partner the minimum.
        end
        node[keep] = newnode
        pos[newnode] = keep

        if freed != m
            cnode = node[m]
            for s in 1:m
                # Skip the removed slot and the relocation source. Skipping the
                # source matters whenever slot m is one of the two merge
                # participants: reading D[m, m] there would pull the diagonal
                # into a real cluster's distances.
                (s == freed || s == m) && continue
                v = D[s, m]
                if s < freed
                    D[s, freed] = v
                else
                    D[freed, s] = v
                end
            end
            node[freed] = cnode
            pos[cnode] = freed
        end

        # When freed == m the partner occupied the last slot, so dropping `m`
        # removes it from the active set. Otherwise the partner's slot was
        # refilled from `m` above and stays active.
        m -= 1

        for cnode in touched
            cs = pos[cnode]
            (cs >= 1 && cs <= m) && rescan!(cs, m)
        end
        rescan!(keep, m)
    end

    _finish_hclust(merge, height, n, labels, _HCLUST_METHODS[code], distmethod)
end

# R's `pmatch`-style partial method matching.
function _resolve_hclust_method(method::AbstractString)
    if method == "ward"
        throw(ArgumentError("method \"ward\" was renamed to \"ward.D\"; use \"ward.D\" or \"ward.D2\"."))
    end
    # R's `pmatch` tries exact matches before partial ones, which is what keeps
    # "ward.D" unambiguous even though it is a prefix of "ward.D2".
    exact = findfirst(==(method), _HCLUST_METHODS)
    exact === nothing || return exact
    hits = findall(m -> startswith(m, method), _HCLUST_METHODS)
    if length(hits) > 1
        throw(ArgumentError("Ambiguous clustering method \"$method\"; matches $(join(_HCLUST_METHODS[hits], ", "))."))
    elseif isempty(hits)
        throw(ArgumentError("Invalid clustering method \"$method\"; expected one of $(join(_HCLUST_METHODS, ", "))."))
    end
    hits[1]
end

# Left-to-right leaf order by an explicit stack walk from the root.
function _leaf_order(merge::AbstractMatrix{Int}, n::Int)
    order = Int[]
    sizehint!(order, n)
    stack = Vector{Int}(undef, n)
    top = 1
    stack[top] = 2n - 1
    while top > 0
        v = stack[top]
        top -= 1
        if v <= n
            push!(order, v)
        else
            r = v - n
            c1 = merge[r, 1]
            c2 = merge[r, 2]
            k1 = c1 < 0 ? -c1 : n + c1
            k2 = c2 < 0 ? -c2 : n + c2
            top += 1
            stack[top] = k2   # pushed second so the left child is visited first
            top += 1
            stack[top] = k1
        end
    end
    order
end

function _finish_hclust(merge::Matrix{Int}, height::Vector{Float64}, n::Int,
                        labels, method::AbstractString,
                        distmethod::Union{AbstractString,Nothing})
    order = _leaf_order(merge, n)
    lbl = labels === nothing ? String[] : String.(labels)
    isempty(lbl) || length(lbl) == n ||
        throw(ArgumentError("labels must have length $n."))
    HclustResult(merge, height, order, lbl, String(method), distmethod)
end

# ----------------------------------------------------------------------------
# cutree
# ----------------------------------------------------------------------------

"""
    cutree(hc::HclustResult; k=nothing, h=nothing) -> Vector{Int}
    cutree(hc::HclustResult; k=Vector)            -> Matrix{Int}

Cut a clustering into flat groups, matching `stats::cutree` on an `hclust`
object. Exactly one of `k` (number of groups) or `h` (cut height) must be
given. Passing a vector of `k` returns one group-label column per requested `k`.

Cutting at height `h` keeps every merge with `height <= h`, so the implied
number of groups is `n - count(height .<= h)`. The heights must therefore be
sorted, which `cutree` checks.

Group labels are assigned in order of first appearance over the original
objects 1..n, matching R: labels run 1..k and the numbering does not depend on
the dendrogram order.
"""
function cutree(hc::HclustResult;
                k::Union{Integer,AbstractVector{<:Integer},Nothing}=nothing,
                h::Union{Real,Nothing}=nothing)
    n = size(hc.merge, 1) + 1
    n >= 1 || throw(ArgumentError("invalid tree: empty 'merge' component."))
    (k === nothing && h === nothing) &&
        throw(ArgumentError("either 'k' or 'h' must be specified."))

    ks = if k !== nothing
        kk = Int.(k isa Integer ? [k] : collect(k))
        for v in kk
            (1 <= v <= n) || throw(ArgumentError("elements of 'k' must be between 1 and $n."))
        end
        kk
    else
        hv = Float64(h)
        issorted(hc.height) ||
            throw(ArgumentError("the 'height' component of the 'tree' is not sorted (increasingly)."))
        [n - count(x -> x <= hv, hc.height)]
    end

    cols = [_cut_labels(hc.merge, n, Int(kk)) for kk in ks]
    if length(cols) == 1
        return cols[1]
    end
    hcat(cols...)
end

# Cluster membership for a k-group cut, labelled by first appearance in 1..n.
function _cut_labels(merge::AbstractMatrix{Int}, n::Int, k::Int)
    ncut = n - k                      # merges 1..ncut define the k groups
    nnodes = 2n - 1
    # R's signed merge entry -> node index. Take care with the positive codes:
    # R numbers a non-singleton cluster 1..n-1, *reusing* the leaf numbering
    # space, so internal node c (the c-th merge) sits at index n+c. They are not
    # n+1..2n-1. A merge matrix carrying codes above n-1 is malformed, and R's
    # C-level cutree then indexes out of its own node array and returns a
    # plausible-looking wrong answer rather than erroring, so fixtures are gated
    # on cutree(k=1) == rep(1, n) before being trusted.
    child(c) = c < 0 ? -c : n + c

    # A node survives as a group root only if no merge within 1..ncut consumed
    # it. The roots are therefore the untouched leaves *and* the internal nodes
    # from those rows that were not themselves merged away -- assuming they are
    # simply `n+1 .. n+ncut` double-counts nested merges and drops singletons.
    consumed = falses(nnodes)
    for r in 1:ncut
        consumed[child(merge[r, 1])] = true
        consumed[child(merge[r, 2])] = true
    end

    cluster = zeros(Int, nnodes)
    nlab = 0
    for v in 1:nnodes
        (v <= n || v <= n + ncut) || continue
        consumed[v] && continue
        nlab += 1
        cluster[v] = nlab
    end

    # Propagate each root's label down its subtree, newest merge first so a
    # node's label is settled before it is handed to its children.
    for r in ncut:-1:1
        lab = cluster[n + r]
        cluster[child(merge[r, 1])] = lab
        cluster[child(merge[r, 2])] = lab
    end

    relabel = zeros(Int, nlab + 1)
    next = 0
    out = Vector{Int}(undef, n)
    for i in 1:n
        c = cluster[i]
        if relabel[c] == 0
            next += 1
            relabel[c] = next
        end
        out[i] = relabel[c]
    end
    out
end
