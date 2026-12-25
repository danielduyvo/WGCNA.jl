# Hierarchical agglomerative clustering.
#
# Faithful port of the clustering primitives WGCNA depends on:
#   * `hclust`  -> fastcluster 1.3.0 (`R/fastcluster.R`, `src/fastcluster_R.cpp`,
#                  `src/fastcluster.cpp`); six methods are line-by-line ports of
#                  its NN-chain / MST code, see the section further down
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

Two code paths, chosen by method exactly as fastcluster's R entry point
chooses its C++ routine:

* `single` (Rohlf's MST), `complete`, `average`, `mcquitty`, `ward.D` and
  `ward.D2` (Murtagh's nearest-neighbour chain) are line-by-line ports of
  fastcluster's `MST_linkage_core` / `NN_chain_core` and its R post-processing
  (stable sort by height, union-find relabelling, R's merge/order convention).
  They reproduce fastcluster's merges, heights (bitwise) and order on every
  input, **including exact distance ties**, because they replicate its scan
  order, its strict-`<` tie rule and its Lance-Williams arithmetic rather than
  just its asymptotics. **O(n^2) time**; memory is one condensed copy of the
  upper triangle (`n(n-1)/2` doubles) for the NN-chain methods, which overwrite
  it, and none for `single`, which reads `d` in place. Bitwise equality
  assumes a fastcluster build without floating-point contraction (no fused
  multiply-add in the updates), as the reference binary was checked to be; an
  FMA-contracted build can differ in the last ulp, and through ties, in merges.
* `centroid` and `median` (fastcluster's `generic_linkage`, not ported) use a
  nearest-neighbour cache: each active cluster tracks its nearest active
  neighbour, the global minimum is found by scanning those cached values, and
  only clusters whose cached partner was consumed are rescanned. On distinct
  dissimilarities this reproduces fastcluster's merges and order, with heights
  equal to rounding (~1e-15 relative: the update arithmetic is not
  fastcluster's operand order); on exact ties it picks a
  legal minimum (lowest node id) that need not be the one fastcluster's
  generic algorithm picks, and the affected set degenerates to O(n) per merge,
  so the pass is O(n^3) in practice.

Non-finite dissimilarities are rejected up front (fastcluster accepts `Inf`).
An intermediate NaN on the NN-chain path (Ward's `Inf - Inf` on overflowing
input) raises an `ArgumentError`, where fastcluster's R glue reports "NaN
dissimilarity value in intermediate results."
"""
function hclust(d::AbstractMatrix{<:Real};
                method::AbstractString="complete",
                members::Union{AbstractVector{<:Integer},Nothing}=nothing,
                labels::Union{AbstractVector,Nothing}=nothing,
                distmethod::Union{AbstractString,Nothing}=nothing)
    d = _float(d)
    size(d, 1) == size(d, 2) || throw(ArgumentError("d must be a square dissimilarity matrix."))
    n = size(d, 1)
    n >= 2 || throw(ArgumentError("d must have at least two objects."))
    code = _resolve_hclust_method(method)
    if members !== nothing
        length(members) == n ||
            throw(ArgumentError("members must have length $(n)."))
    end
    # checked before the O(n^2) pass rather than after it
    labels === nothing || isempty(labels) || length(labels) == n ||
        throw(ArgumentError("labels must have length $n."))
    for j in 1:n, i in 1:(j - 1)
        isfinite(d[i, j]) || throw(ArgumentError("d contains a non-finite dissimilarity at ($(i), $(j))."))
    end

    # Six of the eight methods run the line-by-line port of fastcluster's own
    # algorithms (NN-chain, or the MST for single), which reproduces its merge
    # choices on tied distances as well as its arithmetic. centroid and median
    # (fastcluster's `generic_linkage`) stay on the NN-cache path below.
    if code != _MC_CENTROID && code != _MC_MEDIAN
        return _hclust_fastcluster(d, n, code, members, labels, distmethod)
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

# ----------------------------------------------------------------------------
# fastcluster port: NN-chain (complete/average/mcquitty/ward.D/ward.D2) and
# MST (single), plus R's dendrogram post-processing
# ----------------------------------------------------------------------------
#
# fastcluster license notice (BSD 2-clause), retained as its terms require for
# this derived source:
#
#   Copyright:
#     * Until package version 1.1.23: (c) 2011 Daniel Müllner <https://danifold.net>
#     * All changes from version 1.1.24 on: (c) Google Inc. <https://www.google.com>
#   All rights reserved.
#
#   Redistribution and use in source and binary forms, with or without
#   modification, are permitted provided that the following conditions are met:
#
#     * Redistributions of source code must retain the above copyright notice,
#       this list of conditions and the following disclaimer.
#     * Redistributions in binary form must reproduce the above copyright
#       notice, this list of conditions and the following disclaimer in the
#       documentation and/or other materials provided with the distribution.
#
#   THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
#   AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
#   IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE
#   ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE
#   LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR
#   CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF
#   SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS
#   INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN
#   CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE)
#   ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE
#   POSSIBILITY OF SUCH DAMAGE.
#
# A line-by-line port of fastcluster 1.3.0 (`src/fastcluster.cpp`:
# `NN_chain_core`, `MST_linkage_core`, `doubly_linked_list`, `union_find`, the
# `f_*` update functions; `src/fastcluster_R.cpp`: the `fastcluster` entry
# point, `generate_R_dendrogram<false>` and `order_nodes`). Exactness on tied
# distances comes from replicating fastcluster's *process*, not from matching
# its output after the fact:
#
#   * indices are 0-based exactly as in the C++ (`x[i + 1]` in Julia), so the
#     active-node list, the chain and the condensed-matrix offsets are the same
#     numbers fastcluster sees;
#   * every comparison is the same strict `<`, scanned in the same order, which
#     is what encodes fastcluster's tie rule: a candidate replaces the current
#     minimum only when strictly smaller, so on a tie the previous chain
#     element (or the earlier node in list order) is kept;
#   * the Lance-Williams updates are the `f_*` expressions with the same
#     operand order. The R build of fastcluster 1.3.0 on this machine contains
#     no fused multiply-add instructions (checked with `otool -tv`), and Julia
#     does not contract `a*b + c*d` without `@fastmath`/`muladd`, so the
#     arithmetic -- and therefore every height and every later tie -- is
#     bitwise identical;
#   * the raw merge list is stable-sorted by height using `<` only (not
#     `isless`, which would order -0.0 before 0.0), relabelled through the same
#     union-find, and written in R's merge/order convention.
#
# Condensed layout: `D_(r, c)` for 0-based r < c is element
# `((2N - 3 - r) * r) >> 1 + c - 1` (0-based) of the upper triangle stored row
# by row, i.e. R's `dist` vector. Julia's 1-based index is that plus one.

@inline _fc_idx(N::Int, r::Int, c::Int) = (((2N - 3 - r) * r) >> 1) + c

# Copy the strict upper triangle of `d` into fastcluster's condensed layout.
# Blocked so that neither the reads (column-major `d`) nor the writes
# (row-major condensed) stride through memory one cache line per element.
# `square` reproduces the `*DD *= *DD` pre-pass fastcluster applies for ward.D2.
function _fc_condense(d::AbstractMatrix{Float64}, N::Int, square::Bool)
    D = Vector{Float64}(undef, (N * (N - 1)) >> 1)
    B = 64
    @inbounds for jb in 1:B:N, ib in 1:B:jb
        jhi = min(jb + B - 1, N)
        ihi = min(ib + B - 1, N)
        for i in ib:ihi
            base = _fc_idx(N, i - 1, 0)
            for j in max(jb, i + 1):jhi
                v = d[i, j]
                D[base + j - 1] = square ? v * v : v
            end
        end
    end
    D
end

# fastcluster's `doubly_linked_list` over 0..N-1. `succ`/`pred` have N + 1
# slots (index N is the end sentinel) and are addressed as `succ[i + 1]`.
# `succ[i + 1] == 0` marks node i inactive, exactly as in the C++.
mutable struct _FCActiveList
    start::Int
    succ::Vector{Int}
    pred::Vector{Int}
end

function _FCActiveList(N::Int)
    succ = Vector{Int}(undef, N + 1)
    pred = Vector{Int}(undef, N + 1)
    @inbounds for i in 0:(N - 1)
        pred[i + 2] = i
        succ[i + 1] = i + 1
    end
    pred[1] = 0            # never accessed, as in the C++
    succ[N + 1] = 0        # never accessed, as in the C++
    _FCActiveList(0, succ, pred)
end

@inline function _fc_remove!(L::_FCActiveList, idx::Int)
    @inbounds if idx == L.start
        L.start = L.succ[idx + 1]
    else
        L.succ[L.pred[idx + 1] + 1] = L.succ[idx + 1]
        L.pred[L.succ[idx + 1] + 1] = L.pred[idx + 1]
    end
    @inbounds L.succ[idx + 1] = 0
    nothing
end

# The `f_*` update functions. `b` is the current D(i, idx2), `a` is D(i, idx1),
# and the expression text follows fastcluster.cpp operand for operand.
@inline _fc_f_complete(b::Float64, a::Float64) = b < a ? a : b
@inline _fc_f_average(b::Float64, a::Float64, s::Float64, t::Float64) = s * a + t * b
@inline _fc_f_weighted(b::Float64, a::Float64) = (a + b) * 0.5
@inline _fc_f_ward(b::Float64, a::Float64, c::Float64, s::Float64, t::Float64, v::Float64) =
    ((v + s) * a - v * c + (v + t) * b) / (s + t + v)

# One Lance-Williams update of D(i, idx2) from D(i, idx1), dispatched on the R
# method code. `c` is the merge distance (`min` in the C++), `s`/`t` are the
# method's size terms, `v` the size of cluster i (Ward only).
@inline function _fc_update(code::Int, b::Float64, a::Float64, c::Float64,
                            s::Float64, t::Float64, v::Float64)
    if code == _MC_COMPLETE
        return _fc_f_complete(b, a)
    elseif code == _MC_AVERAGE
        return _fc_f_average(b, a, s, t)
    elseif code == _MC_MCQUITTY
        return _fc_f_weighted(b, a)
    else # ward.D / ward.D2 (both METHOD_METR_WARD in fastcluster)
        return _fc_f_ward(b, a, c, s, t, v)
    end
end

"""
    _fc_nn_chain_core!(D, N, Val(code), members, z1, z2, zd)

Port of fastcluster's `NN_chain_core<method>`: Murtagh's nearest-neighbour
chain on the condensed matrix `D`, which is overwritten. Writes the N-1 raw
merges `(z1[k], z2[k], zd[k])` in the order the chain finds them, with
fastcluster's 0-based node numbers; `members` (Float64, as R passes them) is
updated in place for average/Ward. O(N^2) time, no allocation beyond the
chain and the active list. `code` is a type parameter so the method switch
folds away inside the O(N^2) loops, as the C++ template parameter does.
"""
function _fc_nn_chain_core!(D::Vector{Float64}, N::Int, ::Val{code},
                            members::Vector{Float64},
                            z1::Vector{Int}, z2::Vector{Int},
                            zd::Vector{Float64}) where {code}
    chain = Vector{Int}(undef, N)     # NN_chain[k] lives at chain[k + 1]
    tip = 0
    L = _FCActiveList(N)
    succ = L.succ
    sized = code == _MC_AVERAGE || code == _MC_WARD_D || code == _MC_WARD_D2
    idx1 = 0
    idx2 = 0
    min = 0.0

    @inbounds for j in 0:(N - 2)
        if tip <= 3
            idx1 = L.start
            chain[1] = idx1
            tip = 1

            idx2 = succ[idx1 + 1]
            min = D[_fc_idx(N, idx1, idx2)]
            i = succ[idx2 + 1]
            while i < N
                v = D[_fc_idx(N, idx1, i)]
                if v < min
                    min = v
                    idx2 = i
                end
                i = succ[i + 1]
            end
        else
            tip -= 3
            idx1 = chain[tip]          # NN_chain[tip - 1]
            idx2 = chain[tip + 1]      # NN_chain[tip]
            min = idx1 < idx2 ? D[_fc_idx(N, idx1, idx2)] : D[_fc_idx(N, idx2, idx1)]
        end

        while true
            chain[tip + 1] = idx2

            i = L.start
            while i < idx2
                v = D[_fc_idx(N, i, idx2)]
                if v < min
                    min = v
                    idx1 = i
                end
                i = succ[i + 1]
            end
            i = succ[idx2 + 1]
            rowbase = _fc_idx(N, idx2, 0)
            while i < N
                v = D[rowbase + i]
                if v < min
                    min = v
                    idx1 = i
                end
                i = succ[i + 1]
            end

            idx2 = idx1
            idx1 = chain[tip + 1]
            tip += 1
            idx2 != chain[tip - 1] || break     # NN_chain[tip - 2]
        end

        z1[j + 1] = idx1
        z2[j + 1] = idx2
        zd[j + 1] = min

        if idx1 > idx2
            idx1, idx2 = idx2, idx1
        end

        size1 = 0.0
        size2 = 0.0
        if sized
            size1 = members[idx1 + 1]
            size2 = members[idx2 + 1]
            members[idx2 + 1] += members[idx1 + 1]
        end

        # Remove the smaller index from the active nodes.
        _fc_remove!(L, idx1)

        s = 0.0
        t = 0.0
        if code == _MC_AVERAGE
            s = size1 / (size1 + size2)
            t = size2 / (size1 + size2)
        elseif code == _MC_WARD_D || code == _MC_WARD_D2
            s = size1
            t = size2
        end
        isward = code == _MC_WARD_D || code == _MC_WARD_D2

        # Range [start, idx1): D(i, idx2) from D(i, idx1).
        i = L.start
        while i < idx1
            v = isward ? members[i + 1] : 0.0
            k = _fc_idx(N, i, idx2)
            D[k] = _fc_update(code, D[k], D[_fc_idx(N, i, idx1)], min, s, t, v)
            i = succ[i + 1]
        end
        # Range (idx1, idx2): D(i, idx2) from D(idx1, i).
        base1 = _fc_idx(N, idx1, 0)
        while i < idx2
            v = isward ? members[i + 1] : 0.0
            k = _fc_idx(N, i, idx2)
            D[k] = _fc_update(code, D[k], D[base1 + i], min, s, t, v)
            i = succ[i + 1]
        end
        # Range (idx2, N): D(idx2, i) from D(idx1, i).
        base2 = _fc_idx(N, idx2, 0)
        i = succ[idx2 + 1]
        while i < N
            v = isward ? members[i + 1] : 0.0
            k = base2 + i
            D[k] = _fc_update(code, D[k], D[base1 + i], min, s, t, v)
            i = succ[i + 1]
        end
    end
    nothing
end

"""
    _fc_mst_linkage_core!(d, N, z1, z2, zd)

Port of fastcluster's `MST_linkage_core` (Rohlf's minimum-spanning-tree single
linkage). Reads the strict upper triangle of the full matrix `d` in place --
fastcluster likewise makes no working copy for `single` -- and writes the raw,
unsorted merges with 0-based node numbers.
"""
function _fc_mst_linkage_core!(d::AbstractMatrix{Float64}, N::Int,
                               z1::Vector{Int}, z2::Vector{Int}, zd::Vector{Float64})
    L = _FCActiveList(N)
    succ = L.succ
    dd = Vector{Float64}(undef, N)    # fastcluster's `d[i]` at dd[i + 1]

    idx2 = 1
    min = Inf
    @inbounds for i in 1:(N - 1)
        dd[i + 1] = d[1, i + 1]       # D[i-1] = D_(0, i)
        if dd[i + 1] < min
            min = dd[i + 1]
            idx2 = i
        end
    end
    z1[1] = 0
    z2[1] = idx2
    zd[1] = min

    @inbounds for j in 1:(N - 2)
        prev = idx2
        _fc_remove!(L, prev)

        idx2 = succ[1]                # active_nodes.succ[0]
        min = dd[idx2 + 1]
        i = idx2
        while i < prev
            tmp = d[i + 1, prev + 1]  # D_(i, prev_node)
            if tmp < dd[i + 1]
                dd[i + 1] = tmp
            end
            if dd[i + 1] < min
                min = dd[i + 1]
                idx2 = i
            end
            i = succ[i + 1]
        end
        while i < N
            tmp = d[prev + 1, i + 1]  # D_(prev_node, i)
            if dd[i + 1] > tmp
                dd[i + 1] = tmp
            end
            if dd[i + 1] < min
                min = dd[i + 1]
                idx2 = i
            end
            i = succ[i + 1]
        end
        z1[j + 1] = prev
        z2[j + 1] = idx2
        zd[j + 1] = min
    end
    nothing
end

# fastcluster's `union_find`: parent[] over 2N-1 nodes (0-based at p[x + 1]),
# 0 meaning "root", new parents numbered from N. Path compression does not
# change any answer, but it is kept so the port mirrors the C++.
@inline function _fc_find!(parent::Vector{Int}, idx::Int)
    @inbounds if parent[idx + 1] != 0
        p = idx
        idx = parent[idx + 1]
        if parent[idx + 1] != 0
            while true
                idx = parent[idx + 1]
                parent[idx + 1] == 0 && break
            end
            while true
                tmp = parent[p + 1]
                parent[p + 1] = idx
                p = tmp
                parent[p + 1] != idx || break
            end
        end
    end
    idx
end

"""
    _fc_generate_R_dendrogram(z1, z2, zd, N) -> (merge, height, order)

Port of `generate_R_dendrogram<false>` + `order_nodes` from
fastcluster_R.cpp: stable-sort the raw merges by height (`<` only), relabel
each merge's representatives to cluster ids through the union-find, order each
pair by internal id (leaves 0..N-1 before compound nodes N..2N-2), convert to
R's signed convention, and derive `order` from the node sizes.
"""
function _fc_generate_R_dendrogram(z1::Vector{Int}, z2::Vector{Int},
                                   zd::Vector{Float64}, N::Int)
    # std::stable_sort(Z2[0], Z2[N-1]) with `a.dist < b.dist`. Any stable sort
    # gives the same permutation for the same strict weak order.
    perm = sortperm(zd; alg=Base.Sort.MergeSort, lt=(a, b) -> a < b)

    parent = zeros(Int, 2N - 1)
    nextparent = N
    merge = Matrix{Int}(undef, N - 1, 2)
    height = Vector{Float64}(undef, N - 1)
    node_size = Vector{Int}(undef, N - 1)
    @inbounds for i in 0:(N - 2)
        k = perm[i + 1]
        node1 = _fc_find!(parent, z1[k])
        node2 = _fc_find!(parent, z2[k])
        parent[node1 + 1] = nextparent
        parent[node2 + 1] = nextparent
        nextparent += 1
        if node1 > node2
            node1, node2 = node2, node1
        end
        merge[i + 1, 1] = node1 < N ? -node1 - 1 : node1 - N + 1
        merge[i + 1, 2] = node2 < N ? -node2 - 1 : node2 - N + 1
        height[i + 1] = zd[k]
        sz1 = node1 < N ? 1 : node_size[node1 - N + 1]
        sz2 = node2 < N ? 1 : node_size[node2 - N + 1]
        node_size[i + 1] = sz1 + sz2
    end

    order = _fc_order_nodes(merge, node_size, N)
    merge, height, order
end

# Port of `order_nodes`: an explicit stack of (output position, node), the
# first child written at `pos` and the second child at `pos + size(first)`.
function _fc_order_nodes(merge::Matrix{Int}, node_size::Vector{Int}, N::Int)
    order = Vector{Int}(undef, N)
    qpos = Vector{Int}(undef, max(N ÷ 2, 1))
    qnode = Vector{Int}(undef, max(N ÷ 2, 1))
    qpos[1] = 0
    qnode[1] = N - 2
    idx = 1
    @inbounds while true
        idx -= 1
        pos = qpos[idx + 1]
        parent = qnode[idx + 1]

        child = merge[parent + 1, 1]
        if child < 0
            order[pos + 1] = -child
            pos += 1
        else
            qpos[idx + 1] = pos
            qnode[idx + 1] = child - 1
            idx += 1
            pos += node_size[child]
        end
        child = merge[parent + 1, 2]
        if child < 0
            order[pos + 1] = -child
        else
            qpos[idx + 1] = pos
            qnode[idx + 1] = child - 1
            idx += 1
        end
        idx > 0 || break
    end
    order
end

# The `fastcluster` R entry point for the methods it routes to NN_chain_core
# and MST_linkage_core. Inputs are already validated by `hclust`.
function _hclust_fastcluster(d::AbstractMatrix{Float64}, N::Int, code::Int,
                             members, labels, distmethod)
    z1 = Vector{Int}(undef, N - 1)
    z2 = Vector{Int}(undef, N - 1)
    zd = Vector{Float64}(undef, N - 1)
    if code == _MC_SINGLE
        _fc_mst_linkage_core!(d, N, z1, z2, zd)
    else
        # R passes members (as doubles, default all ones) only for average and
        # the Wards; complete and mcquitty never read them.
        mem = members === nothing ? ones(Float64, N) : Vector{Float64}(members)
        D = _fc_condense(d, N, code == _MC_WARD_D2)
        _fc_nn_chain_core!(D, N, Val(code), mem, z1, z2, zd)
        # fastcluster tests FE_INVALID after the loop and reports "NaN
        # dissimilarity value in intermediate results." A NaN, once produced,
        # survives in D (a removed row is never rewritten and the updates
        # propagate it), so one scan finds it. Only an update with arithmetic
        # can create one from finite input (e.g. Ward's Inf - Inf on
        # overflowing distances); complete linkage only copies values.
        if code != _MC_COMPLETE && any(isnan, D)
            throw(ArgumentError("NaN dissimilarity value in intermediate results."))
        end
        D = nothing
    end
    if code == _MC_WARD_D2
        # Z2.sqrt() runs before the stable sort, so ties created by the square
        # root are broken by the sort exactly as in R.
        @inbounds for k in eachindex(zd)
            zd[k] = sqrt(zd[k])
        end
    end
    merge, height, order = _fc_generate_R_dendrogram(z1, z2, zd, N)
    lbl = labels === nothing ? String[] : String.(labels)
    HclustResult(merge, height, order, lbl, _HCLUST_METHODS[code], distmethod)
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
        # R's `is.unsorted` compares with `<`, so -0.0 and 0.0 count as equal;
        # Julia's default `isless` would reject a tree with heights [0.0, -0.0].
        # NaN is rejected separately: `<` is false both ways, so `issorted`
        # alone would pass [1.0, NaN, 3.0], which R's is.unsorted rejects.
        (!any(isnan, hc.height) && issorted(hc.height; lt = <)) ||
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
