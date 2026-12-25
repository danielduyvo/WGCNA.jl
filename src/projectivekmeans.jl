# Projective k-means: splits genes into blocks before network construction.
#
# Both versions share one core. `Xs` holds one scaled matrix per set, and the distance of a
# gene to a center is combined over sets.

_scaled(x) = _r_scale(Matrix{Float64}(x))
_dissim_from_cor!(C, unsigned) = unsigned ? map!(c -> 1 - abs(c), C, C) : map!(c -> 1 - c, C, C)

# Distances (centers x genes), the mean over sets or the largest.
function _center_dist(centers, which, Xs, unsigned, useMean)
    D = _dissim_from_cor!(_cor(centers[1][:, which], Xs[1]), unsigned)
    for s in 2:length(Xs)
        E = _dissim_from_cor!(_cor(centers[s][:, which], Xs[s]), unsigned)
        useMean ? (D .+= E) : map!((a, b) -> isnan(a) ? b : isnan(b) ? a : max(a, b), D, D, E)
    end
    useMean && length(Xs) > 1 && (D ./= length(Xs))
    D
end

# Each gene's distance to its own center, penalized when that cluster exceeds the preferred size.
function _member_dist!(out, dst, membership, sizes, isChanged, preferredSize, power)
    factor = map(sizes) do n
        isfinite(power) ? max(1.0, (n / preferredSize)^power) : n > preferredSize ? Inf : 1.0
    end
    @inbounds for g in eachindex(membership)
        c = membership[g]
        isChanged[c] || continue
        out[g] = isfinite(factor[c]) ? dst[c, g] * factor[c] : 10 + dst[c, g]
    end
    out
end

_cluster_sizes(membership, k) = (n = zeros(Int, k); foreach(c -> n[c] += 1, membership); n)

function _projective_kmeans(Xs::Vector{Matrix{Float64}}, nCenters::Int, rng::RRNG; preferredSize, sizePenaltyPower,
                            unsigned::Bool, useMean::Bool, maxIterations, verbose, indent)
    p = size(Xs[1], 2)
    1 <= nCenters <= p || throw(ArgumentError("nCenters must be between 1 and the number of genes."))
    membership = mod1.(r_sample(rng, p), nCenters)
    centers = [zeros(size(X, 1), nCenters) for X in Xs]
    dst = zeros(nCenters, p)
    own = zeros(p)
    changed = 1:nCenters
    member(m, sizes, isChanged, out) = _member_dist!(out, dst, m, sizes, isChanged, preferredSize, sizePenaltyPower)
    iteration = 0
    while !isempty(changed) && iteration < maxIterations
        iteration += 1
        verbose > 1 && println("  "^indent, " ..iteration ", iteration)
        genes = [Int[] for _ in 1:nCenters]
        foreach(g -> push!(genes[membership[g]], g), 1:p)
        for (C, X) in zip(centers, Xs)
            _parallel(length(changed), 0) do next
                while (i = next()) > 0
                    C[:, changed[i]] = alignedFirstPC(X[:, genes[changed[i]]])
                end
            end
        end
        dst[changed, :] = _center_dist(centers, changed, Xs, unsigned, useMean)
        member(membership, length.(genes), in.(1:nCenters, Ref(changed)), own)
        changed = 1:0
        near = minWhichMin(dst)
        any(isnan, near.min) &&
            throw(ArgumentError("Some genes are constant, so their distance to clusters is undefined. Remove them first."))
        any(own .> near.min) || break

        proposed = Int.(near.which)
        moved = findall(proposed .!= membership)
        while !isempty(moved)
            new = member(proposed, _cluster_sizes(proposed, nCenters), trues(nCenters), zeros(p))
            worse = moved[new[moved] .> own[moved]]
            isempty(worse) && break
            # Undo the worst three fifths of the moves that did not pay off.
            back = worse[sortperm(own[worse] .- new[worse])[1:ceil(Int, length(worse) * 3 / 5)]]
            proposed[back] = membership[back]
            moved = findall(proposed .!= membership)
        end
        isempty(moved) && break
        keep = sort(unique(proposed))
        # R means to list the clusters that changed, but ranks them among themselves: with m
        # of them it recomputes centers 1:m, whichever they are. Results depend on it.
        changed = 1:count(in(keep), union(membership[moved], proposed[moved]))
        if length(keep) < nCenters
            verbose > 1 && println("  "^indent, "  ..dropping ", nCenters - length(keep), " empty clusters.")
            centers = [C[:, keep] for C in centers]
            dst = dst[keep, :]
            nCenters = length(keep)
        end
        membership = [searchsortedfirst(keep, c) for c in proposed]
    end
    membership, centers
end

# The pair of clusters to merge: nearest first, subject to `fits`. Clusters are `slots`.
function _nearest_pair(D, slots, fits)
    best, pair, nEqual = Inf, (0, 0), 0
    @inbounds for (b, j) in enumerate(slots), a in 1:(b - 1)
        d = D[slots[a], j]
        d < best && fits(slots[a], j) && ((best, pair) = (d, (slots[a], j)))
    end
    pair == (0, 0) && return nothing
    @inbounds for (b, j) in enumerate(slots), a in 1:(b - 1)
        nEqual += D[slots[a], j] == best
    end
    nEqual == 1 && return pair
    # Tied pairs: R sorts the whole matrix and takes every second entry.
    n = length(slots)
    M = _setdiag!(D[slots, slots], 10.0)
    for o in sortperm(vec(M))[2:2:(n * (n - 1))]
        jj, ii = divrem(o - 1, n) .+ 1
        ii != jj && fits(slots[ii], slots[jj]) && return minmax(slots[ii], slots[jj])
    end
    nothing
end

# Merge the nearest clusters of fewer than `maxSize` genes while `fits(total size)`.
# A merged cluster keeps the lower of the two numbers. Changes its arguments. With
# `stopAtFull`, clusters numbered after one that is already full are left alone.
function _merge_small_clusters!(membership, sizes, centers, Xs, maxSize, fits, unsigned; stopAtFull=false, verbose, indent)
    k = length(sizes)
    alive = trues(k)
    small() = findall(i -> alive[i] && sizes[i] < maxSize, 1:k)
    slots = small()
    D = fill(NaN, k, k)
    length(slots) > 1 && (D[slots, slots] = _center_dist(centers, slots, [C[:, slots] for C in centers], unsigned, false))
    while length(slots) > 1
        full = stopAtFull ? something(findfirst(i -> alive[i] && sizes[i] >= maxSize, 1:k), k + 1) : k + 1
        pair = _nearest_pair(D, slots, (i, j) -> max(i, j) < full && fits(sizes[i] + sizes[j]))
        pair === nothing && break
        i, j = pair
        membership[membership .== j] .= i
        sizes[i] += sizes[j]
        alive[j] = false
        verbose > 3 && println("  "^indent, "  ..merged two clusters whose combined size is ", sizes[i])
        genes = findall(==(i), membership)
        for (C, X) in zip(centers, Xs)
            C[:, i] = alignedFirstPC(X[:, genes])
        end
        slots = small()
        if i in slots
            d = vec(_center_dist(centers, [i], [C[:, slots] for C in centers], unsigned, false))
            D[slots, i] = d
            D[i, slots] = d
        end
    end
    number = cumsum(alive)
    [number[c] for c in membership], [C[:, alive] for C in centers]
end

function _kmeans_options(networkType, preferredSize, sizePenaltyPower, maxIterations)
    _check_network_type(networkType)
    preferredSize > 0 || throw(ArgumentError("preferredSize must be positive."))
    sizePenaltyPower >= 0 || throw(ArgumentError("sizePenaltyPower must be non-negative."))
    maxIterations >= 1 || throw(ArgumentError("maxIterations must be positive."))
    networkType == "unsigned"
end

_spread_clusters(clusters, good) = (out = zeros(Int, length(good)); out[good] = clusters; out)

"""
    projectiveKMeans(datExpr; preferredSize=5000, nCenters=nothing, sizePenaltyPower=4,
        networkType="unsigned", randomSeed=54321, checkData=true, imputeMissing=true,
        maxIterations=1000, verbose=0) -> (clusters, centers)

Cluster genes (columns) around first principal components, then merge neighbouring clusters
while they hold at most `preferredSize` genes. Clusters above that size are penalized by
`(size / preferredSize)^sizePenaltyPower`. `nCenters` starts at `min(p / 20,
preferredSize^2 / p)`. `randomSeed` is a seed or an [`RRNG`](@ref).

Genes removed by `checkData` get cluster 0; R leaves them out of the result. Missing entries
are imputed, or become 0.

Inherited from R: after genes move, the centers recomputed are the first few, not those that
changed, so the iteration can stop with outdated centers.

Each iteration costs O(k p n) for the distances plus the decompositions of the recomputed
clusters, O(p n min(n, p)) in all.
"""
function projectiveKMeans(datExpr::AbstractMatrix{<:Real}; preferredSize::Real=5000,
        nCenters::Union{Nothing,Integer}=nothing, sizePenaltyPower::Real=4, networkType::AbstractString="unsigned",
        randomSeed::Union{Nothing,Integer,RRNG}=54321, checkData::Bool=true, imputeMissing::Bool=true,
        maxIterations::Integer=1000, verbose::Integer=0, indent::Integer=0)
    unsigned = _kmeans_options(networkType, preferredSize, sizePenaltyPower, maxIterations)
    verbose > 0 && println("  "^indent, "Projective K-means:")
    X = _scaled(datExpr)
    imputeMissing && any(isnan, X) && (X = Matrix(impute_knn(X')'))
    good = trues(size(X, 2))
    if checkData
        gsg = goodSamplesGenes(X; verbose=verbose - 1, indent=indent + 1)
        good = gsg.goodGenes
        gsg.allOK || (X = X[gsg.goodSamples, good])
    end
    replace!(X, NaN => 0.0)
    p = size(X, 2)
    k = nCenters === nothing ? max(1, floor(Int, min(p / 20, preferredSize^2 / p))) : Int(nCenters)
    rng = _as_rrng(something(randomSeed, _random_seed()))
    membership, centers = _projective_kmeans([X], k, rng; preferredSize=preferredSize, sizePenaltyPower=sizePenaltyPower,
        unsigned=unsigned, useMean=false, maxIterations=maxIterations, verbose=verbose, indent=indent)
    sizes = _cluster_sizes(membership, size(centers[1], 2))
    clusters, centers = _merge_small_clusters!(membership, sizes, centers, [X], preferredSize, <=(preferredSize), unsigned;
                                               verbose=verbose, indent=indent)
    (clusters=_spread_clusters(clusters, good), centers=centers[1])
end

"""
    sizeRestrictedClusterMerge(datExpr, clusters; clusterSizes=nothing, centers=nothing,
                               maxSize, networkType="unsigned") -> (clusters, centers)

Repeatedly merge the two nearest clusters whose combined size is at most `maxSize`. Distance
is one minus the (absolute, if unsigned) correlation of the cluster centers. Clusters must
be numbered `1:k`. As in R, `centers` are used only together with `clusterSizes`, and
otherwise are first principal components.

O(k^2) per merge; R sorts all k^2 distances each time.
"""
function sizeRestrictedClusterMerge(datExpr::AbstractMatrix{<:Real}, clusters::AbstractVector{<:Integer};
        clusterSizes=nothing, centers=nothing, maxSize::Real, networkType::AbstractString="unsigned",
        verbose::Integer=0, indent::Integer=0)
    _check_network_type(networkType)
    size(datExpr, 2) == length(clusters) || throw(ArgumentError(
        "Number of variables (columns) in 'datExpr' and length of 'clusters' are not the same."))
    levels = sort(unique(clusters))
    levels == 1:length(levels) || throw(ArgumentError("Clusters must be numbered 1, 2, ... without gaps."))
    X = Matrix{Float64}(datExpr)
    k = length(levels)
    if clusterSizes !== nothing
        length(clusterSizes) == k || throw(ArgumentError("'clusterSizes' must have one entry per cluster."))
    end
    if clusterSizes === nothing || centers === nothing
        centers = zeros(size(X, 1), k)
        for c in 1:k
            x = X[:, clusters .== c]
            centers[:, c] = size(x, 2) > 1 ? alignedFirstPC(x) : _r_scale(x) ./ (count(isfinite, x) - 1)
        end
    end
    size(centers) == (size(X, 1), k) || throw(ArgumentError("'centers' must have one row per sample and one column per cluster."))
    sizes = clusterSizes === nothing ? _cluster_sizes(clusters, k) : collect(Int, clusterSizes)
    c, m = _merge_small_clusters!(collect(Int, clusters), sizes, [Matrix{Float64}(centers)], [X], maxSize, <=(maxSize),
                                  networkType == "unsigned"; verbose=verbose, indent=indent)
    (clusters=c, centers=m[1])
end

"""
    consensusProjectiveKMeans(multiExpr; preferredSize=5000, nCenters=nothing, sizePenaltyPower=4,
        networkType="unsigned", randomSeed=54321, checkData=true, imputeMissing=true,
        useMean=length(multiExpr) > 3, maxIterations=1000, verbose=0)
        -> (clusters, centers, unmergedClusters, unmergedCenters)

[`projectiveKMeans`](@ref) on several sets at once. The distance of a gene to a center is the
mean over sets with `useMean`, else the largest; merging always uses the largest. `nCenters`
starts at `min(p / 20, 100 p / preferredSize)`. Centers come as one matrix per set.

`clusters` has 0 for genes removed by `checkData` (`NA` in R), while `unmergedClusters`
covers the kept genes only. Merged clusters stay strictly below `preferredSize`.

Inherited from R: imputing missing data resets the random stream, so `randomSeed` then has
no effect. Once a cluster has reached `preferredSize`, small clusters numbered after it are
not merged any more, which can leave more clusters than necessary.
"""
function consensusProjectiveKMeans(multiExpr::MultiData; preferredSize::Real=5000,
        nCenters::Union{Nothing,Integer}=nothing, sizePenaltyPower::Real=4, networkType::AbstractString="unsigned",
        randomSeed::Union{Nothing,Integer,RRNG}=54321, checkData::Bool=true, imputeMissing::Bool=true,
        useMean::Bool=length(multiExpr) > 3, maxIterations::Integer=1000, verbose::Integer=0, indent::Integer=0)
    unsigned = _kmeans_options(networkType, preferredSize, sizePenaltyPower, maxIterations)
    verbose > 0 && println("  "^indent, "Consensus projective K-means:")
    p = checkSets(multiExpr).nGenes
    k = nCenters === nothing ? max(1, floor(Int, min(p / 20, 100p / preferredSize))) : Int(nCenters)
    Xs = [_scaled(s.data) for s in multiExpr]
    good = trues(p)
    if checkData
        gsg = goodSamplesGenesMS(MultiData(Xs); verbose=verbose - 1, indent=indent + 1)
        good = gsg.goodGenes
        gsg.allOK || (Xs = [_r_scale(X[s, good]) for (X, s) in zip(Xs, gsg.goodSamples)])
    end
    rng = _as_rrng(something(randomSeed, _random_seed()))
    for (s, X) in enumerate(Xs)
        any(isnan, X) || continue
        if imputeMissing
            rng = RRNG(362436069)
            Xs[s] = Matrix(impute_knn(X'; rng_seed=rng)')
        else
            replace!(X, NaN => 0.0)
        end
    end
    membership, centers = _projective_kmeans(Xs, k, rng; preferredSize=preferredSize, sizePenaltyPower=sizePenaltyPower,
        unsigned=unsigned, useMean=useMean, maxIterations=maxIterations, verbose=verbose, indent=indent)
    unmerged, unmergedCenters = copy(membership), copy.(centers)
    sizes = _cluster_sizes(membership, size(centers[1], 2))
    clusters, centers = _merge_small_clusters!(membership, sizes, centers, Xs, preferredSize, <(preferredSize), unsigned;
                                               stopAtFull=true, verbose=verbose, indent=indent)
    (clusters=_spread_clusters(clusters, good), centers=centers, unmergedClusters=unmerged, unmergedCenters=unmergedCenters)
end
