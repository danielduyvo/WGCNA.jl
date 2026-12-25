# Other adjacency functions, generalized and partial topological overlap, and
# nearest-neighbour connectivity (R/Functions.R, R/blockwiseModulesC.R).

const _NETWORK_TYPES = ("unsigned", "signed", "signed hybrid")

_check_network_type(t) = t in _NETWORK_TYPES ? t :
    throw(ArgumentError("Unrecognized networkType=\"$t\"; expected one of $(join(_NETWORK_TYPES, ", "))."))

function _cor_to_adjacency!(C::Matrix{Float64}, type, power)
    _check_network_type(type)
    f = type == "unsigned" ? (c -> abs(c)^power) : type == "signed" ? (c -> ((1 + c) / 2)^power) :
        (c -> (c < 0 ? 0.0 : c)^power)
    map!(f, C, C)
end

"Hard-threshold adjacency: 1 where `abs(corMat) >= threshold`, 0 elsewhere and on the diagonal."
function signumAdjacencyFunction(corMat::AbstractMatrix{<:Real}, threshold::Real)
    A = [isnan(c) ? NaN : Float64(abs(c) >= threshold) for c in corMat]
    _setdiag!(A, 0.0)
end

"Sigmoid adjacency `1 / (1 + exp(-alpha * (ss - mu)))`, elementwise."
sigmoidAdjacencyFunction(ss; mu::Real=0.8, alpha::Real=20) = @. 1 / (1 + exp(-alpha * (ss - mu)))

"""
    unsignedAdjacency(datExpr, datExpr2=nothing; power=6, corFnc="cor", corOptions=(;))

`abs(corFnc(datExpr[, datExpr2]))^power`.
"""
function unsignedAdjacency(datExpr::AbstractMatrix{<:Real}, datExpr2=nothing; power::Real=6, corFnc="cor", corOptions=(;))
    datExpr = _float(datExpr)
    C = datExpr2 === nothing ? _pairwise(_cor_function(corFnc))(datExpr; _cor_options(corOptions)...) :
        _assoc_function(corFnc, corOptions)(datExpr, _colmat(datExpr2))
    abs.(C) .^ power
end

"""
    GTOMdist(adjMat; degree=1) -> Matrix

Generalized topological overlap dissimilarity (Yip and Horvath 2007) of an *unweighted*
network: nodes are compared by the neighbours they share within `degree` steps. O(degree p^3).
"""
function GTOMdist(adjMat::AbstractMatrix{<:Real}; degree::Real=1)
    p = size(adjMat, 1)
    p == size(adjMat, 2) || throw(ArgumentError("adjMat must be square."))
    degree >= 0 && isinteger(degree) || throw(ArgumentError("'degree' must be a positive integer."))
    A = Matrix{Float64}(adjMat)
    for j in 1:p, i in (j + 1):p
        0 <= A[i, j] <= 1 || throw(ArgumentError("Entries of the adjacency matrix are not between 0 and 1."))
        A[i, j] == A[j, i] || throw(ArgumentError("Given adjacency matrix is not symmetric."))
    end
    B = A
    for _ in 2:degree
        B = copy(B)
        for i in 1:p
            B[i, i] += 1
        end
        B = B * A                       # paths of length <= degree
    end
    R = _setdiag!(Float64.(B .> 0), 0.0)
    S = R * R'
    out = Matrix{Float64}(undef, p, p)
    for j in 1:p, i in 1:p
        out[i, j] = i == j ? 0.0 : 1 - (S[i, j] + A[i, j]) / (min(S[i, i], S[j, j]) + 1 - A[i, j])
    end
    out
end

"""
    vectorTOM(datExpr, vect; subtract1=false, blockSize=2000, corFnc="cor", corOptions=(;),
              networkType="unsigned", power=6, verbose=0) -> Matrix

Topological overlap of every gene in `datExpr` with each column of `vect`, in memory
O(p blockSize). `subtract1` is for vectors that are themselves columns of `datExpr`. The
entry of such a vector with itself is not a meaningful overlap.

R fails for a single vector, and whenever the last block holds a single gene.
"""
function vectorTOM(datExpr::AbstractMatrix{<:Real}, vect::AbstractVecOrMat{<:Real}; subtract1::Bool=false,
                   blockSize::Integer=2000, corFnc="cor", corOptions=(;), networkType::AbstractString="unsigned",
                   power::Real=6, verbose::Integer=0, indent::Integer=0)
    datExpr = _float(datExpr)
    V = _colmat(vect)
    size(V, 1) == size(datExpr, 1) ||
        throw(ArgumentError("numbers of samples in 'vect' and 'datExpr' must be the same."))
    size(V, 2) <= blockSize || throw(ArgumentError("number of columns in 'vect' is larger than blockSize."))
    f = _assoc_function(corFnc, corOptions)
    aV = _cor_to_adjacency!(f(datExpr, V), networkType, power)
    p, q = size(aV)
    kV = [sum(_nn(c); init=0.0) - subtract1 for c in eachcol(aV)]
    T = Matrix{Float64}(undef, p, q)
    for first_ in 1:blockSize:p
        block = first_:min(first_ + blockSize - 1, p)
        E = _cor_to_adjacency!(f(datExpr[:, block], datExpr), networkType, power)
        num = E * aV
        for (i, g) in enumerate(block)
            kE = sum(_nn(view(E, i, :)); init=0.0) - 1
            for j in 1:q
                T[g, j] = (num[i, j] - subtract1 * aV[g, j]) / (min(kV[j], kE) + 1 - aV[g, j])
            end
        end
        verbose > 0 && println("  "^indent, "vectorTOM: ", last(block), " of ", p, " genes done")
    end
    T
end

"""
    subsetTOM(datExpr, subset; corFnc="cor", corOptions=(;), weights=nothing,
              networkType="unsigned", power=6) -> Matrix

Topological overlap among the genes in `subset` (indices or a mask), with neighbours taken
from all of `datExpr`. O(p k n + p k^2) for `k` genes in the subset.
"""
function subsetTOM(datExpr::AbstractMatrix{<:Real}, subset::AbstractVector; corFnc="cor", corOptions=(;),
                   weights=nothing, networkType::AbstractString="unsigned", power::Real=6,
                   verbose::Integer=0, indent::Integer=0)
    datExpr = _float(datExpr)
    _check_network_type(networkType)
    sel = _nonneg_indices(subset, size(datExpr, 2), "subset")
    isempty(sel) && throw(ArgumentError("'subset' is empty."))
    A = adjacency(datExpr; weights=weights, selectCols=sel, power=power, type=networkType, corFnc=corFnc, corOptions=corOptions)
    replace!(A, NaN => 0.0)
    N = A' * A
    k = vec(sum(A; dims=1))
    [i == j ? 1.0 : (N[i, j] - A[sel[i], j]) / (min(k[i], k[j]) - A[sel[i], j]) for i in eachindex(sel), j in eachindex(sel)]
end

"""
    TOMsimilarityFromExpr(datExpr; weights=nothing, corType="pearson", networkType="unsigned",
        power=6, TOMType="signed", TOMDenom="min", maxPOutliers=1, quickCor=0,
        pearsonFallback="individual", cosineCorrelation=false, replaceMissingAdjacencies=false,
        suppressTOMForZeroAdjacencies=false, suppressNegativeTOM=false, nThreads=0) -> Matrix

Topological overlap directly from expression data. `corType` is `"pearson"` or `"bicor"`
(which ignores `weights`); `TOMType="none"` returns the adjacency.

`TOMType="signed"` on an unsigned network, and `"signed Nowick"` on any network, keep the
sign of the correlation in the adjacency. As in R, `"signed 2"` and `"signed Nowick 2"` do
not, so on an unsigned network they equal `"unsigned 2"`.

Undefined correlations (constant genes) are an error unless `replaceMissingAdjacencies`,
which makes them adjacency 0. In R that option has no effect and the whole result is `NA`.
"""
function TOMsimilarityFromExpr(datExpr::AbstractMatrix{<:Real}; weights=nothing, corType::AbstractString="pearson",
        networkType::AbstractString="unsigned", power::Real=6, TOMType::AbstractString="signed",
        TOMDenom::AbstractString="min", maxPOutliers::Real=1, quickCor::Real=0,
        pearsonFallback::AbstractString="individual", cosineCorrelation::Bool=false,
        replaceMissingAdjacencies::Bool=false, suppressTOMForZeroAdjacencies::Bool=false,
        suppressNegativeTOM::Bool=false, nThreads::Integer=0, verbose::Integer=0, indent::Integer=0)
    datExpr = _float(datExpr)
    o = _tom_options(; corType, networkType, TOMType, TOMDenom, maxPOutliers, quickCor, pearsonFallback, cosineCorrelation,
                     replaceMissingAdjacencies, suppressTOMForZeroAdjacencies, suppressNegativeTOM)
    1 <= power <= 30 || throw(ArgumentError("power must be between 1 and 30."))
    W = _checkAndScaleWeights(weights, datExpr; scaleByMax=false)
    _tom_from_expr(datExpr, W, power, o; nThreads=nThreads, verbose=verbose, indent=indent)
end

# Checked options for _tom_from_expr, which blockwise functions call once per block.
function _tom_options(; o...)
    o = NamedTuple(o)
    o.corType in ("pearson", "bicor") ||
        throw(ArgumentError("Invalid corType=\"$(o.corType)\"; expected \"pearson\" or \"bicor\"."))
    o.TOMType in _TOM_TYPES || throw(ArgumentError("Unrecognized TOMType=\"$(o.TOMType)\"."))
    o.TOMDenom in _TOM_DENOMS || throw(ArgumentError("Unrecognized TOMDenom=\"$(o.TOMDenom)\"."))
    _check_network_type(o.networkType)
    0 <= o.maxPOutliers <= 1 || throw(ArgumentError("maxPOutliers must be between 0 and 1."))
    o.quickCor >= 0 || throw(ArgumentError("quickCor must be non-negative."))
    o
end

function _tom_from_expr(datExpr, W, power, o; nThreads=0, verbose=0, indent=0)
    (; corType, networkType, TOMType, quickCor) = o
    verbose > 0 && println("  "^indent, "TOM calculation: adjacency..")
    C = corType == "pearson" ?
        _cor(datExpr; weights_x=W, quick=quickCor, cosine=o.cosineCorrelation, nThreads=nThreads) :
        _bicor(datExpr; maxPOutliers=o.maxPOutliers, quick=quickCor, pearsonFallback=o.pearsonFallback,
              cosine=o.cosineCorrelation, nThreads=nThreads)
    if any(isnan, C)
        o.replaceMissingAdjacencies || throw(ArgumentError(
            "Some correlations are undefined (constant or empty genes). Remove those genes, e.g. with goodGenes, " *
            "or set replaceMissingAdjacencies=true."))
        replace!(C, NaN => networkType == "signed" ? -1.0 : 0.0)
    end
    if TOMType == "signed Nowick" || (TOMType == "signed" && networkType == "unsigned")
        map!(c -> copysign(abs(c)^power, c), C, C)
    else
        _cor_to_adjacency!(C, networkType, power)
    end
    TOMType == "none" && return _setdiag!(C, 1.0)
    verbose > 0 && println("  "^indent, "TOM calculation: overlap..")
    _tom_from_adjacency!(C, TOMType, o.TOMDenom, o.suppressTOMForZeroAdjacencies, o.suppressNegativeTOM)
end

"""
    clusterCoef(adjMat) -> Vector

Cluster coefficient of each node of a weighted network; 0 for nodes without two neighbours. O(p^3).
"""
function clusterCoef(adjMat::AbstractMatrix{<:Real})
    any(isnan, adjMat) && throw(ArgumentError("adjMat contains missing values."))
    A = Matrix{Float64}(adjMat)
    checkAdjMat(A)
    _setdiag!(A, 0.0)
    all(a -> 0 <= a <= 1, A) || throw(ArgumentError("The adjacency matrix contains entries larger than 1 or smaller than 0."))
    B = A * A'
    map(axes(A, 1)) do i
        a = view(A, :, i)
        edges = sum(a)^2 - sum(abs2, a)
        edges == 0 ? 0.0 : dot(view(B, :, i), a) / edges
    end
end

# Genes against which neighbours are sought: all, or `nLinks` drawn at random.
function _neighbor_pool(X, sampleLinks, nLinks, setSeed)
    p = size(X, 2)
    something(sampleLinks, p > nLinks) || return nothing
    order = sortperm([-_sd_narm(c) for c in eachcol(X)])
    order[r_sample(_as_rrng(something(setSeed, _random_seed())), p, min(nLinks, p))]
end

function _nearest_connectivity(X, pool, nNeighbors, power, type, f, blockSize)
    p = size(X, 2)
    P = pool === nothing ? X : X[:, pool]
    0 <= nNeighbors < size(P, 2) || throw(ArgumentError(
        "nNeighbors must be smaller than the number of genes searched ($(size(P, 2)))."))
    inPool = pool === nothing ? trues(p) : in(Set(pool)).(1:p)
    out = Vector{Float64}(undef, p)
    for first_ in 1:blockSize:p
        block = first_:min(first_ + blockSize - 1, p)
        A = _cor_to_adjacency!(f(P, X[:, block]), type, power)
        replace!(A, NaN => 0.0)
        for (j, g) in enumerate(block)
            # The gene itself, with adjacency 1, is among the neighbours if it is in the pool.
            out[g] = sum(partialsort!(view(A, :, j), 1:(nNeighbors + 1); rev=true)) - inPool[g]
        end
    end
    out
end

"""
    nearestNeighborConnectivity(datExpr; nNeighbors=50, power=6, type="unsigned", corFnc="cor",
        corOptions=(;), blockSize=1000, sampleLinks=nothing, nLinks=5000, setSeed=38457) -> Vector

Sum of each gene's `nNeighbors` strongest adjacencies. With more than `nLinks` genes, or
`sampleLinks=true`, neighbours are sought among `nLinks` random genes chosen with `setSeed`
(`nothing` for a different choice every time).
"""
function nearestNeighborConnectivity(datExpr::AbstractMatrix{<:Real}; nNeighbors::Integer=50, power::Real=6,
        type::AbstractString="unsigned", corFnc="cor", corOptions=(;), blockSize::Integer=1000,
        sampleLinks::Union{Nothing,Bool}=nothing, nLinks::Integer=5000, setSeed::Union{Nothing,Integer}=38457,
        verbose::Integer=0, indent::Integer=0)
    datExpr = _float(datExpr)
    pool = _neighbor_pool(datExpr, sampleLinks, nLinks, setSeed)
    _nearest_connectivity(datExpr, pool, nNeighbors, power, type, _assoc_function(corFnc, corOptions), blockSize)
end

"""
    nearestNeighborConnectivityMS(multiExpr; power=6, setSeed=36492, ...) -> Matrix (genes x sets)

[`nearestNeighborConnectivity`](@ref) in each set, with one random gene pool for all of
them. `power` may have one entry per set.
"""
function nearestNeighborConnectivityMS(multiExpr::MultiData; nNeighbors::Integer=50, power=6,
        type::AbstractString="unsigned", corFnc="cor", corOptions=(;), blockSize::Integer=1000,
        sampleLinks::Union{Nothing,Bool}=nothing, nLinks::Integer=5000, setSeed::Union{Nothing,Integer}=36492,
        verbose::Integer=0, indent::Integer=0)
    n = checkSets(multiExpr).nSets
    pw = length(power) == 1 ? fill(first(power), n) : power
    length(pw) == n || throw(ArgumentError("length of 'power' must equal the number of sets in 'multiExpr'."))
    pool = _neighbor_pool(multiExpr[1].data, sampleLinks, nLinks, setSeed)
    f = _assoc_function(corFnc, corOptions)
    reduce(hcat, [_nearest_connectivity(multiExpr[k].data, pool, nNeighbors, pw[k], type, f, blockSize) for k in 1:n])
end
