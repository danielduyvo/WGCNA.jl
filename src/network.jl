# Network construction: adjacency matrices and topological overlap matrices.
#
# Faithful port of WGCNA 1.74:
#   * `adjacency`          -> R/Functions.R
#   * `TOMsimilarity`      -> R/blockwiseModulesC.R + src/networkFunctions.c
#     (`tomSimilarityFromAdj`), including the TomType / TomDenom enums.

const _ADJACENCY_TYPES = ("unsigned", "signed", "signed hybrid", "distance")
const _TOM_TYPES = ("none", "unsigned", "signed", "signed Nowick",
                    "unsigned 2", "signed 2", "signed Nowick 2")
const _TOM_DENOMS = ("min", "mean")

# ----------------------------------------------------------------------------
# adjacency
# ----------------------------------------------------------------------------

"""
    adjacency(datExpr; selectCols=nothing, type="unsigned", power=6, corFnc="cor",
              corOptions=(;), maxPOutliers=1, use="pairwise.complete.obs", weights=nothing,
              distFnc=nothing, weightArgNames=(:weights_x, :weights_y)) -> Matrix{Float64}

Soft-threshold adjacency matrix from a samples-by-genes expression matrix, matching
WGCNA's `adjacency`.

`type` selects the co-expression measure, applied to the correlation matrix:

- `"unsigned"`       -> `abs(c)`
- `"signed"`         -> `(1 + c) / 2`
- `"signed hybrid"`  -> `c` with negatives replaced by 0
- `"distance"`       -> `1 - (d / max(d))^2` from pairwise Euclidean distances
  between variables, or from `distFnc(transpose(datExpr))`.

The transformed values are then raised to `power` (default 6, or 1 for `"distance"`).
`corFnc` is `"cor"`, `"bicor"` (which takes `maxPOutliers`) or a function called as
`corFnc(X[, Y]; use, corOptions...)`. `selectCols` limits the result's columns.

`weights` has the shape of `datExpr` and is passed under the names in `weightArgNames`.
Only `cor` takes weights; as in R, `bicor` with weights is an error.

Complexity: O(p^2 n) for the correlation plus O(p^2) for the power transform,
where p = number of variables and n = samples.
"""
function adjacency(datExpr::AbstractMatrix{<:Real};
                   selectCols::Union{AbstractVector{<:Integer},Nothing}=nothing,
                   type::AbstractString="unsigned",
                   power::Union{Real,Nothing}=nothing,
                   corFnc::Union{AbstractString,Function}="cor",
                   corOptions=(;),
                   maxPOutliers::Real=1,
                   use::AbstractString="pairwise.complete.obs",
                   weights::Union{AbstractMatrix{<:Real},Nothing}=nothing,
                   distFnc::Union{Nothing,Function}=nothing,
                   weightArgNames=(:weights_x, :weights_y))
    datExpr = _float(datExpr)
    type in _ADJACENCY_TYPES ||
        throw(ArgumentError("Unrecognized type=\"$type\"; expected one of $(join(_ADJACENCY_TYPES, ", "))."))
    isempty(datExpr) && throw(ArgumentError("datExpr has a zero dimension."))
    pwr = power === nothing ? (type == "distance" ? 1 : 6) : Float64(power)
    weights = _checkAndScaleWeights(weights, datExpr; scaleByMax=false)

    if type == "distance"
        selectCols === nothing || throw(ArgumentError("selectCols cannot be used for distance adjacency."))
        weights === nothing || throw(ArgumentError("weights cannot be used for distance adjacency."))
        if distFnc === nothing
            d = dist(datExpr)
        else
            d = distFnc(permutedims(datExpr))
        end
        c = 1.0 .- (d ./ maximum(_nn(d))) .^ 2
    else
        distFnc === nothing || throw(ArgumentError("distFnc needs type=\"distance\"."))
        f = corFnc == "cor" ? cor : corFnc == "bicor" ? bicor : corFnc
        f isa Function || throw(ArgumentError("Unrecognized corFnc=\"$corFnc\"."))
        opts = Dict{Symbol,Any}(:use => use)
        f === bicor && (opts[:maxPOutliers] = maxPOutliers)
        f === bicor && weights !== nothing && throw(ArgumentError("bicor does not take weights; use corFnc=\"cor\"."))
        if weights !== nothing
            opts[Symbol(weightArgNames[1])] = weights
            selectCols === nothing || (opts[Symbol(weightArgNames[2])] = weights[:, selectCols])
        end
        merge!(opts, Dict{Symbol,Any}(pairs(_cor_options(corOptions))))
        c = selectCols === nothing ? f(datExpr; opts...) : f(datExpr, datExpr[:, selectCols]; opts...)
        c = _similarity(c, type)
    end
    _r_pow.(c, pwr)
end

# Similarity of a network type from correlations. A new matrix, as the correlations may belong to the caller.
_similarity(C, type) = type == "unsigned" ? abs.(C) : type == "signed" ? (1 .+ C) ./ 2 : ifelse.(C .< 0, 0.0, C)

# ----------------------------------------------------------------------------
# TOMsimilarity
# ----------------------------------------------------------------------------

"""
    TOMsimilarity(adjMat; TOMType="unsigned", TOMDenom="min",
                  suppressTOMForZeroAdjacencies=false,
                  suppressNegativeTOM=false) -> Matrix{Float64}

Topological overlap matrix from an adjacency matrix, matching WGCNA's
`TOMsimilarity` (`tomSimilarityFromAdj` in `src/networkFunctions.c`).

Algorithm: force `diag = 1`, compute connectivity `conn[i] = sum_j |adj[i,j]|`,
form the Gram matrix `S = adj * adj'`, then for each off-diagonal pair apply

    den1 = min(conn[i], conn[j])        (TOMDenom="min")
          = (conn[i] + conn[j]) / 2     (TOMDenom="mean")
    den  = den1 - |adj[i,j]|   (signed family)  |  den1 - adj[i,j]   (unsigned)

and normalize. The "2"-suffixed TOM types use WGCNA's alternative (Nowick-style)
form `r = (S - 2*adj)/(den - 1); tom = (adj + r)/2`.

`TOMType` is one of `"unsigned"`, `"signed"`, `"signed Nowick"`, `"unsigned 2"`,
`"signed 2"`, `"signed Nowick 2"`. Complexity: O(p^3) time, O(p^2) space.
"""
function TOMsimilarity(adjMat::AbstractMatrix{<:Real};
                       TOMType::AbstractString="unsigned",
                       TOMDenom::AbstractString="min",
                       suppressTOMForZeroAdjacencies::Bool=false,
                       suppressNegativeTOM::Bool=false)
    adjMat = _float(adjMat)
    TOMType in _TOM_TYPES ||
        throw(ArgumentError("Unrecognized TOMType=\"$TOMType\"."))
    TOMType == "none" && throw(ArgumentError("TOMType cannot be \"none\" for TOMsimilarity."))
    TOMDenom in _TOM_DENOMS ||
        throw(ArgumentError("Unrecognized TOMDenom=\"$TOMDenom\"."))
    size(adjMat, 1) == size(adjMat, 2) || throw(ArgumentError("adjMat must be square."))
    isempty(adjMat) && throw(ArgumentError("adjMat has a zero dimension."))

    checkAdjMat(adjMat; min=TOMType == "signed" ? -1 : 0)
    adj = replace(adjMat, NaN => 0.0)              # R: any NA adjacency -> 0
    _tom_from_adjacency!(adj, TOMType, TOMDenom, suppressTOMForZeroAdjacencies, suppressNegativeTOM)
end

# Topological overlap of an adjacency without missing values; sets its diagonal to 1.
function _tom_from_adjacency!(adj::Matrix{Float64}, TOMType, TOMDenom, suppressTOMForZeroAdjacencies::Bool,
                              suppressNegativeTOM::Bool)
    typ = findfirst(==(TOMType), _TOM_TYPES) - 1   # 0-based, matches the C enum
    denType = findfirst(==(TOMDenom), _TOM_DENOMS) - 1
    ng = size(adj, 1)
    conn = Vector{Float64}(undef, ng)
    @inbounds for i in 1:ng
        adj[i, i] = 1.0
        s = 0.0
        for j in 1:ng
            s += abs(adj[i, j])
        end
        conn[i] = s
    end

    S = Matrix{Float64}(undef, ng, ng)
    mul!(S, adj, transpose(adj))

    signed_family = typ in (2, 3, 5, 6)
    nowick_family = typ in (3, 6)
    unsigned_family = typ in (1, 4)
    form = typ > 3                                    # "2"-suffixed variants

    tom = S             # each pair reads only its own entry of S, below the diagonal
    @inbounds for j in 1:(ng - 1)
        for i in (j + 1):ng
            a = adj[i, j]
            s = S[i, j]
            den1 = denType == 0 ? min(conn[i], conn[j]) : (conn[i] + conn[j]) / 2
            den = unsigned_family ? (den1 - a) : (den1 - abs(a))

            v = if form
                r = den <= 1 ? 0.0 : (s - 2a) / (den - 1)
                typ in (2, 5) ? abs(a + r) / 2 : (a + r) / 2
            else
                den == 0 ? 0.0 : (typ in (2,) ? abs(s - a) : (s - a)) / den
            end

            if signed_family && suppressTOMForZeroAdjacencies && !(a > 0)
                v = 0.0
            elseif nowick_family && suppressNegativeTOM && v < 0
                v = 0.0
            end

            tom[i, j] = v
            tom[j, i] = v
        end
    end
    @inbounds for i in 1:ng
        tom[i, i] = 1.0
    end
    tom
end

"""
    TOMdist(adjMat; kwargs...) -> Matrix{Float64}

Dissimilarity induced by the topological overlap matrix, `1 - TOMsimilarity(adjMat)`,
matching WGCNA's `TOMdist`.
"""
TOMdist(adjMat::AbstractMatrix{<:Real}; kwargs...) =
    1.0 .- TOMsimilarity(adjMat; kwargs...)


# ----------------------------------------------------------------------------
# matrixToNetwork
# ----------------------------------------------------------------------------
function matrixToNetwork(mat::AbstractMatrix{<:Real};
                        symmetrizeMethod::AbstractString="average",
                        signed::Bool=true,
                        min=nothing, max=nothing,
                        power::Real=12, diagEntry::Real=1)
    mat = _float(mat)
    sm = symmetrizeMethod
    sm in ("average","min","max") || throw(ArgumentError("Unrecognized symmetrizeMethod"))
    size(mat,1)==size(mat,2) || throw(ArgumentError("mat must be square"))
    M = Matrix{Float64}(copy(mat))
    if !signed
        M = abs.(M)
    end
    if sm == "average"
        M = (M .+ transpose(M)) ./ 2
    else                                            # a missing entry is taken from the other side
        pick = sm == "min" ? Base.min : Base.max
        M = ((a, b) -> isnan(a) ? b : isnan(b) ? a : pick(a, b)).(M, transpose(M))
    end
    mn = min === nothing ? minimum(_nn(M)) : Float64(min)
    M[M .< mn] .= mn
    mx = max === nothing ? maximum(_nn(M)) : Float64(max)
    M[M .> mx] .= mx
    adj = _r_pow.((M .- mn) ./ (mx - mn), power)
    for i in 1:size(adj,1)
        adj[i,i] = Float64(diagEntry)
    end
    adj
end

# ----------------------------------------------------------------------------
# checkSimilarity / checkAdjMat
# ----------------------------------------------------------------------------
function checkAdjMat(adjMat::AbstractMatrix{<:Real}; min::Real=0, max::Real=1)
    adjMat = _float(adjMat)
    size(adjMat,1)==size(adjMat,2) || throw(ArgumentError("adjacency is not square"))
    for j in axes(adjMat, 2), i in 1:j
        a, b = adjMat[i, j], adjMat[j, i]
        abs(a - b) > 1e-12 && throw(ArgumentError("adjacency is not symmetric"))
        (min - 1e-9 > a || a > max + 1e-9 || min - 1e-9 > b || b > max + 1e-9) &&
            throw(ArgumentError("some entries are not between $min and $max"))
    end
    adjMat
end

checkSimilarity(similarity::AbstractMatrix{<:Real}; min::Real=-1, max::Real=1) =
    checkAdjMat(similarity; min=min, max=max)

"""
    adjacency_fromSimilarity(similarity; type="unsigned", power) -> Matrix{Float64}

[`adjacency`](@ref) of a symmetric similarity matrix with entries between -1 and 1. With
`type="distance"` the matrix is taken as distances. `power` defaults to 6, or 1 for distances.
"""
function adjacency_fromSimilarity(similarity::AbstractMatrix{<:Real}; type::AbstractString="unsigned",
                                  power::Union{Real,Nothing}=nothing)
    checkSimilarity(similarity)
    adjacency(similarity; type=type, power=power, corFnc=(S; _...) -> S, distFnc=type == "distance" ? identity : nothing)
end

"""
    softConnectivity(datExpr; corFnc="cor", corOptions=(;), weights=nothing, type="unsigned",
                     power=type == "signed" ? 15 : 6, blockSize=1500, minNSamples, verbose=2) -> Vector{Float64}

Connectivity of each gene in the network that [`adjacency`](@ref) builds from the same arguments, calculated
`blockSize` genes at a time. `NaN` for genes seen in fewer than `minNSamples` samples (default: a third
of the samples, at least 4). `verbose` has no effect.
"""
function softConnectivity(datExpr::AbstractMatrix{<:Real}; corFnc="cor", corOptions=(;), weights=nothing,
                          type::AbstractString="unsigned", power::Real=type == "signed" ? 15 : 6, blockSize::Integer=1500,
                          minNSamples::Union{Real,Nothing}=nothing, verbose::Int=2, indent::Int=0)
    X = _float(datExpr)
    blockSize > 0 || throw(ArgumentError("blockSize must be positive."))
    k = _missing_connectivity(X, minNSamples)
    for start in 1:blockSize:size(X, 2)
        genes = start:min(start + blockSize - 1, size(X, 2))
        A = adjacency(X; selectCols=genes, type=type, power=power, corFnc=corFnc, corOptions=_cor_options(corOptions), weights=weights)
        k[genes] .+= _connectivity(A)
    end
    k
end

"[`softConnectivity`](@ref) for a similarity matrix (see [`adjacency_fromSimilarity`](@ref)). `blockSize` and `verbose` have no effect."
softConnectivity_fromSimilarity(similarity::AbstractMatrix{<:Real}; type::AbstractString="unsigned",
                                power::Real=type == "signed" ? 15 : 6, blockSize::Integer=1500, verbose::Int=2, indent::Int=0) =
    _connectivity(adjacency_fromSimilarity(similarity; type=type, power=power)) .+ _missing_connectivity(similarity, nothing)

_connectivity(A) = [sum(x -> isnan(x) ? 0.0 : x, a) - 1 for a in eachcol(A)]

# 0 for each gene with enough samples and NaN for the others.
function _missing_connectivity(X, minNSamples)
    n, p = size(X)
    least = something(minNSamples, max(_MIN_N, n / 3))
    (p < _MIN_N || n < least) && throw(ArgumentError("There are fewer than $_MIN_N genes or fewer than $least samples."))
    [count(!isnan, x) < least ? NaN : 0.0 for x in eachcol(X)]
end
