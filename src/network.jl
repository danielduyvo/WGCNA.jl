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
function adjacency(datExpr::AbstractMatrix{Float64};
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
    type in _ADJACENCY_TYPES ||
        throw(ArgumentError("Unrecognized type=\"$type\"; expected one of $(join(_ADJACENCY_TYPES, ", "))."))
    isempty(datExpr) && throw(ArgumentError("datExpr has a zero dimension."))
    pwr = power === nothing ? (type == "distance" ? 1 : 6) : Float64(power)
    weights = _checkAndScaleWeights(weights, datExpr; scaleByMax=false)

    if type == "distance"
        selectCols === nothing || throw(ArgumentError("selectCols cannot be used for distance adjacency."))
        weights === nothing || throw(ArgumentError("weights cannot be used for distance adjacency."))
        if distFnc === nothing
            c = 1.0 .- (_distances_normalized(datExpr) .^ 2)   # R: 1 - (d/max(d))^2
        else
            d = distFnc(permutedims(datExpr))
            c = 1.0 .- (d ./ maximum(filter(!isnan, d))) .^ 2
        end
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
        merge!(opts, Dict{Symbol,Any}(pairs(corOptions)))
        c = selectCols === nothing ? f(datExpr; opts...) : f(datExpr, datExpr[:, selectCols]; opts...)
        if type == "unsigned"
            c = abs.(c)
        elseif type == "signed"
            c = (1.0 .+ c) ./ 2
        elseif type == "signed hybrid"
            c = ifelse.(c .< 0, 0.0, c)
        end
    end
    c .^ pwr
end

# Pairwise euclidean distance between variables, normalized to [0, 1] and
# converted to `1 - (d/max d)^2` as WGCNA's distance adjacency does.
# Distances are computed on pairwise-complete observations (R's `dist` would
# propagate NA, which is why the distance type is only meaningful for complete
# data).
function _distances_normalized(X::AbstractMatrix{Float64})
    p = size(X, 2)
    d = Matrix{Float64}(undef, p, p)
    for j in 1:p, i in 1:j
        s = 0.0
        n = 0
        @inbounds for k in axes(X, 1)
            a = X[k, i]
            b = X[k, j]
            if !isnan(a) && !isnan(b)
                dlt = a - b
                s += dlt * dlt
                n += 1
            end
        end
        v = n == 0 ? NaN : sqrt(s)
        d[i, j] = v
        d[j, i] = v
    end
    d ./ maximum(filter(!isnan, d))
end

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
function TOMsimilarity(adjMat::AbstractMatrix{Float64};
                       TOMType::AbstractString="unsigned",
                       TOMDenom::AbstractString="min",
                       suppressTOMForZeroAdjacencies::Bool=false,
                       suppressNegativeTOM::Bool=false)
    TOMType in _TOM_TYPES ||
        throw(ArgumentError("Unrecognized TOMType=\"$TOMType\"."))
    TOMType == "none" && throw(ArgumentError("TOMType cannot be \"none\" for TOMsimilarity."))
    TOMDenom in _TOM_DENOMS ||
        throw(ArgumentError("Unrecognized TOMDenom=\"$TOMDenom\"."))
    size(adjMat, 1) == size(adjMat, 2) || throw(ArgumentError("adjMat must be square."))
    isempty(adjMat) && throw(ArgumentError("adjMat has a zero dimension."))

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
TOMdist(adjMat::AbstractMatrix{Float64}; kwargs...) =
    1.0 .- TOMsimilarity(adjMat; kwargs...)


# ----------------------------------------------------------------------------
# matrixToNetwork
# ----------------------------------------------------------------------------
function matrixToNetwork(mat::AbstractMatrix{Float64};
                        symmetrizeMethod::AbstractString="average",
                        signed::Bool=true,
                        min=nothing, max=nothing,
                        power::Real=12, diagEntry::Real=1)
    sm = symmetrizeMethod
    sm in ("average","min","max") || throw(ArgumentError("Unrecognized symmetrizeMethod"))
    size(mat,1)==size(mat,2) || throw(ArgumentError("mat must be square"))
    M = Matrix{Float64}(copy(mat))
    if !signed
        M = abs.(M)
    end
    if sm == "average"
        M = (M .+ transpose(M)) ./ 2
    elseif sm == "min"
        M = min.(M, transpose(M))
    else
        M = max.(M, transpose(M))
    end
    mn = min === nothing ? minimum(M) : Float64(min)
    mx = max === nothing ? maximum(M) : Float64(max)
    if min !== nothing
        M[M .< mn] .= mn
    end
    if max !== nothing
        M[M .> mx] .= mx
    end
    adj = ((M .- mn) ./ (mx - mn)) .^ power
    for i in 1:size(adj,1)
        adj[i,i] = Float64(diagEntry)
    end
    adj
end

# ----------------------------------------------------------------------------
# checkSimilarity / checkAdjMat
# ----------------------------------------------------------------------------
function checkAdjMat(adjMat::AbstractMatrix{Float64}; min::Real=0, max::Real=1)
    size(adjMat,1)==size(adjMat,2) || throw(ArgumentError("adjacency is not square"))
    maxabs = 0.0
    for i in 1:size(adjMat,1), j in 1:size(adjMat,2)
        if !isnan(adjMat[i,j]) && !isnan(adjMat[j,i])
            maxabs = Base.max(maxabs, abs(adjMat[i,j]-adjMat[j,i]))
        end
    end
    maxabs <= 1e-12 || throw(ArgumentError("adjacency is not symmetric"))
    vals = filter(!isnan, vec(adjMat))
    mn = minimum(vals); mx = maximum(vals)
    mn >= min - 1e-9 || throw(ArgumentError("some entries are not between $min and $max"))
    mx <= max + 1e-9 || throw(ArgumentError("some entries are not between $min and $max"))
    adjMat
end

checkSimilarity(similarity::AbstractMatrix{Float64}; min::Real=-1, max::Real=1) =
    checkAdjMat(similarity; min=min, max=max)

# ----------------------------------------------------------------------------
# adjacency_fromSimilarity (corFnc="I" identity transform)
# ----------------------------------------------------------------------------
function adjacency_fromSimilarity(similarity::AbstractMatrix{Float64};
                                 type::AbstractString="unsigned",
                                 power::Real=6)
    S = Matrix{Float64}(copy(similarity))
    if type == "unsigned"
        S = abs.(S)
    elseif type == "signed"
        S = (1.0 .+ S) ./ 2
    elseif type == "signed hybrid"
        S[S .< 0] .= 0.0
    end
    S .^ power
end

# ----------------------------------------------------------------------------
# softConnectivity
# ----------------------------------------------------------------------------
function softConnectivity(datExpr::AbstractMatrix{Float64};
                         corFnc::AbstractString="cor",
                         corOptions::AbstractString="use = 'p'",
                         weights=nothing,
                         type::AbstractString="unsigned",
                         power::Real=if (type=="signed") 15 else 6 end,
                         blockSize::Union{Int,Nothing}=nothing,
                         minNSamples=nothing,
                         verbose::Int=2, indent::Int=0)
    nGenes = size(datExpr, 2)
    nSamples = size(datExpr, 1)
    if blockSize === nothing
        blockSize = 1500
    end
    if minNSamples === nothing
        minNSamples = max(4, nSamples / 3)
    end
    blockSize = Int(blockSize)
    k = Vector{Float64}(undef, nGenes)
    fill!(k, NaN)
    start = 1
    while start <= nGenes
        en = min(start + blockSize - 1, nGenes)
        idx = collect(start:en)
        ad1 = adjacency(datExpr; selectCols=idx, type=type, power=power,
                        corFnc=corFnc, maxPOutliers=1)
        # ad1 is nGenes x length(idx)
        for (t, j) in enumerate(idx)
            col = view(ad1, :, t)
            s = 0.0
            for i in 1:nGenes
                s += isnan(col[i]) ? 0.0 : col[i]
            end
            k[j] = s - 1.0
        end
        # minNSamples handling
        for (t, j) in enumerate(idx)
            ns = 0
            for i in 1:nSamples
                if !isnan(datExpr[i, j])
                    ns += 1
                end
            end
            if ns < minNSamples
                k[j] = NaN
            end
        end
        start = en + 1
    end
    k
end


function softConnectivity_fromSimilarity(similarity::AbstractMatrix{Float64};
                                       type::AbstractString="unsigned",
                                       power::Real=if (type=="signed") 15 else 6 end,
                                       blockSize::Int=1500, verbose::Int=2, indent::Int=0)
    adj = adjacency_fromSimilarity(similarity; type=type, power=power)
    n = size(adj, 2)
    k = Vector{Float64}(undef, n)
    for j in 1:n
        s = 0.0
        for i in 1:size(adj,1)
            v = adj[i,j]
            s += isnan(v) ? 0.0 : v
        end
        k[j] = s - 1.0
    end
    k
end
