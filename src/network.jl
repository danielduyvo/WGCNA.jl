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
    adjacency(datExpr; type="unsigned", power=6, corFnc="cor",
              maxPOutliers=1, weights=nothing) -> Matrix{Float64}

Soft-threshold adjacency matrix from a genes-by-samples expression matrix
(observations in rows, variables in columns), matching WGCNA's `adjacency`.

`type` selects the co-expression measure, applied to the correlation matrix:

- `"unsigned"`       -> `abs(c)`
- `"signed"`         -> `(1 + c) / 2`
- `"signed hybrid"`  -> `c` with negatives replaced by 0
- `"distance"`       -> `1 - (d / max(d))^2` from pairwise Euclidean distances
  between variables (only valid without missing data).

The transformed values are then raised to `power` (WGCNA's default is 6; the
`"distance"` default is 1). `corFnc` is `"cor"` (Pearson) or `"bicor"`
(median/MAD); `maxPOutliers` is forwarded to `bicor`.

Complexity: O(p^2 n) for the correlation plus O(p^2) for the power transform,
where p = number of variables and n = samples.
"""
function adjacency(datExpr::AbstractMatrix{Float64};
                   type::AbstractString="unsigned",
                   power::Union{Real,Nothing}=nothing,
                   corFnc::AbstractString="cor",
                   maxPOutliers::Real=1,
                   use::AbstractString="pairwise.complete.obs",
                   weights::Union{AbstractVector{Float64},Nothing}=nothing)
    type in _ADJACENCY_TYPES ||
        throw(ArgumentError("Unrecognized type=\"$type\"; expected one of $(join(_ADJACENCY_TYPES, ", "))."))
    isempty(datExpr) && throw(ArgumentError("datExpr has a zero dimension."))
    pwr = power === nothing ? (type == "distance" ? 1 : 6) : Float64(power)
    weights !== nothing && throw(ArgumentError("Weighted adjacency is not yet supported in this port."))

    if type == "distance"
        c = 1.0 .- (_distances_normalized(datExpr) .^ 2)   # R: 1 - (d/max(d))^2
    else
        c = if corFnc == "bicor"
            bicor(datExpr; use = use, maxPOutliers = maxPOutliers)
        elseif corFnc == "cor"
            cor(datExpr; use = use)
        else
            throw(ArgumentError("Unrecognized corFnc=\"$corFnc\"."))
        end
        if type == "unsigned"
            c = abs.(c)
        elseif type == "signed"
            c = (1.0 .+ c) ./ 2
        elseif type == "signed hybrid"
            @inbounds for i in eachindex(c)
                c[i] < 0 && (c[i] = 0.0)
            end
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

    typ = findfirst(==(TOMType), _TOM_TYPES) - 1   # 0-based, matches the C enum
    denType = findfirst(==(TOMDenom), _TOM_DENOMS) - 1

    adj = copy(adjMat)
    @inbounds for i in axes(adj, 1)
        isnan(adj[i, i]) && (adj[i, i] = 0.0)      # R: any NA adjacency -> 0
        for j in axes(adj, 2)
            isnan(adj[i, j]) && (adj[i, j] = 0.0)
        end
    end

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

    tom = Matrix{Float64}(undef, ng, ng)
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
