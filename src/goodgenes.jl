# Flagging genes and samples with too many missing values (R/Functions.R).

const _MIN_N = 4        # R's ..minNSamples and ..minNGenes

function _checkAndScaleWeights(weights, expr; scaleByMax::Bool=true)
    weights === nothing && return nothing
    W = Matrix{Float64}(_colmat(weights))
    size(W) == size(expr) || throw(ArgumentError("When 'weights' are given, they must have the same dimensions as 'expr'."))
    any(<(0), W) && throw(ArgumentError("Found negative weights. All weights must be non-negative."))
    if !all(isfinite, W)
        @warn "Found non-finite weights. The corresponding data points will be removed."
        W[.!isfinite.(W)] .= NaN
    end
    if scaleByMax
        for c in eachcol(W)
            m = maximum(_nn(c); init=0.0)
            m == 0 || (c ./= m)
        end
    end
    W
end

function _multi_weights(multiWeights, multiExpr)
    multiWeights === nothing && return nothing
    (multiWeights isa MultiData && length(multiWeights) == length(multiExpr)) || throw(ArgumentError(
        "'multiWeights' must be a MultiData with as many sets as 'multiExpr'."))
    [_checkAndScaleWeights(w.data, e.data) for (w, e) in zip(multiWeights, multiExpr)]
end

_use_mask(::Nothing, n, what) = fill(true, n)
_use_mask(u::AbstractVector{Bool}, n, what) = length(u) == n ? Vector{Bool}(u) :
    throw(ArgumentError("Length of $what is not compatible with the data."))

_present(x, w, minw) = !isnan(x) && w > minw
_present(x, ::Nothing, minw) = !isnan(x)
_at(::Nothing, i, j) = nothing
_at(W, i, j) = W[i, j]

_default_tol(X) = 1e-10 * maximum(abs, Iterators.filter(!isnan, X); init=0.0)

# matrixStats::weightedVar(x, w, na.rm = TRUE)
function _weighted_var_ms(x, w)
    keep = [(isnan(w[i]) || w[i] > 0) && !isnan(x[i]) for i in eachindex(x)]
    x, w = x[keep], w[keep]
    (any(isnan, w) || length(x) <= 1) && return NaN
    ws = sum(w)
    m = sum(w .* x) / ws
    1 / (ws - 1) * sum(w .* (x .- m) .^ 2)
end

"""
    goodGenes(datExpr; weights=nothing, useSamples=nothing, useGenes=nothing, minFraction=1/2,
              minNSamples=4, minNGenes=4, tol=nothing, minRelativeWeight=0.1, verbose=1)
        -> Vector{Bool}

Genes (columns) with enough observations and non-zero variance among `useSamples`. A gene
needs more than `minFraction` of samples and at least `minNSamples` present, and variance
above `tol^2` (default `1e-10` times the largest absolute value). With `weights`, entries
whose weight is at most `minRelativeWeight` of the gene's largest count as missing.

Inherited from R: with weights, the variance of every gene uses the *first* gene's
weights. This matters mostly when that gene has missing weights, which then disqualify any
gene observed in those samples.
"""
function goodGenes(datExpr::AbstractMatrix{<:Real}; weights=nothing, useSamples=nothing, useGenes=nothing,
                   minFraction::Real=1/2, minNSamples::Integer=_MIN_N, minNGenes::Integer=_MIN_N,
                   tol::Union{Nothing,Real}=nothing, minRelativeWeight::Real=0.1, verbose::Integer=1,
                   indent::Integer=0)
    W = _checkAndScaleWeights(weights, datExpr)
    tol = something(tol, _default_tol(datExpr))
    gg = _use_mask(useGenes, size(datExpr, 2), "useGenes")
    rows = findall(_use_mask(useSamples, size(datExpr, 1), "useSamples"))
    nGenes, n = count(gg), length(rows)
    w1 = W === nothing ? nothing : W[rows, 1]
    for j in findall(gg)
        x = Float64.(view(datExpr, rows, j))
        present = count(i -> _present(x[i], _at(W, rows[i], j), minRelativeWeight), 1:n)
        nna = count(isnan, x)
        v = w1 === nothing ? _var_narm(x) : _weighted_var_ms(x, w1)
        gg[j] = present >= minNSamples && nna < (1 - minFraction) * n && v > tol^2 && n - nna >= minNSamples
    end
    count(gg) < minNGenes &&
        throw(ArgumentError("Too few genes with valid expression levels in the required number of samples."))
    verbose > 0 && nGenes > count(gg) && println("  "^indent, "  ..Excluding ", nGenes - count(gg),
        " genes from the calculation due to too many missing samples or zero variance.")
    gg
end

"""
    goodSamples(datExpr; weights=nothing, useSamples=nothing, useGenes=nothing, minFraction=1/2,
                minNSamples=4, minNGenes=4, minRelativeWeight=0.1, verbose=1) -> Vector{Bool}

Samples (rows) with more than `minFraction`, and at least `minNGenes`, of `useGenes`
present. Weights below `minRelativeWeight` of the gene's largest count as missing.
"""
function goodSamples(datExpr::AbstractMatrix{<:Real}; weights=nothing, useSamples=nothing, useGenes=nothing,
                     minFraction::Real=1/2, minNSamples::Integer=_MIN_N, minNGenes::Integer=_MIN_N,
                     minRelativeWeight::Real=0.1, verbose::Integer=1, indent::Integer=0)
    W = _checkAndScaleWeights(weights, datExpr)
    gs = _use_mask(useSamples, size(datExpr, 1), "useSamples")
    cols = findall(_use_mask(useGenes, size(datExpr, 2), "useGenes"))
    nSamples, nGenes = count(gs), length(cols)
    for i in findall(gs)
        nna = count(j -> isnan(datExpr[i, j]) || (W !== nothing && !(W[i, j] >= minRelativeWeight)), cols)
        gs[i] = nna < (1 - minFraction) * nGenes && nGenes - nna >= minNGenes
    end
    count(gs) < minNSamples &&
        throw(ArgumentError("Too few samples with valid expression levels for the required number of genes."))
    verbose > 0 && nSamples > count(gs) && println("  "^indent, "  ..Excluding ", nSamples - count(gs),
        " samples from the calculation due to too many missing genes.")
    gs
end

"""
    goodSamplesGenes(datExpr; weights=nothing, minFraction=1/2, minNSamples=4, minNGenes=4,
                     tol=nothing, minRelativeWeight=0.1, verbose=1) -> (goodGenes, goodSamples, allOK)

Alternate [`goodGenes`](@ref) and [`goodSamples`](@ref) until neither removes anything.
"""
function goodSamplesGenes(datExpr::AbstractMatrix{<:Real}; weights=nothing, tol::Union{Nothing,Real}=nothing,
                          verbose::Integer=1, indent::Integer=0, kwargs...)
    verbose > 0 && println("  "^indent, " Flagging genes and samples with too many missing values...")
    gg = gs = nothing
    bad = (0, 0)
    step = 1
    while true
        verbose > 0 && println("  "^indent, "  ..step ", step)
        gg = goodGenes(datExpr; weights=weights, useSamples=gs, useGenes=gg, tol=tol,
                       verbose=verbose - 1, indent=indent + 1, kwargs...)
        gs = goodSamples(datExpr; weights=weights, useSamples=gs, useGenes=gg,
                         verbose=verbose - 1, indent=indent + 1, kwargs...)
        now = (count(!, gg), count(!, gs))
        now == bad && break
        bad = now
        step += 1
    end
    (goodGenes=gg, goodSamples=gs, allOK=bad == (0, 0))
end

# Variance as in R's .colWeightedVars; NaN where undefined.
function _weighted_var_wgcna(x, w)
    fin = isfinite.(x)
    x, w = ifelse.(fin, x, 0.0), ifelse.(fin, w, 0.0)
    m = sum(x .* w) / sum(w)
    isfinite(m) || return NaN
    v = sum(w .* (x .- m) .^ 2) / sum(w)
    isfinite(v) ? v : NaN
end

function _use_samples(useSamples, size_)
    useSamples === nothing && return [fill(true, n) for n in size_.nSamples]
    length(useSamples) == size_.nSets || throw(ArgumentError("useSamples must have one component per set."))
    [_use_mask(u, n, "useSamples") for (u, n) in zip(useSamples, size_.nSamples)]
end

"""
    goodGenesMS(multiExpr; multiWeights=nothing, useSamples=nothing, useGenes=nothing, ...)

[`goodGenes`](@ref) across sets: a gene must be good in every set. `useSamples` has one
mask per set. As in R, the count of present samples is compared with `minNGenes`, not
`minNSamples`, and exactly `minFraction` present is enough here.
"""
function goodGenesMS(multiExpr::MultiData; multiWeights=nothing, useSamples=nothing, useGenes=nothing,
                     minFraction::Real=1/2, minNSamples::Integer=_MIN_N, minNGenes::Integer=_MIN_N,
                     tol::Union{Nothing,Real}=nothing, minRelativeWeight::Real=0.1, verbose::Integer=1,
                     indent::Integer=0)
    sz = checkSets(multiExpr)
    WS = _multi_weights(multiWeights, multiExpr)
    gg = _use_mask(useGenes, sz.nGenes, "useGenes")
    use = _use_samples(useSamples, sz)
    nGenes = count(gg)
    for set in 1:sz.nSets
        rows = findall(use[set])
        isempty(rows) && continue
        X, W = multiExpr[set].data, WS === nothing ? nothing : WS[set]
        tol1 = something(tol, _default_tol(X))
        for j in findall(gg)
            x = Float64.(view(X, rows, j))
            present = count(i -> _present(x[i], _at(W, rows[i], j), minRelativeWeight), eachindex(x))
            v = W === nothing ? _var_narm(x) : _weighted_var_wgcna(x, W[rows, j])
            # An undefined variance does not disqualify a gene in R.
            gg[j] = present >= minNGenes && present >= minFraction * length(rows) && !(v <= tol1^2)
        end
    end
    count(gg) < minNGenes &&
        throw(ArgumentError("Too few genes with valid expression levels in the required number of samples in all sets."))
    verbose > 0 && nGenes > count(gg) && println("  "^indent, "  ..Excluding ", nGenes - count(gg),
        " genes from the calculation due to too many missing samples or zero variance.")
    gg
end

"""
    goodSamplesMS(multiExpr; multiWeights=nothing, useSamples=nothing, useGenes=nothing, ...)
        -> Vector{Vector{Bool}}

[`goodSamples`](@ref) for each set. Exactly `minFraction` of genes present is enough here.
"""
function goodSamplesMS(multiExpr::MultiData; multiWeights=nothing, useSamples=nothing, useGenes=nothing,
                       minFraction::Real=1/2, minNSamples::Integer=_MIN_N, minNGenes::Integer=_MIN_N,
                       minRelativeWeight::Real=0.1, verbose::Integer=1, indent::Integer=0)
    sz = checkSets(multiExpr)
    WS = _multi_weights(multiWeights, multiExpr)
    cols = findall(_use_mask(useGenes, sz.nGenes, "useGenes"))
    good = _use_samples(useSamples, sz)
    isempty(cols) && return good
    for set in 1:sz.nSets
        gs = good[set]
        n0 = count(gs)
        n0 == 0 && continue
        X, W = multiExpr[set].data, WS === nothing ? nothing : WS[set]
        for i in findall(gs)
            present = count(j -> _present(X[i, j], _at(W, i, j), minRelativeWeight), cols)
            gs[i] = present >= minFraction * length(cols) && present >= minNGenes
        end
        count(gs) < minNSamples && throw(ArgumentError(
            "Too few samples with valid expression levels for the required number of genes in set $set."))
        verbose > 0 && n0 > count(gs) && println("  "^indent, "  ..Set ", set, ": Excluding ", n0 - count(gs),
            " samples from the calculation due to too many missing genes.")
    end
    good
end

"""
    goodSamplesGenesMS(multiExpr; multiWeights=nothing, minFraction=1/2, minNSamples=4,
                       minNGenes=4, tol=nothing, minRelativeWeight=0.1, verbose=2)
        -> (goodGenes, goodSamples, allOK)

Alternate [`goodGenesMS`](@ref) and [`goodSamplesMS`](@ref) until neither removes anything.
"""
function goodSamplesGenesMS(multiExpr::MultiData; multiWeights=nothing, tol::Union{Nothing,Real}=nothing,
                            verbose::Integer=2, indent::Integer=0, kwargs...)
    verbose > 0 && println("  "^indent, " Flagging genes and samples with too many missing values...")
    gg = gs = nothing
    bad = nothing
    step = 1
    while true
        verbose > 0 && println("  "^indent, "  ..step ", step)
        gg = goodGenesMS(multiExpr; multiWeights=multiWeights, useSamples=gs, useGenes=gg, tol=tol,
                         verbose=verbose - 1, indent=indent + 1, kwargs...)
        gs = goodSamplesMS(multiExpr; multiWeights=multiWeights, useSamples=gs, useGenes=gg,
                           verbose=verbose - 1, indent=indent + 1, kwargs...)
        now = (count(!, gg), count.(!, gs))
        (now == bad || (bad === nothing && now[1] == 0 && all(iszero, now[2]))) && (bad = now; break)
        bad = now
        step += 1
    end
    (goodGenes=gg, goodSamples=gs, allOK=bad[1] == 0 && all(iszero, bad[2]))
end
