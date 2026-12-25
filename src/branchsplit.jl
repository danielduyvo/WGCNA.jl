# Branch eigengene similarity/dissimilarity (M6).

# R's rowWeightedMeans (matrixStats): weighted mean per row.
function _row_weighted_means(X::AbstractMatrix{<:Real}, w::AbstractVector{<:Real})
    n, g = size(X)
    out = Vector{Float64}(undef, n)
    sw = sum(w)
    for i in 1:n
        s = 0.0
        for j in 1:g
            v = X[i, j]
            if isfinite(v) && isfinite(w[j])
                s += v * w[j]
            end
        end
        out[i] = sw == 0 ? NaN : s / sw
    end
    return out
end

function _scalar_cor(x::AbstractVector{<:Real}, y::AbstractVector{<:Real}; use::AbstractString="pairwise.complete.obs")
    idx = [i for i in eachindex(x, y) if isfinite(x[i]) && isfinite(y[i])]
    n = length(idx)
    n < 2 && return NaN
    mx = sum(x[i] for i in idx) / n
    my = sum(y[i] for i in idx) / n
    sx = sqrt(sum((x[i]-mx)^2 for i in idx) / (n-1))
    sy = sqrt(sum((y[i]-my)^2 for i in idx) / (n-1))
    if !(sx > 0) || !(sy > 0)
        return NaN
    end
    return sum((x[i]-mx)*(y[i]-my) for i in idx) / ((n-1)*sx*sy)
end

"""
    alignedFirstPC(x; power=6)

R's `.alignedFirstPC`: first principal component of `x` (samples x genes),
aligned along the average expression.
"""
function alignedFirstPC(x::AbstractMatrix{<:Real}; power::Real=6, verbose::Int=0)
    X = Matrix{Float64}(x)
    n, g = size(X)
    pc = try
        svd(X).U[:, 1]
    catch
        nothing
    end
    if pc === nothing
        # fallback: weighted mean
        pc0 = vec(mean(X, dims=2))
        w = [abs(_scalar_cor(view(X, :, j), pc0))^power for j in 1:g]
        W = reshape(w, 1, g)
        pc = vec(mean(X .* W, dims=2))
        # scale (center + scale by sd)
        m = mean(pc); s = sqrt(sum((pc .- m).^2)/(length(pc)-1))
        pc = s > 0 ? (pc .- m) ./ s : pc .- m
        return pc
    end
    if any(!isfinite, pc)
        pc0 = vec(mean(X, dims=2))
        w = [abs(_scalar_cor(view(X, :, j), pc0))^power for j in 1:g]
        W = reshape(w, 1, g)
        pc = vec(mean(X .* W, dims=2))
        m = mean(pc); s = sqrt(sum((pc .- m).^2)/(length(pc)-1))
        pc = s > 0 ? (pc .- m) ./ s : pc .- m
        return pc
    end
    # align
    w = [abs(_scalar_cor(view(X, :, j), pc))^power for j in 1:g]
    meanX = _row_weighted_means(X, w)
    cov1 = _scalar_cor(pc, meanX)
    if !isfinite(cov1)
        cov1 = 0.0
    end
    if cov1 < 0
        pc = -pc
    end
    return Vector{Float64}(pc)
end

function _get_netopt(no, key, default=nothing)
    if no isa AbstractDict
        haskey(no, key) ? no[key] : (haskey(no, Symbol(key)) ? no[Symbol(key)] : default)
    elseif no isa NamedTuple
        haskey(no, Symbol(key)) ? getproperty(no, Symbol(key)) : default
    else
        # try property
        try
            getproperty(no, Symbol(key))
        catch
            default
        end
    end
end

"""
    branchEigengeneDissim(expr, branch1, branch2; ...)

R's `branchEigengeneDissim` for a single expression matrix (samples x genes).
`branch1`/`branch2` are gene-index vectors.
"""
function branchEigengeneDissim(expr::AbstractMatrix{<:Real}, branch1, branch2;
                               corFnc::Function=_scalar_cor,
                               corOptions::Union{AbstractDict,NamedTuple}=Dict("use"=>"pairwise.complete.obs"),
                               signed::Bool=true,
                               consensusQuantile::Real=0.0,
                               reproduceQuantileError::Bool=false)
    X = Matrix{Float64}(expr)
    b1 = Int.(branch1); b2 = Int.(branch2)
    pc1 = alignedFirstPC(X[:, b1])
    pc2 = alignedFirstPC(X[:, b2])
    use = _get_netopt(corOptions, "use", "pairwise.complete.obs")
    cor0 = corFnc(pc1, pc2; use=use)
    # allow corFnc to be a function accepting (x,y; use=)
    if !isfinite(cor0)
        cor0 = _scalar_cor(pc1, pc2; use=String(use))
    end
    if signed
        return 1.0 - cor0
    else
        return 1.0 - abs(cor0)
    end
end

# Multi-set variant (quantile across sets)
function branchEigengeneDissim(exprs::AbstractVector, branch1, branch2;
                               corFnc::Function=_scalar_cor,
                               corOptions::Union{AbstractDict,NamedTuple}=Dict("use"=>"pairwise.complete.obs"),
                               signed::Bool=true,
                               consensusQuantile::Real=0.0,
                               reproduceQuantileError::Bool=false)
    vals = Float64[]
    for E in exprs
        d = branchEigengeneDissim(E, branch1, branch2; corFnc=corFnc, corOptions=corOptions, signed=signed)
        # recompute cor0 to collect? Instead store diss; quantile of diss directly.
        push!(vals, d)
    end
    # R quantiles the correlations then 1-cor. We collected diss; for consensusQuantile, R does
    # quantile(setSplits, prob = 1-consensusQuantile) on the diss values (setSplits are diss already).
    prob = reproduceQuantileError ? consensusQuantile : (1.0 - consensusQuantile)
    return quantile_type7(vals, prob)
end

"""
    branchEigengeneSimilarity(expr, branch1, branch2; networkOptions=..., returnDissim=true)

R's `branchEigengeneSimilarity`.
"""
function branchEigengeneSimilarity(expr::AbstractMatrix{<:Real}, branch1, branch2;
                                   networkOptions=nothing,
                                   corFnc::Function=_scalar_cor,
                                   corOptions::Union{AbstractDict,NamedTuple}=Dict("use"=>"pairwise.complete.obs"),
                                   networkType::AbstractString="unsigned",
                                   returnDissim::Bool=true)
    X = Matrix{Float64}(expr)
    b1 = Int.(branch1); b2 = Int.(branch2)
    if networkOptions !== nothing
        cf = _get_netopt(networkOptions, "corFnc", nothing)
        if cf !== nothing
            corFnc = cf
        end
        co = _get_netopt(networkOptions, "corOptions", nothing)
        if co !== nothing
            corOptions = co
        end
        nt = _get_netopt(networkOptions, "networkType", nothing)
        if nt !== nothing
            networkType = String(nt)
        end
    end
    pc1 = alignedFirstPC(X[:, b1])
    pc2 = alignedFirstPC(X[:, b2])
    use = _get_netopt(corOptions, "use", "pairwise.complete.obs")
    cor0 = corFnc(pc1, pc2; use=use)
    if !isfinite(cor0)
        cor0 = _scalar_cor(pc1, pc2; use=String(use))
    end
    if occursin("signed", networkType)
        cor0 = abs(cor0)
    end
    if returnDissim
        return 1.0 - cor0
    else
        return cor0
    end
end

# Multi-set hierarchical variant deferred (needs simpleHierarchicalConsensusCalculation / M10).
function hierarchicalBranchEigengeneDissim(args...)
    throw(ArgumentError("hierarchicalBranchEigengeneDissim requires M10 consensus infrastructure; not yet implemented."))
end

function orderMEsByHierarchicalConsensus(args...)
    throw(ArgumentError("orderMEsByHierarchicalConsensus requires M10 consensus infrastructure; not yet implemented."))
end

function hierarchicalConsensusMEDissimilarity(args...)
    throw(ArgumentError("hierarchicalConsensusMEDissimilarity requires M10 consensus infrastructure; not yet implemented."))
end

"""
    mtd_branchEigengeneDissim(multiExpr, branch1, branch2; corFnc, corOptions, consensusQuantile=0,
                              signed=true, reproduceQuantileError=false) -> Float64

[`branchEigengeneDissim`](@ref) in each set of a [`MultiData`](@ref), summarized over sets by
the `1 - consensusQuantile` quantile (`consensusQuantile` itself with `reproduceQuantileError`).
"""
mtd_branchEigengeneDissim(multiExpr::MultiData, branch1, branch2; kwargs...) =
    branchEigengeneDissim(data(multiExpr), branch1, branch2; kwargs...)

# ----------------------------------------------------------------------------
# branchSplit
# ----------------------------------------------------------------------------

# R's `hist(x, breaks)` for sorted, evenly spaced breaks: right-closed bins, with the
# breaks nudged by 1e-7 of a bin so that points on a break fall below it.
function _hist_counts(x, breaks)
    h = diff(breaks)
    nB = length(breaks)
    fuzz = 1e-7 * (nB > 5 ? median(h) : nB <= 3 ? maximum(x) - minimum(x) : minimum(filter(>(0), h)))
    b = breaks .+ fuzz
    b[1] = breaks[1] - fuzz
    counts = zeros(Int, nB - 1)
    for v in x
        counts[max(1, searchsortedfirst(b, v) - 1)] += 1
    end
    counts
end

# Histograms of two groups of values over the same breaks, after dropping outliers.
function _histograms_common_breaks(x::Vector{Float64}, groups::Vector{Int}, discardProp)
    if discardProp > 0
        # Position within its own group of each value, in overall order.
        o = sortperm(x)
        size_ = [count(==(g), groups) for g in 1:2]
        seen = [0, 0]
        cs = map(o) do i
            g = groups[i]
            ((seen[g] += 1) - 0.5) / size_[g]
        end
        a, b = findfirst(>(discardProp), cs), findlast(<(1 - discardProp), cs)
        (a === nothing || b === nothing) && throw(ArgumentError("discardProp leaves no data."))
        lo, hi = x[o[a]], x[o[b]]
        keep = lo .<= x .<= hi
        x, groups = x[keep], groups[keep]
    else
        lo, hi = extrema(x)
    end
    size_ = [count(==(g), groups) for g in 1:2]
    all(>(0), size_) || throw(ArgumentError("discardProp leaves one of the branches empty."))
    small = argmin(size_)
    nBins = ceil(5 + (size_[small] > 25 ? sqrt(size_[small]) - 4 : 1))
    y = x[groups .== small]
    width = (maximum(y) - minimum(y)) / nBins
    n = width > 0 ? ceil(Int, (hi - lo) / width) : 0
    n > 0 || throw(ArgumentError("the projections of the smaller branch are all equal."))
    breaks = [lo + k * (hi - lo) / n for k in 0:n]
    mids = 0.5 .* (breaks[2:end] .+ breaks[1:(end - 1)])
    breaks, mids, [_hist_counts(x[groups .== g], breaks) for g in 1:2]
end

"""
    branchSplit(expr, branch1, branch2; discardProp=0.05, minCentralProp=0.75, nConsideredPCs=3,
                signed=false, getDetails=true)

How clearly two groups of genes separate along the combination of principal components that
best tells them apart: near 1 for two modules, near 0 (or -1 when the peaks overlap) for
one. `expr` must be standardized and complete, with `branch1`, `branch2` gene indices.

Returns `(middleCounts, criterion, split, histograms)`, or `split` alone without
`getDetails`. Histogram counts are relative to the tallest bin. Experimental in WGCNA.
"""
function branchSplit(expr::AbstractMatrix{<:Real}, branch1, branch2; discardProp::Real=0.05,
                     minCentralProp::Real=0.75, nConsideredPCs::Integer=3, signed::Bool=false,
                     getDetails::Bool=true)
    b1, b2 = collect(Int, branch1), collect(Int, branch2)
    n1, n2 = length(b1), length(b2)
    X = hcat(expr[:, b1] ./ sqrt(n1), expr[:, b2] ./ sqrt(n2))
    V = svd(X).V
    1 <= nConsideredPCs <= size(V, 2) || throw(ArgumentError(
        "nConsideredPCs must be between 1 and the smaller dimension of the data, $(size(V, 2))."))
    V = V[:, 1:nConsideredPCs] .* vcat(fill(sqrt(n1), n1), fill(sqrt(n2), n2))
    signed || (V = V .* sign.(V[:, 1]))
    groups = vcat(fill(1, n1), fill(2, n2))
    design = hcat(ones(n1 + n2), V)
    fitted = design * replace(_lm_coef(design, reshape(Float64.(groups), :, 1)), NaN => 0.0)
    breaks, mids, raw = _histograms_common_breaks(vec(fitted), groups, discardProp)

    top = maximum(maximum, raw)
    counts = [c ./ top for c in raw]
    level = minCentralProp * min(maximum(counts[1]), maximum(counts[2]))
    central = [c .> level for c in counts]
    hist = [(breaks=breaks, counts=c, mids=mids) for c in counts]
    out(middle, criterion, split) = getDetails ?
        (middleCounts=middle, criterion=criterion, split=split, histograms=hist) : split
    unsplit() = out(nothing, Float64(minCentralProp), -1.0)
    lo, hi = [minimum(mids[c]) for c in central], [maximum(mids[c]) for c in central]
    lo[1] <= hi[2] && lo[2] <= hi[1] && return unsplit()
    left, right = lo[1] > hi[2] ? (2, 1) : (1, 2)
    middle = hi[left] .< mids .< lo[right]
    k = count(middle)
    k == 0 && return unsplit()
    peak = min(mean(counts[1][central[1]]), mean(counts[2][central[2]]))
    between = counts[left][middle] .+ counts[right][middle]
    trough = mean(between) * sqrt(min(k + 1, 3) / min(k, 3))
    out(between, trough, (peak - trough) / peak)
end

# ----------------------------------------------------------------------------
# branchSplit_dissim
# ----------------------------------------------------------------------------

# Type-7 quantile in the arithmetic of matrixStats::colQuantiles and stats::quantile. The
# result is compared with the data for equality, so its last bit matters. `ties` is what
# stats::quantile does when both neighbours are equal: no interpolation.
function _quantile_edge(v::Vector{Float64}, p; ties::Bool)
    isempty(v) && return NaN
    x = sort(v)
    index = 1 + (length(x) - 1) * p
    lo, hi = floor(Int, index), ceil(Int, index)
    h = index - lo
    (h > 0 && !(ties && x[lo] == x[hi])) || return x[lo]
    (1 - h) * x[lo] + h * x[hi]
end

# Mean of each column's values between its minimum and its `p` quantile.
function _means_below_quantile(D, p; missingRows=Int[])
    rows = setdiff(axes(D, 1), missingRows)
    map(axes(D, 2)) do j
        v = D[rows, j]
        q = _quantile_edge(v, p; ties=!isempty(missingRows))
        _mean_narm(v[v .<= q])
    end
end

function _separation(x, y)
    (isempty(x) || isempty(y)) && return 0.0
    mx, my = _mean_narm(x), _mean_narm(y)
    isfinite(mx) && isfinite(my) || return 0.0
    spread(v) = (s = _var_narm(v); isnan(s) ? 0.0 : s)
    vx, vy = spread(x), spread(y)
    vx + vy == 0 && return my == mx ? 0.0 : Inf
    abs(my - mx) / (sqrt(vx) + sqrt(vy))
end

"""
    branchSplit_dissim(dissimMat, branch1, branch2, upperP; minNumberInSplit=5, getDetails=false)

Separation of two branches in a dissimilarity matrix. The genes of each branch closest to
the other branch (a proportion `upperP`, at least about `minNumberInSplit` genes) are
compared: their mean distance to near neighbours within their branch and in the other one,
in units of the standard deviations. Returns the larger of the two separations, or
`(split, distances)` with `getDetails`.
"""
function branchSplit_dissim(dissimMat::AbstractMatrix{<:Real}, branch1, branch2, upperP::Real;
                            minNumberInSplit::Real=5, getDetails::Bool=false)
    0 < upperP <= 1 || throw(ArgumentError("upperP must be in (0, 1]."))
    b = (collect(Int, branch1), collect(Int, branch2))
    any(isempty, b) && throw(ArgumentError("both branches must contain genes."))
    D = Matrix{Float64}(dissimMat)
    between, back = D[b[2], b[1]], D[b[1], b[2]]
    any(isnan, between) || any(isnan, back) && throw(ArgumentError("dissimMat contains missing values."))
    p = map(x -> min(1.0, upperP / min(1.0, length(x) / (minNumberInSplit / upperP))), b)
    near = map((between, back), p) do M, q
        a = _means_below_quantile(M, q)
        findall(a .<= _quantile_edge(a, q; ties=true))
    end
    # The selected genes are left out of their own branch.
    within1 = _means_below_quantile(D[b[1], b[1][near[1]]], p[1]; missingRows=near[1])
    from1to2 = _means_below_quantile(D[b[2], b[1][near[1]]], p[2])
    within2 = _means_below_quantile(D[b[2], b[2][near[2]]], p[2]; missingRows=near[2])
    from2to1 = _means_below_quantile(D[b[1], b[2][near[2]]], p[1])
    split = max(_separation(within1, from1to2), _separation(within2, from2to1))
    getDetails ? (split=split, distances=(within1=within1, from1to2=from1to2, within2=within2, from2to1=from2to1)) : split
end

# ----------------------------------------------------------------------------
# Splits from stability labels
# ----------------------------------------------------------------------------

# For each column of labels, the numbers of genes of each branch carrying every label that
# both branches share, in no particular order.
function _shared_label_counts(f, branch1, branch2, stabilityLabels, ignoreLabels)
    ignore = ignoreLabels isa Union{AbstractVector,Tuple,AbstractSet} ? ignoreLabels : (ignoreLabels,)
    (isempty(branch1) || isempty(branch2)) && throw(ArgumentError("both branches must contain genes."))
    any(b -> any(i -> _ismiss(i), view(stabilityLabels, b, :)), (branch1, branch2)) &&
        throw(ArgumentError("stabilityLabels contain missing values."))
    count_(b, l) = foldl((d, i) -> (k = stabilityLabels[i, l]; d[k] = get(d, k, 0) + 1; d), b;
                         init=Dict{eltype(stabilityLabels),Int}())
    for l in axes(stabilityLabels, 2)
        c1, c2 = count_(branch1, l), count_(branch2, l)
        f([(n, c2[k]) for (k, n) in c1 if haskey(c2, k) && !(k in ignore)])
    end
    size(stabilityLabels, 2)
end

"""
    branchSplitFromStabilityLabels(branch1, branch2, stabilityLabels; ignoreLabels=0)
    branchSplitFromStabilityLabels_prediction(...)
    branchSplitFromStabilityLabels_individualFraction(...)

Dissimilarity of two branches (gene indices) judged by alternative labelings, one per column
of `stabilityLabels`, for example from resampled data: 0 when the labels do not tell the
branches apart, 1 when no label occurs in both.

The first sums, over shared labels, the smaller of the two fractions of a branch that carry
the label. `_prediction` scores how many genes a label would assign to the wrong branch (for
experiments only, according to its authors). `_individualFraction` averages over genes the
share of the gene's label that belongs to its own branch. Missing labels are an error.
"""
function branchSplitFromStabilityLabels(branch1, branch2, stabilityLabels::AbstractMatrix; ignoreLabels=0)
    n1, n2, sim = length(branch1), length(branch2), Ref(0.0)
    n = _shared_label_counts(branch1, branch2, stabilityLabels, ignoreLabels) do shared
        sim[] += sum(((a, b),) -> min(a / n1, b / n2), shared; init=0.0)
    end
    1 - sim[] / n
end

function branchSplitFromStabilityLabels_prediction(branch1, branch2, stabilityLabels::AbstractMatrix; ignoreLabels=0)
    s = [0, 0]
    n = _shared_label_counts(branch1, branch2, stabilityLabels, ignoreLabels) do shared
        for (a, b) in shared
            a > b ? (s[2] += b) : (s[1] += a)
        end
    end
    1 - min(1.0, 2 * max(s[1] / (length(branch1) * n), s[2] / (length(branch2) * n)))
end

function branchSplitFromStabilityLabels_individualFraction(branch1, branch2, stabilityLabels::AbstractMatrix;
                                                           ignoreLabels=0, verbose::Integer=0, indent::Integer=0)
    n1, n2 = length(branch1), length(branch2)
    s = [0.0, 0.0]
    n = _shared_label_counts(branch1, branch2, stabilityLabels, ignoreLabels) do shared
        s .+= (n1, n2)                      # genes whose label is not shared count fully
        for (a, b) in shared
            s[1] -= a * (1 - max(0.5, a / (a + b)))
            s[2] -= b * (1 - max(0.5, b / (a + b)))
        end
    end
    min(2 * s[1] / (n1 * n) - 1, 2 * s[2] / (n2 * n) - 1)
end
