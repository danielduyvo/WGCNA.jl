# Comparing clusterings, predictions and eigengene networks (R/coClustering.R,
# R/accuracyMeasures.R and parts of R/Functions.R).

"""
    coClustering(clusters_ref, clusters_test; tupletSize=2, unassignedLabel=0) -> (modules, values)

For each reference cluster, the proportion of its pairs (or larger tuplets) of objects that
share a cluster in the test clustering. Clusters with fewer than `tupletSize` objects get `NaN`.
R fails if the test clustering has a single cluster besides `unassignedLabel`.
"""
function coClustering(clusters_ref::AbstractVector, clusters_test::AbstractVector; tupletSize::Integer=2, unassignedLabel=0)
    length(clusters_ref) == length(clusters_test) || throw(ArgumentError("the clusterings must have the same length."))
    keep = [!_ismiss(a) && !_ismiss(b) for (a, b) in zip(clusters_ref, clusters_test)]
    unassigned = _r_string(unassignedLabel)
    levels(l) = [x for x in sort(unique(l)) if _r_string(x) != unassigned]
    ref, test = clusters_ref[keep], clusters_test[keep]
    modules = levels(ref)
    T = [count(i -> ref[i] == m && test[i] == c, eachindex(ref)) for c in levels(test), m in modules]
    (modules=modules, values=[sum(_choose(n, tupletSize) for n in view(T, :, j); init=0.0) /
        _choose(count(x -> !_ismiss(x) && x == m, clusters_ref), tupletSize) for (j, m) in enumerate(modules)])
end

"""
    coClustering_permutationTest(clusters_ref, clusters_test; tupletSize=2, nPermutations=100,
                                 unassignedLabel=0, randomSeed=12345)

[`coClustering`](@ref) with Z scores from permutations of the test labels, equal to R's for the
same seed. Returns `modules`, `observed`, `Z`, `permuted_mean`, `permuted_sd` and `permuted_cc`
(permutations x modules).
"""
function coClustering_permutationTest(clusters_ref::AbstractVector, clusters_test::AbstractVector; tupletSize::Integer=2,
        nPermutations::Integer=100, unassignedLabel=0, randomSeed::Union{Nothing,Integer,RRNG}=12345,
        verbose::Integer=0, indent::Integer=0)
    rng = _as_rrng(something(randomSeed, _random_seed()))
    cc(test) = coClustering(clusters_ref, test; tupletSize=tupletSize, unassignedLabel=unassignedLabel)
    observed = cc(clusters_test)
    permuted = Matrix{Float64}(undef, nPermutations, length(observed.modules))
    for p in 1:nPermutations
        permuted[p, :] = cc(clusters_test[r_sample(rng, length(clusters_test))]).values
    end
    means = [sum(c) / nPermutations for c in eachcol(permuted)]
    sds = _colmap(_sd_narm, permuted)
    (modules=observed.modules, observed=observed.values, Z=(observed.values .- means) ./ sds,
     permuted_mean=means, permuted_sd=sds, permuted_cc=permuted)
end

"""
    randIndex(tab; adjust=true) -> Float64

Rand index of two clusterings from their contingency table, adjusted for chance by default.
"""
function randIndex(tab::AbstractMatrix{<:Real}; adjust::Bool=true)
    pairs2(x) = x < 2 ? 0.0 : x * (x - 1) / 2
    a = sum(pairs2, tab)
    b, c = sum(pairs2, sum(tab; dims=2)), sum(pairs2, sum(tab; dims=1))
    all_ = pairs2(sum(tab))
    adjust ? (a - b * c / all_) / (0.5 * (b + c) - b * c / all_) : (all_ - b - c + 2a) / all_
end

# Concordance of `x` with uncensored `y` over pairs untied in both: Hmisc::rcorr.cens(x, y, outx=TRUE).
function _cindex(x::Vector{Float64}, y::Vector{Float64})
    ord = sortperm(y)
    value = sort(unique(x))
    rank_ = [searchsortedfirst(value, v) for v in x]
    tree = zeros(Int, length(value))                # Fenwick tree of the x of smaller y
    below(i) = (s = 0; while i > 0; s += tree[i]; i -= i & -i; end; s)
    conc = disc = seen = 0
    i = 1
    while i <= length(ord)
        j = i
        while j < length(ord) && y[ord[j + 1]] == y[ord[i]]
            j += 1
        end
        for k in ord[i:j]
            conc += below(rank_[k] - 1)
            disc += seen - below(rank_[k])
        end
        for k in ord[i:j]
            r = rank_[k]
            while r <= length(tree)
                tree[r] += 1
                r += r & -r
            end
            seen += 1
        end
        i = j + 1
    end
    conc / (conc + disc)
end

"""
    accuracyMeasures(predicted, observed=nothing; type="auto", levels=nothing,
                     negativeLevel=levels[2], positiveLevel=levels[1]) -> (Measure, Value)

Accuracy of a prediction. With two levels (`type="binary"`): error rate, sensitivity, specificity
and related measures. Otherwise (`"quantitative"`): correlation, mean square error and concordance.
`predicted` may also be a 2x2 table with predicted levels in rows and observed ones in columns,
both in the order given by `levels`, which is then required (R takes them from the column names).

As in R, "MedianAbsoluteError" is the median of the squared, not absolute, errors.
"""
function accuracyMeasures(predicted::AbstractVecOrMat, observed::Union{Nothing,AbstractVector}=nothing; type::AbstractString="auto",
        levels=nothing, negativeLevel=nothing, positiveLevel=nothing)
    type in ("auto", "binary", "quantitative") || throw(ArgumentError("type must be \"auto\", \"binary\" or \"quantitative\"."))
    isTable = predicted isa AbstractMatrix
    if isTable
        size(predicted) == (2, 2) || throw(ArgumentError("If supplying a matrix in 'predicted', it must be a 2x2 contingency table."))
        type == "quantitative" && throw(ArgumentError("When 'type' is \"quantitative\", 'predicted' cannot be a matrix."))
        levels === nothing && throw(ArgumentError("a contingency table needs 'levels'."))
    else
        observed === nothing && throw(ArgumentError("When 'predicted' is a vector, 'observed' must be given."))
        length(predicted) == length(observed) || throw(ArgumentError("'predicted' and 'observed' must be vectors of the same length."))
        levels === nothing && (levels = sort(unique(filter(!_ismiss, vcat(observed, predicted)))))
    end
    if type == "quantitative" || (!isTable && type == "auto" && length(levels) != 2)
        p, o = Float64.(coalesce.(predicted, NaN)), Float64.(coalesce.(observed, NaN))
        ok = findall(.!isnan.(p) .& .!isnan.(o))
        r, sq = _vector_cor(p, o), (p[ok] .- o[ok]) .^ 2
        return (Measure=["Cor", "R.squared", "MeanSquareError", "MedianAbsoluteError", "Cindex"],
                Value=[r, r^2, _mean_narm(sq), isempty(sq) ? NaN : median(sq), _cindex(p[ok], o[ok])])
    end
    length(levels) == 2 || throw(ArgumentError("'levels' must contain 2 entries (the possible values of the binary variables)."))
    negativeLevel, positiveLevel = something(negativeLevel, levels[2]), something(positiveLevel, levels[1])
    negativeLevel == positiveLevel && throw(ArgumentError("'negativeLevel' and 'positiveLevel' cannot be the same."))
    neg, pos = findfirst(==(negativeLevel), levels), findfirst(==(positiveLevel), levels)
    (neg === nothing || pos === nothing) && throw(ArgumentError("'negativeLevel' and 'positiveLevel' must be among the levels."))
    same(a, b) = !_ismiss(a) && a == b
    tab = isTable ? Float64.(predicted) :
        Float64[count(i -> same(predicted[i], a) && same(observed[i], b), eachindex(predicted)) for a in levels, b in levels]
    any(<(0), tab) && throw(ArgumentError("The input table cannot contain negative numbers."))
    any(isnan, tab) && @warn "Missing data should not be present in input."
    all(x -> isnan(x) || abs(x - round(x)) < sqrt(eps()), tab) || @warn "The input table contains non-integers, which does not make sense."
    total = sum(_nn(vec(tab)); init=0.0)
    total == 0 && @warn "The input table has zero observations (sum of all cells is zero)."
    TP, FP, FN, TN = tab[pos, pos], tab[pos, neg], tab[neg, pos], tab[neg, neg]
    ratio(a, b) = b == 0 ? NaN : a / b
    accuracy = ratio(sum(_nn([tab[1, 1], tab[2, 2]]); init=0.0), total)
    spec, sens = ratio(TN, FP + TN), ratio(TP, TP + FN)
    (Measure=["Error.Rate", "Accuracy", "Specificity", "Sensitivity", "NegativePredictiveValue", "PositivePredictiveValue",
              "FalsePositiveRate", "FalseNegativeRate", "Power", "LikelihoodRatioPositive", "LikelihoodRatioNegative",
              "NaiveErrorRate", "NegativeLevel", "PositiveLevel"],
     Value=Any[1 - accuracy, accuracy, spec, sens, ratio(TN, FN + TN), ratio(TP, TP + FP), 1 - spec, 1 - sens, sens,
               ratio(sens, 1 - spec), ratio(1 - sens, spec), ratio(min(TP + FN, FP + TN), total), negativeLevel, positiveLevel])
end

# ----------------------------------------------------------------------------
# Preservation of eigengene networks and of connectivities
# ----------------------------------------------------------------------------

# Correlations of the eigengenes of each set, without the grey one, and their names.
function _eigengene_cors(multiME, setLabels, excludeGrey, greyLabel)
    n = length(multiME)
    n == length(setLabels) || throw(ArgumentError("The lengths of multiME and setLabels must equal."))
    n > 1 || throw(ArgumentError("multiME must hold at least two sets."))
    names = get(multiME[1].attrs, :colnames, nothing)
    names === nothing && excludeGrey && throw(ArgumentError("the eigengenes need column names to exclude the grey one."))
    names === nothing && (names = ["ME$i" for i in 1:size(multiME[1].data, 2)])
    use = [!excludeGrey || String(chop(s; head=min(2, length(s)), tail=0)) != _r_string(greyLabel) for s in names]
    any(use) || throw(ArgumentError("no eigengenes are left without the grey one."))
    [_cor(Matrix{Float64}(s.data[:, use])) for s in multiME], _make_unique(names[use])
end
_eigengene_cors(MEs::AbstractVector{ModuleEigengenes}, args...) = _eigengene_cors(MultiData([DataSet(M.eigengenes;
    colnames=moduleColor_getMEprefix() .* M.levels) for M in MEs]), args...)
_hyperbolic(a, b) = 1 - abs(tanh((a - b) / (abs(a) + abs(b))^2))

"""
    correlationPreservation(multiME, setLabels; excludeGrey=true, greyLabel="grey") -> (modules, names, data)

For each eigengene and each two sets, the sum over the other eigengenes of how well their
correlation with it is preserved. `multiME` is the result of
[`multiSetMEs`](@ref), or a [`MultiData`](@ref) of eigengenes with column names.
"""
function correlationPreservation(multiME, setLabels::AbstractVector; excludeGrey::Bool=true, greyLabel="grey")
    C, modules = _eigengene_cors(multiME, setLabels, excludeGrey, greyLabel)
    sets = [(i, j) for i in eachindex(C) for j in (i + 1):length(C)]
    (modules=modules, names=["$(setLabels[i]) :: $(setLabels[j])" for (i, j) in sets],
     data=reduce(hcat, [vec(sum(_hyperbolic.(C[i], C[j]); dims=2)) .- 1 for (i, j) in sets]))
end

"""
    setCorrelationPreservation(multiME, setLabels; excludeGrey=true, greyLabel="grey", method="absolute") -> Matrix

Mean preservation of the eigengene correlations between each two sets, on an `"absolute"` or
`"hyperbolic"` scale. The diagonal is 0.
"""
function setCorrelationPreservation(multiME, setLabels::AbstractVector; excludeGrey::Bool=true, greyLabel="grey",
                                    method::AbstractString="absolute")
    m = findfirst(startswith(method), ("absolute", "hyperbolic"))
    (m === nothing || isempty(method)) && throw(ArgumentError("Unrecognized method given. Recognized methods are absolute, hyperbolic."))
    C, _ = _eigengene_cors(multiME, setLabels, excludeGrey, greyLabel)
    f = m == 1 ? (a, b) -> 1 - abs(a - b) / 2 : _hyperbolic
    k, n = size(C[1], 1), length(C)
    S = zeros(n, n)
    for i in 1:n, j in (i + 1):n
        S[i, j] = S[j, i] = sum(f(C[i][a, b], C[j][a, b]) for b in 1:k for a in 1:(b - 1); init=0.0) / (k * (k - 1) / 2)
    end
    S
end

"""
    preservationNetworkConnectivity(multiExpr; useSets=nothing, useGenes=nothing, corFnc="cor", corOptions=(;),
        networkType="unsigned", power=6, sampleLinks=nothing, nLinks=5000, blockSize=1000, setSeed=12345, weightPower=2)

Mean preservation of each gene's adjacencies across sets: over all sets (`complete`) and for
each two (`pairwise`, genes x pairs named in `pairs`), plain, `Weighted` by adjacency^`weightPower`,
on a `Hyperbolic` scale, and both. With more than `nLinks` genes, or `sampleLinks=true`, only the
adjacencies with `nLinks` random genes are used.

As in R, the hyperbolic measures are `NaN` for a gene that has zero adjacency with another in both
sets, which happens to nearly every gene of a signed hybrid network.
"""
function preservationNetworkConnectivity(multiExpr::MultiData; useSets=nothing, useGenes=nothing, corFnc="cor", corOptions=(;),
        networkType::AbstractString="unsigned", power::Real=6, sampleLinks::Union{Nothing,Bool}=nothing, nLinks::Integer=5000,
        blockSize::Integer=1000, setSeed::Union{Nothing,Integer}=12345, weightPower::Real=2, nThreads::Integer=0,
        verbose::Integer=0, indent::Integer=0)
    checkSets(multiExpr)
    sets, genes = something(useSets, 1:length(multiExpr)), something(useGenes, Colon())
    X = [Matrix{Float64}(multiExpr[s].data[:, genes]) for s in sets]
    p, nSets = size(X[1], 2), length(X)
    nSets > 1 || throw(ArgumentError("at least two sets are needed."))
    blockSize >= 1 || throw(ArgumentError("blockSize must be positive."))
    _check_network_type(networkType)
    f = _assoc_function(corFnc, corOptions)
    pool = _neighbor_pool(X[1], sampleLinks, nLinks, setSeed)
    links = something(pool, 1:p)
    self = falses(p)
    self[links] .= true
    pairs_ = [(i, j) for i in 1:nSets for j in (i + 1):nSets]
    # Columns: all sets together, then each pair. Third dimension: the four measures.
    out = Array{Float64}(undef, p, 1 + length(pairs_), 4)
    # Keep blocks to 1e8 adjacencies, as R does.
    blockSize = max(1, min(blockSize, floor(Int, 1e8 / length(links))))
    from = pool === nothing ? X : [x[:, pool] for x in X]
    for first_ in 1:blockSize:p
        block = first_:min(first_ + blockSize - 1, p)
        A = [_cor_to_adjacency!(f(from[s], X[s][:, block]), networkType, power) for s in 1:nSets]
        any(a -> any(isnan, a), A) && throw(ArgumentError("NA values present in adjacency - this function cannot handle them."))
        _parallel(length(block), nThreads) do next
            while (j = next()) != 0
                g = block[j]
                for c in 0:length(pairs_)
                    which_ = c == 0 ? (1:nSets) : pairs_[c]
                    plain = weighted = hyper = both = total = 0.0
                    for (i, link) in enumerate(links)
                        link == g && continue           # R counts this link and then subtracts it
                        lo, hi = extrema(A[s][i, j] for s in which_)
                        w = ((hi + lo) / 2)^weightPower
                        d = hi - lo
                        h = 1 - tanh(d / (hi + lo)^2)
                        plain += 1 - d
                        weighted += (1 - d) * w
                        hyper += h
                        both += h * w
                        total += w
                    end
                    n = length(links) - self[g]
                    out[g, c + 1, :] .= (plain / n, weighted / total, hyper / n, both / total)
                end
            end
        end
    end
    pick(k) = (out[:, 2:end, k], out[:, 1, k])
    (pairwise, complete), (pw, cw), (ph, ch), (pwh, cwh) = pick.(1:4)
    (pairwise=pairwise, complete=complete, pairwiseWeighted=pw, completeWeighted=cw, pairwiseHyperbolic=ph,
     completeHyperbolic=ch, pairwiseWeightedHyperbolic=pwh, completeWeightedHyperbolic=cwh,
     pairs=["$i vs $j" for (i, j) in pairs_])
end
