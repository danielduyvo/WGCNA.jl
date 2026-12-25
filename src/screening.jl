# Screening genes against a trait: one at a time, over several sets, and with the help of
# network modules (R/Functions.R).

"""
    standardScreeningNumericTrait(datExpr, yNumeric; corFnc="cor", corOptions=(;), alternative="two.sided",
                                  qValues=true, areaUnderROC=true, geneNames=nothing)

Association of each column of `datExpr` with a numeric trait, as a `NamedTuple` of columns: `ID`,
`cor`, `Z` (Fisher), `pvalueStudent`, `qvalueStudent` if `qValues` (`NaN` if they cannot be
calculated), `AreaUnderROC` (concordance index) if `areaUnderROC`, and `nPresentSamples`.
"""
function standardScreeningNumericTrait(datExpr::AbstractMatrix{<:Real}, yNumeric::AbstractVector; corFnc="cor", corOptions=(;),
        alternative::AbstractString="two.sided", qValues::Bool=true, areaUnderROC::Bool=true, geneNames=nothing)
    X, y = Matrix{Float64}(datExpr), _numbers(yNumeric)
    length(y) == size(X, 1) || throw(ArgumentError("the length of the sample trait y does not equal the number of rows of datExpr"))
    alt = _match_arg_alternative(alternative)
    r = vec(_assoc_function(corFnc, corOptions)(X, _colmat(y)))
    n = [count(i -> !isnan(X[i, j]) && !isnan(y[i]), eachindex(y)) for j in axes(X, 2)]
    pvalue(r, n) = begin
        (n > 2 && !isnan(r)) || return NaN
        T = sqrt(n - 2) * r / sqrt(1 - r^2)
        alt == "two.sided" ? 2 * _pt_cdf(abs(T), n - 2; lower_tail=false) : _pt_cdf(T, n - 2; lower_tail=alt == "less")
    end
    p = pvalue.(r, n)
    Z = [n[j] >= 2 ? 0.5 * log((1 + r[j]) / (1 - r[j])) * sqrt(n[j] - 2) : NaN for j in eachindex(r)]
    out = (ID=geneNames === nothing ? ["Variable.$j" for j in axes(X, 2)] : collect(geneNames), cor=r, Z=Z, pvalueStudent=p)
    qValues && (out = merge(out, (qvalueStudent=something(_qvalue_narm(p), fill(NaN, length(p))),)))
    if areaUnderROC
        A, events = Vector{Float64}(undef, size(X, 2)), ones(length(y))
        Threads.@threads for j in axes(X, 2)
            A[j] = _censored_cindex(view(X, :, j), y, events)
        end
        out = merge(out, (AreaUnderROC=A,))
    end
    merge(out, (nPresentSamples=n,))
end
_numbers(y) = Float64[_ismiss(v) ? NaN : Float64(v) for v in y]

"""
    metaZfunction(datZ; columnweights=nothing) -> Vector

Stouffer's combined Z statistic of each row of `datZ`, whose columns are studies. Missing entries are
left out, with their weights.
"""
function metaZfunction(datZ::AbstractMatrix{<:Real}; columnweights=nothing)
    w = columnweights === nothing ? ones(size(datZ, 2)) : collect(Float64, columnweights)
    length(w) == size(datZ, 2) || throw(ArgumentError("'columnweights' must have one entry per column of datZ."))
    map(eachrow(datZ)) do z
        ok = findall(!isnan, z)
        sum(z[ok] .* w[ok]) / sqrt(sum(abs2, w[ok]))
    end
end

"""
    metaAnalysis(multiExpr, multiTrait; binary=nothing, metaAnalysisWeights=nothing, corFnc="cor", corOptions=(;),
                 getQvalues=false, getAreaUnderROC=false, useRankPvalue=true, rankPvalueOptions=(;), setNames=nothing,
                 kruskalTest=false, var_equal=false, metaKruskal=kruskalTest) -> (ID, names, data)

Association of genes with one trait in several sets, combined by Stouffer's method with equal weights,
weights by the square root of the number of samples, by that number, and by `metaAnalysisWeights` if given,
and by [`rankPvalue`](@ref). `multiTrait` is a [`MultiData`](@ref) with one column per set, or a vector of
vectors.

A trait with at most two values in every set is `binary` and screened with
[`standardScreeningBinaryTrait`](@ref); the Z statistics then come from the p-values of its t-test, or of the
Kruskal-Wallis test if `metaKruskal`. Others use [`standardScreeningNumericTrait`](@ref).

Columns of `data` are named as in R, except that names of rank p-values always end in `Rank` or `Scale`. As in R, a set
where a gene has no statistic still counts in the denominator of the combined Z, which makes that Z smaller.
"""
function metaAnalysis(multiExpr::MultiData, multiTrait; binary::Union{Nothing,Bool}=nothing, metaAnalysisWeights=nothing,
        corFnc="cor", corOptions=(;), getQvalues::Bool=false, getAreaUnderROC::Bool=false, useRankPvalue::Bool=true,
        rankPvalueOptions=(;), setNames=nothing, kruskalTest::Bool=false, var_equal::Bool=false, metaKruskal::Bool=kruskalTest)
    size_ = checkSets(multiExpr)
    k, p = size_.nSets, size_.nGenes
    column(t::DataSet) = column(t.data)
    column(t::AbstractVector) = t
    column(t::AbstractMatrix) = size(t, 2) == 1 ? t[:, 1] : throw(ArgumentError("This function only works for a single trait."))
    length(multiTrait) == k || throw(ArgumentError("The number of sets in 'multiExpr' and 'multiTrait' must be the same."))
    traits = [column(multiTrait[s]) for s in 1:k]
    length.(traits) == size_.nSamples ||
        throw(ArgumentError("Numbers of samples in each set of 'multiExpr' and 'multiTrait' must be the same."))
    metaKruskal && !kruskalTest &&
        throw(ArgumentError("Kruskal statistic meta-analysis requires kruskal test. Use kruskalTest=true."))
    if metaAnalysisWeights !== nothing
        length(metaAnalysisWeights) == k || throw(ArgumentError("Length of 'metaAnalysisWeights' must equal the number of sets in 'multiExpr'."))
        all(w -> isfinite(w) && w >= 0, metaAnalysisWeights) || throw(ArgumentError("All weights in 'metaAnalysisWeights' must be positive."))
    end
    sets = something(setNames, multiExpr.names)
    isbinary = something(binary, all(t -> length(unique(v for v in t if !_ismiss(v))) <= 2, traits))
    results = map(1:k) do s
        isbinary || return standardScreeningNumericTrait(multiExpr[s].data, traits[s]; corFnc, corOptions, qValues=getQvalues,
                                                         areaUnderROC=getAreaUnderROC)
        standardScreeningBinaryTrait(multiExpr[s].data, traits[s]; corFnc=_cor_function(corFnc), corOptions, kruskalTest,
                                     qValues=getQvalues, var_equal)
    end
    stats(field) = reduce(hcat, [r[field] for r in results])
    N = Float64.(stats(:nPresentSamples))
    Z = isbinary ? sign.(stats(metaKruskal ? :statKruskalSigned : :tStudent)) .*
                   .-_qnorm.(stats(metaKruskal ? :pvalueKruskal : :pvalueStudent) ./ 2) : stats(:Z)
    weights = ["equalWeights" => N .^ 0, "RootDoFWeights" => sqrt.(N), "DoFWeights" => N]
    metaAnalysisWeights === nothing || push!(weights, "userWeights" => repeat(collect(Float64, metaAnalysisWeights)', p))
    t = _Table()
    for (name, W) in weights
        z = [sum(_nn(Z[i, :] .* W[i, :]); init=0.0) / sqrt(sum(abs2, view(W, i, :))) for i in 1:p]
        pv = 2 .* _norm_upper.(abs.(z))
        _add!(t, "Z.$name", z)
        _add!(t, "p.$name", pv)
        getQvalues && _add!(t, "q.$name", qvalue_restricted(pv))
    end
    if useRankPvalue
        for (name, W) in weights
            r = _rank_columns(Z, W, merge((calculateQvalue=getQvalues,), NamedTuple(rankPvalueOptions)))
            foreach(f -> _add!(t, "$f.$name", r[f]), keys(r))
        end
    end
    for f in keys(results[1])
        f in (:ID, :levels) && continue
        all(r -> haskey(r, f), results) || continue        # q-values that failed in some set
        name = isbinary ? _binary_name(f, join(_r_string.(results[1].levels), ".vs.")) : string(f)
        foreach(s -> _add!(t, "$name.$(sets[s])", results[s][f]), 1:k)
    end
    isbinary && foreach(s -> _add!(t, "Z.$(sets[s])", Z[:, s]), 1:k)
    (ID=_gene_ids(multiExpr), names=t.names, data=_values(t))
end
# R's names for the columns of standardScreeningBinaryTrait.
_binary_name(f, vs) = f == :tStudent ? "t.Student.$vs" : f in (:pvalueStudent, :FoldChange) ? "$f.$vs" :
    f == :statKruskalSigned ? "stat.Kruskal.signed" : f == :statKruskal ? "stat.Kruskal" : f == :pvalueKruskal ? "pvaluekruskal" :
    f in (:SE_FirstGroup, :SE_SecondGroup) ? replace(string(f), "_" => ".") : f == :qStudent ? "q.Student" :
    f == :qKruskal ? "q.Kruskal" : string(f)

# Genes with the `n` highest values, ties in order of position. Missing values come last.
_top(v, n) = sortperm(v; by=x -> (isnan(x), isnan(x) ? 0.0 : -x + 0.0), alg=MergeSort)[1:floor(Int, clamp(n, 0, length(v)))]

"""
    corPredictionSuccess(corPrediction, corTestSet; topNumber=100)
        -> (topNumber, meancorTestSetOverall, meancorTestSetPositive, meancorTestSetNegative)

How well each column of `corPrediction` predicts correlations found in independent data: the mean of
`corTestSet` over the genes with the `topNumber` highest predictions, over those with the lowest, and half the
difference. Each is a matrix with a row per entry of `topNumber` and a column per predictor.
"""
function corPredictionSuccess(corPrediction::AbstractVecOrMat{<:Real}, corTestSet::AbstractVector{<:Real}; topNumber=100)
    P, y = _colmat(corPrediction), Float64.(corTestSet)
    length(y) == size(P, 1) || throw(ArgumentError("non-compatible dimensions of 'corPrediction' and 'corTestSet'"))
    tops = collect(topNumber isa Number ? [topNumber] : topNumber)
    high = [_mean_narm(y[_top(P[:, i], n)]) for n in tops, i in axes(P, 2)]
    low = [_mean_narm(y[_top(-P[:, i], n)]) for n in tops, i in axes(P, 2)]
    (topNumber=tops, meancorTestSetOverall=(high .- low) ./ 2, meancorTestSetPositive=high, meancorTestSetNegative=low)
end

"""
    relativeCorPredictionSuccess(corPredictionNew, corPredictionStandard, corTestSet; topNumber=100)
        -> (topNumber, kruskalP)

Whether new predictions of correlations do better than a standard one: Kruskal-Wallis p-values comparing
`corTestSet` over the top genes of each column of `corPredictionNew` with those of
`corPredictionStandard`, with the sign turned for genes predicted to be negative. The p-value is 1 where the new
prediction does worse. Rows follow `topNumber`.
"""
function relativeCorPredictionSuccess(corPredictionNew::AbstractVecOrMat{<:Real}, corPredictionStandard::AbstractVector{<:Real},
        corTestSet::AbstractVector{<:Real}; topNumber=100)
    P, y = _colmat(corPredictionNew), Float64.(corTestSet)
    length(y) == size(P, 1) || throw(ArgumentError("non-compatible dimensions of 'corPrediction' and 'corTestSet'."))
    length(y) == length(corPredictionStandard) ||
        throw(ArgumentError("non-compatible dimensions of 'corTestSet' and 'corPredictionStandard'."))
    tops = collect(topNumber isa Number ? [topNumber] : topNumber)
    signed(v, n) = _nn(vcat(y[_top(v, n)], -y[_top(-v, n)]))
    p = map(Iterators.product(tops, axes(P, 2))) do (n, i)
        new, standard = signed(P[:, i], n), signed(Float64.(corPredictionStandard), n)
        pv = _kruskal2(standard, new)[2]
        isnan(pv) ? NaN : _mean_narm(new) < _mean_narm(standard) ? 1.0 : pv
    end
    (topNumber=tops, kruskalP=p)
end

# ----------------------------------------------------------------------------
# Screening with module eigengenes
# ----------------------------------------------------------------------------

_eigengene_matrix(ME::ModuleEigengenes, names) = (ME.eigengenes, something(names, ME.levels))
_eigengene_matrix(ME::AbstractVecOrMat, names) = (M = _colmat(ME); (M, something(names, string.(axes(M, 2)))))

_odd(power) = (k = trunc(Int, power); iseven(k) ? k + 1 : k)
_n_available(X) = vec(sum(.!isnan.(X); dims=1))

function _useful_genes(X)
    ok = [count(!isnan, c) >= _MIN_N && _var_narm(c) > 0 for c in eachcol(X)]
    count(ok) >= 3 || throw(ArgumentError("there are not enough useful genes: the others have fewer than 4 observations or are constant."))
    ok
end

"""
    networkScreening(y, datME, datExpr; corFnc="cor", corOptions=(;), oddPower=3, blockSize=1000,
                     minimumSampleSize=4, addMEy=true, removeDiag=false, weightESy=0.5, getQValues=true)

Association of genes with the trait `y`, strengthened by module membership: the weighted correlation of a gene
sums, over the module eigengenes `datME` (a matrix or [`ModuleEigengenes`](@ref)), its correlation with the eigengene
times the eigengene's correlation with `y`, each to the power `oddPower`. Returns a `NamedTuple` of columns, `p_`, `q_`,
`cor_` and `Z_`, each for `Weighted` and `Standard`, the ordinary correlation.

`addMEy` counts `y` itself as an eigengene, with the correlation `weightESy + (1 - weightESy) * m`, where `m` is the largest
absolute correlation of the other eigengenes in its block of `blockSize` (0 if there are none).

Fields are called `cor_` whatever `corFnc` is, where R puts its name. R also prints the overlap of the two rankings. P-values
are accurate below 1e-16, where R returns 0.
"""
function networkScreening(y::AbstractVector, datME, datExpr::AbstractMatrix{<:Real}; corFnc="cor", corOptions=(;), oddPower::Real=3,
        blockSize::Integer=1000, minimumSampleSize::Real=_MIN_N, addMEy::Bool=true, removeDiag::Bool=false, weightESy::Real=0.5,
        getQValues::Bool=true)
    X, Y = Matrix{Float64}(datExpr), _colmat(_numbers(y))
    ME = _eigengene_matrix(datME, nothing)[1]
    size(Y, 1) == size(X, 1) == size(ME, 1) || throw(ArgumentError("'y', 'datME' and 'datExpr' must have the same number of samples."))
    f, k, p = _assoc_function(corFnc, corOptions), _odd(oddPower), size(X, 2)
    p > size(ME, 2) && addMEy && (ME = hcat(Y, ME))
    q = size(ME, 2)
    n = _n_available(X)
    few = n .< minimumSampleSize
    standard = vec(f(Y, X))
    standard[few] .= NaN
    # With a single gene R starts the sum from its own correlation.
    raw = p == 1 ? vec(f(Y, X)) : zeros(p)
    for lo in 1:blockSize:q
        block = lo:min(lo + blockSize - 1, q)
        K = signedKME(X, ME[:, block]; corFnc, corOptions)
        E = vec(f(Y, ME[:, block]))
        others = maximum(abs, [e for e in E if e < 0.999]; init=0.0)
        E = [e > 0.999 ? weightESy + (1 - weightESy) * others : e for e in E]
        if p == q
            removeDiag && foreach(j -> K[block[j], j] = 0, eachindex(block))
            replace!(K, NaN => 0.0)
            replace!(E, NaN => 0.0)
        end
        raw .+= (K .^ k) * (E .^ k)
    end
    raw ./= q
    raw[few] .= NaN
    shrink(r) = maximum(abs, _nn(r); init=0.0) == 1 ? r ./ 1.0000001 : r
    z(r) = [m >= 2 ? sqrt(m - 2) * c / sqrt(1 - c^2) : NaN for (c, m) in zip(shrink(r), n)]
    total(v) = sum(abs, _nn(v); init=0.0)
    zw, zs = z(raw), z(standard)
    total(zw) > 0 && (zw .*= total(zs) / total(zw))
    pv(v) = [m > 2 ? 2 * _pt_cdf(abs(a), m - 2; lower_tail=false) : NaN for (a, m) in zip(v, n)]
    pw, ps = pv(zw), pv(zs)
    qv(v) = getQValues ? something(_qvalue_narm(replace(v, NaN => 1.0)), fill(NaN, p)) : fill(NaN, p)
    h = [m > 2 ? a / sqrt(m - 2) : NaN for (a, m) in zip(zw, n)]
    (p_Weighted=pw, q_Weighted=qv(pw), cor_Weighted=h ./ sqrt.(1 .+ h .^ 2), Z_Weighted=zw,
     p_Standard=ps, q_Standard=qv(ps), cor_Standard=shrink(standard), Z_Standard=zs)
end

"""
    networkScreeningGS(datExpr, datME, GS; oddPower=3, blockSize=1000, minimumSampleSize=4, addGS=true)
        -> (GS_Weighted, GS)

Gene significance `GS` strengthened by module membership: the sum over eigengenes of kME times the module's
[`hubGeneSignificance`](@ref), from kME and `GS` to the power `oddPower`, scaled to the mean absolute value of `GS`, and
averaged with `GS` if `addGS`. `blockSize` limits memory in R and has no effect here. R fails with a single eigengene.
"""
function networkScreeningGS(datExpr::AbstractMatrix{<:Real}, datME, GS::AbstractVector; oddPower::Real=3, blockSize::Integer=1000,
        minimumSampleSize::Real=_MIN_N, addGS::Bool=true)
    X, g = Matrix{Float64}(datExpr), _numbers(GS)
    ME, k, p = _eigengene_matrix(datME, nothing)[1], _odd(oddPower), size(X, 2)
    size(X, 1) == size(ME, 1) || throw(ArgumentError("Expression data and the module eigengenes have different numbers of observations."))
    p == length(g) || throw(ArgumentError("The number of genes in the expression data does not match the length of the gene significance variable."))
    _useful_genes(X)
    K = signedKME(X, ME)
    H = hubGeneSignificance(K .^ k, g .^ k)
    if p == size(ME, 2)
        _setdiag!(K, 0.0)
        replace!(K, NaN => 0.0)
    end
    w = (K .^ k) * H ./ size(ME, 2)
    w[_n_available(X) .< minimumSampleSize] .= NaN
    size_ = _mean_narm(abs.(w))
    size_ > 0 && (w .*= _mean_narm(abs.(g)) / size_)
    addGS && (w = [_mean_narm([a, b]) for (a, b) in zip(w, g)])
    (GS_Weighted=w, GS=g)
end

# Eigengenes, their names, and the membership of all genes, for the automatic versions.
function _screening_modules(X, datME, moduleNames; power, networkType, detectCutHeight, minModuleSize)
    useful = _useful_genes(X)
    if datME === nothing
        datME = blockwiseModules(X[:, useful]; mergeCutHeight=dynamicMergeCut(size(X, 1)), TOMType="none", power, networkType,
                                 detectCutHeight, minModuleSize).MEs
        datME === nothing && throw(ArgumentError("module eigengenes could not be calculated."))
    end
    ME, names = _eigengene_matrix(datME, moduleNames)
    size(ME, 1) == size(X, 1) || throw(ArgumentError("Numbers of samples in 'datME' and 'datExpr' are incompatible."))
    MM = signedKME(X, ME)
    ME, names, MM, corPvalueStudent(MM, size(X, 1))
end

# Numbers of values in (0, 0.1], (0.1, 0.2], ..., (0.9, 1].
_tenths(a) = [count(v -> 0.1 * (i - 1) < v <= 0.1 * i, a) for i in 1:10]

"""
    automaticNetworkScreening(datExpr, y; power=6, networkType="unsigned", detectCutHeight=0.995,
        minModuleSize=min(20, p/2), datME=nothing, getQValues=true, moduleNames=nothing)
        -> (networkScreening, MM, MMPvalue, moduleNames, datME, eigengeneSignificance,
            eigengeneSignificance_pvalue, ESy, EScounts, AAcriterion)

Find modules with [`blockwiseModules`](@ref) (unless eigengenes `datME` are given) and screen genes for association with
the trait `y` with [`networkScreening`](@ref). `MM` and `MMPvalue` are genes by modules. `eigengeneSignificance` is the
correlation of each eigengene with `y`; `ESy` the value R attaches to `y` itself; `EScounts` the number of absolute
correlations in (0, 0.1], ..., (0.9, 1]; and `AAcriterion` the t statistic of the largest one.
"""
function automaticNetworkScreening(datExpr::AbstractMatrix{<:Real}, y::AbstractVector; power::Real=6, networkType::AbstractString="unsigned",
        detectCutHeight::Real=0.995, minModuleSize::Real=min(20, size(datExpr, 2) / 2), datME=nothing, getQValues::Bool=true,
        moduleNames=nothing)
    X, Y = Matrix{Float64}(datExpr), _numbers(y)
    length(Y) == size(X, 1) || throw(ArgumentError("Number of samples in 'y' and 'datExpr' disagree."))
    ME, names, MM, MMP = _screening_modules(X, datME, moduleNames; power, networkType, detectCutHeight, minModuleSize)
    NS = networkScreening(Y, ME, X; getQValues)
    ES = vec(_cor(_colmat(Y), ME))
    a = _nn(abs.(ES))
    top = maximum(a; init=0.0)
    pv = corPvalueStudent([e > 0.9999 ? 0.9999 : abs(e) for e in ES], count(!isnan, Y))
    (networkScreening=NS, MM=MM, MMPvalue=MMP, moduleNames=names, datME=ME, eigengeneSignificance=ES,
     eigengeneSignificance_pvalue=pv, ESy=(1 + top) / 2, EScounts=_tenths(a),
     AAcriterion=sqrt(length(Y) - 2) * top / sqrt(1 - top^2))
end

"""
    automaticNetworkScreeningGS(datExpr, GS; power=6, networkType="unsigned", detectCutHeight=0.995,
        minModuleSize=min(20, p/2), datME=nothing, moduleNames=nothing)
        -> (networkScreening, MM, MMPvalue, moduleNames, datME, hubGeneSignificance)

As [`automaticNetworkScreening`](@ref), for a gene significance measure `GS` instead of a sample trait, with
[`networkScreeningGS`](@ref).
"""
function automaticNetworkScreeningGS(datExpr::AbstractMatrix{<:Real}, GS::AbstractVector; power::Real=6,
        networkType::AbstractString="unsigned", detectCutHeight::Real=0.995, minModuleSize::Real=min(20, size(datExpr, 2) / 2),
        datME=nothing, moduleNames=nothing)
    X, g = Matrix{Float64}(datExpr), _numbers(GS)
    size(X, 2) == length(g) || throw(ArgumentError("length of gene significance variable GS does not equal the number of columns of datExpr."))
    ME, names, MM, MMP = _screening_modules(X, datME, moduleNames; power, networkType, detectCutHeight, minModuleSize)
    (networkScreening=networkScreeningGS(X, ME, g), MM=MM, MMPvalue=MMP, moduleNames=names, datME=ME,
     hubGeneSignificance=hubGeneSignificance(MM .^ 3, g .^ 3))
end
