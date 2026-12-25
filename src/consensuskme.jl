# Module membership over several sets, and representatives of gene groups
# (R/Functions.R, R/consensusRepresentatives.R).

_root(x) = x < 0 ? NaN : sqrt(x)
_norm_upper(z) = 0.5 * erfc(z / sqrt(2))

# stats::p.adjust(p, "fdr"), with missing values left out.
function _p_adjust_fdr(p)
    q = fill(NaN, length(p))
    seen = findall(!isnan, p)
    o = seen[sortperm(p[seen]; rev=true)]
    low, n = 1.0, length(o)
    for (i, k) in enumerate(o)
        low = min(low, p[k] * n / (n - i + 1))
        q[k] = low
    end
    q
end

"""
    qvalue_restricted(p; trapErrors=true, kwargs...) -> Vector

[`qvalue`](@ref) of the finite entries of `p`, `NaN` for the others. If the calculation fails
all are `NaN`, unless `trapErrors=false`.
"""
function qvalue_restricted(p::AbstractVector{<:Real}; trapErrors::Bool=true, kwargs...)
    q, fin = fill(NaN, length(p)), isfinite.(p)
    try
        q[fin] = qvalue(p[fin]; kwargs...).qvalues
    catch e
        (trapErrors && e isa Union{ArgumentError,DomainError,SingularException}) || rethrow()
    end
    q
end

"""
    rankPvalue(datS; columnweights=nothing, ties_method="average", calculateQvalue=true,
               pValueMethod="all") -> NamedTuple of vectors

Whether rows of `datS` (such as genes) have consistently low or high values across columns
(such as data sets). `"rank"` sums percentile ranks, `"scale"` sums standardized columns, and
`"all"` does both. `columnweights` are scaled to sum to 1, and missing entries are left out.

Fields are `pValueExtreme`, `pValueLow`, `pValueHigh` and, with `calculateQvalue`,
`qValueExtreme`, `qValueLow`, `qValueHigh`, each followed by `Rank` or `Scale`. `ties_method` is
`"average"`, `"min"`, `"max"` or `"first"`.
"""
function rankPvalue(datS::AbstractMatrix{<:Real}; columnweights=nothing, ties_method::AbstractString="average",
        calculateQvalue::Bool=true, pValueMethod::AbstractString="all")
    pValueMethod in ("all", "rank", "scale") || throw(ArgumentError("pValueMethod must be \"all\", \"rank\" or \"scale\"."))
    ties_method in ("average", "min", "max", "first") || throw(ArgumentError("Unrecognized ties_method \"$ties_method\"."))
    X = Matrix{Float64}(datS)
    n, k = size(X)
    w = columnweights === nothing ? ones(k) : collect(Float64, columnweights)
    length(w) == k || throw(ArgumentError("'columnweights' must have one entry per column of datS."))
    all(>=(0), w) || throw(ArgumentError("'columnweights' must be neither negative nor missing."))
    columnweights === nothing || (w ./= sum(w))
    present = .!isnan.(X)
    weight, spread = present * w, present * (w .^ 2)
    total(M) = [sum((M[i, j] * w[j] for j in 1:k if !isnan(M[i, j])); init=0.0) for i in 1:n]
    function ranks(v)
        r, seen = fill(NaN, n), findall(!isnan, v)
        isempty(seen) && return r
        x = v[seen] .+ 0.0                   # turns -0.0, which would sort before 0.0, into 0.0
        s = sort(x)
        r[seen] = ties_method == "average" ? _rank_average(x) : ties_method == "first" ? _rank_first(x) :
                  ties_method == "min" ? searchsortedfirst.(Ref(s), x) : searchsortedlast.(Ref(s), x)
        (r .- 0.5) ./ maximum(r[seen])
    end
    qs(p) = (q = fill(NaN, n); ok = .!isnan.(p); q[ok] = qvalue(p[ok]).qvalues; q)
    out = Pair{Symbol,Vector{Float64}}[]
    function report(suffix, extreme, low, high, qextreme)
        push!(out, Symbol(:pValueExtreme, suffix) => extreme, Symbol(:pValueLow, suffix) => low, Symbol(:pValueHigh, suffix) => high)
        calculateQvalue || return
        ql, qh = qs(low), qs(high)
        push!(out, Symbol(:qValueExtreme, suffix) => qextreme(ql, qh), Symbol(:qValueLow, suffix) => ql,
              Symbol(:qValueHigh, suffix) => qh)
    end
    if pValueMethod != "scale"
        z(M) = (total(mapslices(ranks, M; dims=1)) .- 0.5 .* weight) ./ sqrt.(spread ./ 12)
        low, high = _norm_upper.(-z(X)), _norm_upper.(-z(-X))
        report(:Rank, min.(low, high), low, high, (l, h) -> min.(l, h))
    end
    if pValueMethod != "rank"
        z = total(_r_scale(X)) ./ sqrt.(spread)
        extreme = 2 .* _norm_upper.(abs.(z))
        report(:Scale, extreme, _norm_upper.(-z), _norm_upper.(z), (_, _) -> qs(extreme))
    end
    (; out...)
end

# Correlations of genes with eigengenes in each set: genes x modules x sets.
function _set_kme(multiExpr, moduleLabels; multiEigengenes, useModules, corAndPvalueFnc, corOptions, corComponent, signed,
                  excludeGrey, greyLabel, multiWeights=nothing)
    dims = checkSets(multiExpr)
    dims.nGenes == length(moduleLabels) || throw(ArgumentError("There must be one module label per gene."))
    labels = collect(moduleLabels)
    if useModules !== nothing
        greyLabel in useModules && throw(ArgumentError(
            "The grey module cannot be in 'useModules'. Use excludeGrey=false to obtain results for it as well."))
        keep = in.(labels, Ref(useModules))
        any(keep) || throw(ArgumentError("Incorrectly specified 'useModules': no such modules."))
        labels[.!keep] .= greyLabel
    end
    MEs = something(multiEigengenes, Some(nothing)) === nothing ?
        multiSetMEs(multiExpr; universalColors=labels, excludeGrey=excludeGrey, grey=greyLabel, verbose=0) : multiEigengenes
    length(MEs) == dims.nSets || throw(ArgumentError("There must be eigengenes for each set."))
    tables = [_me_table(m) for m in MEs]
    names = tables[1][2]
    isempty(names) && throw(ArgumentError("There are no modules."))
    empty_() = fill(NaN, dims.nGenes, length(names), dims.nSets)
    kME, p, Z, nObs, haveZ = empty_(), empty_(), empty_(), empty_(), false
    W = _multi_weights(multiWeights, multiExpr)
    for (s, (E, _)) in enumerate(tables)
        X = multiExpr[s].data
        extra = W === nothing ? (;) : (weights_x=W[s],)
        r = corAndPvalueFnc(X, E; _cor_options(corOptions)..., extra..., alternative=signed ? "greater" : "two.sided")
        i = findfirst(f -> occursin(corComponent, string(f)), keys(r))
        i === nothing && throw(ArgumentError("'corAndPvalueFnc' did not return a component \"$corComponent\"."))
        hasproperty(r, :p) || hasproperty(r, :p_value) || throw(ArgumentError("'corAndPvalueFnc' did not return a p-value."))
        kME[:, :, s] = r[i]
        p[:, :, s] = hasproperty(r, :p) ? r.p : r.p_value
        hasproperty(r, :Z) && r.Z !== nothing && (Z[:, :, s] = r.Z; haveZ = true)
        nObs[:, :, s] = hasproperty(r, :nObs) && r.nObs !== nothing ? r.nObs : Float64.(.!isnan.(X))' * Float64.(.!isnan.(E))
    end
    (; labels, levels=[n[3:end] for n in names], kME, p, Z=haveZ ? Z : nothing, nObs)
end

# Weighted sums over sets, without missing entries: values and weights are genes x modules x sets.
_over_sets(f, dims) = [f(i, m) for i in 1:dims[1], m in 1:dims[2]]
_weighted_mean(K, w) = _over_sets((i, m) -> sum(filter(!isnan, K[i, m, :] .* w[i, m, :])) / sum(filter(!isnan, w[i, m, :])), size(K))
_meta_z(Z, w) = _over_sets((i, m) -> sum(filter(!isnan, Z[i, m, :] .* w[i, m, :])) / sqrt(sum(abs2, filter(!isnan, w[i, m, :]))), size(Z))
_set_weights(w, dims) = [Float64(w[s]) for _ in 1:dims[1], _ in 1:dims[2], s in 1:dims[3]]
_by_module(f, M) = reduce(hcat, [f(c) for c in eachcol(M)])

# rankPvalue for one module; `w` are its weights, averaged over genes.
_rank_columns(K, w, options) = (c = vec(_mean_narm.(eachcol(w))); rankPvalue(K; options..., columnweights=c ./ sum(c)))

# Collects named columns.
struct _Table
    names::Vector{String}
    columns::Vector{Vector{Float64}}
end
_Table() = _Table(String[], Vector{Float64}[])
_add!(t::_Table, name, column) = (push!(t.names, name); push!(t.columns, vec(collect(Float64, column))); t)
_values(t::_Table) = reduce(hcat, t.columns)

_gene_ids(multiExpr) = something(mtd_colnames(multiExpr), ["Variable.$i" for i in 1:checkSets(multiExpr).nGenes])

function _check_meta_weights(w, nSets)
    w === nothing || length(w) == nSets || throw(ArgumentError("Length of 'metaAnalysisWeights' must equal number of input sets."))
end

"""
    consensusKME(multiExpr, moduleLabels; multiEigengenes=nothing, consensusQuantile=0, signed=true,
        useModules=nothing, metaAnalysisWeights=nothing, corAndPvalueFnc=corAndPvalue, corOptions=(;),
        corComponent="cor", getQvalues=false, useRankPvalue=true,
        rankPvalueOptions=(calculateQvalue=getQvalues, pValueMethod="scale"), setNames=nothing,
        excludeGrey=true, greyLabel) -> (ID, names, data)

Module membership (correlation with the module eigengene) of every gene over several sets.
`data` has a row per gene and the columns `names`, called as in R. For each module `1`:

- `consensus.kME1`, the `consensusQuantile` quantile towards zero, 0 if signs disagree;
- `weightedAverage.<w>.kME1`, `meta.Z.<w>.kME1`, `meta.p.<w>.kME1` (and `meta.q`), for sets with
  equal weights, weights of root or full degrees of freedom, and `metaAnalysisWeights`;
- [`rankPvalue`](@ref) results such as `pValueLowScale.ME1.<w>`;
- `kME1.<set>`, `p.kME1.<set>`, (`q.kME1.<set>`,) `Z.kME1.<set>` for each set.

R fails with a single set, unless `useRankPvalue=false`, and garbles column names if there is a
single module.
"""
function consensusKME(multiExpr::MultiData, moduleLabels::AbstractVector; multiEigengenes=nothing, consensusQuantile::Real=0,
        signed::Bool=true, useModules=nothing, metaAnalysisWeights=nothing, corAndPvalueFnc=corAndPvalue, corOptions=(;),
        corComponent::AbstractString="cor", getQvalues::Bool=false, useRankPvalue::Bool=true,
        rankPvalueOptions=(calculateQvalue=getQvalues, pValueMethod="scale"), setNames=nothing, excludeGrey::Bool=true,
        greyLabel=_numeric_labels(moduleLabels) ? 0 : "grey")
    nSets_ = length(multiExpr)
    _check_meta_weights(metaAnalysisWeights, nSets_)
    0 <= consensusQuantile <= 1 || throw(ArgumentError("'consensusQuantile' must be between 0 and 1."))
    (; levels, kME, p, Z, nObs) = _set_kme(multiExpr, moduleLabels; multiEigengenes, useModules, corAndPvalueFnc, corOptions,
                                           corComponent, signed, excludeGrey, greyLabel)
    sets = something(setNames, multiExpr.names)
    weights = Pair{String,Array{Float64,3}}["equalWeights" => nObs .^ 0, "RootDoFWeights" => sqrt.(nObs), "DoFWeights" => nObs]
    metaAnalysisWeights === nothing || push!(weights, "userWeights" => _set_weights(metaAnalysisWeights, size(kME)))
    consensus = _over_sets(size(kME)) do i, m
        v = kME[i, m, :]
        mid = quantile_type7(v, 0.5)
        c = quantile_type7(v, mid > 0 ? consensusQuantile : 1 - consensusQuantile)
        c * mid < 0 ? 0.0 : c
    end
    average = [_weighted_mean(kME, w) for (_, w) in weights]
    metaZ = Z === nothing ? Matrix{Float64}[] : [_meta_z(Z, w) for (_, w) in weights]
    metaP = [signed ? _norm_upper.(z) : 2 .* _norm_upper.(abs.(z)) for z in metaZ]
    metaQ = getQvalues ? [_by_module(qvalue_restricted, x) for x in metaP] : Matrix{Float64}[]
    t = _Table()
    for (m, l) in enumerate(levels)
        _add!(t, "consensus.kME$l", consensus[:, m])
        for (kind, Ms) in ("weightedAverage" => average, "meta.Z" => metaZ, "meta.p" => metaP, "meta.q" => metaQ),
            (M, (w, _)) in zip(Ms, weights)
            _add!(t, "$kind.$w.kME$l", M[:, m])
        end
    end
    useRankPvalue && for (m, l) in enumerate(levels), (name, w) in weights
        r = _rank_columns(kME[:, m, :], w[:, m, :], rankPvalueOptions)
        foreach(f -> _add!(t, "$f.ME$l.$name", r[f]), keys(r))
    end
    for (m, l) in enumerate(levels), s in 1:nSets_
        _add!(t, "kME$l.$(sets[s])", kME[:, m, s])
        _add!(t, "p.kME$l.$(sets[s])", p[:, m, s])
        getQvalues && _add!(t, "q.kME$l.$(sets[s])", qvalue_restricted(p[:, m, s]))
        Z === nothing || _add!(t, "Z.kME$l.$(sets[s])", Z[:, m, s])
    end
    (ID=_gene_ids(multiExpr), names=t.names, data=_values(t))
end

"""
    hierarchicalConsensusKME(multiExpr, moduleLabels, consensusTree; multiWeights=nothing,
        multiEigengenes=nothing, signed=true, useModules=nothing, metaAnalysisWeights=nothing,
        corAndPvalueFnc=corAndPvalue, corOptions=(;), corComponent="cor", getFDR=false,
        useRankPvalue=true, rankPvalueOptions=(calculateQvalue=getFDR, pValueMethod="scale"),
        setNames=nothing, excludeGrey=true, greyLabel, reportWeightType=nothing, getOwnModuleZ=true,
        getBestModuleZ=true, getOwnConsensusKME=true, getBestConsensusKME=true, getAverageKME=false,
        getConsensusKME=true, getMetaColsFor1Set=false, getMetaP=false, getMetaFDR=getMetaP && getFDR,
        getSetKME=true, getSetZ=false, getSetP=false, getSetFDR=getSetP && getFDR, includeID=true,
        additionalGeneInfo=nothing, includeWeightTypeInColnames=true)
        -> (ID, additionalGeneInfo, _module, Z_kME_inOwnModule, maxZ_kME, moduleOfMaxZ_kME,
            consKME_inOwnModule, maxConsKME, moduleOfMaxConsKME, names, data)

Module membership over several sets as in [`consensusKME`](@ref), with a consensus defined by a
[`newConsensusTree`](@ref). Fields before `names` have one entry per gene, or are `nothing` if
not requested; `_module` is the gene's label. `data` holds the other columns, `names`.

`reportWeightType` selects one or more weightings of sets for averages, meta-analysis and rank
p-values: `"equal"`, `"rootDoF"` (the default), `"DoF"`, or `"user"` (the default if
`metaAnalysisWeights` are given). Own-module and best-module Z use the first of them.

R's function fails with its default `includeWeightTypeInColnames=true`. With `false`, its rank
p-values use equal weights whatever was requested; here they use the requested ones.
"""
function hierarchicalConsensusKME(multiExpr::MultiData, moduleLabels::AbstractVector, consensusTree::ConsensusTree;
        multiWeights=nothing, multiEigengenes=nothing, signed::Bool=true, useModules=nothing, metaAnalysisWeights=nothing,
        corAndPvalueFnc=corAndPvalue, corOptions=(;), corComponent::AbstractString="cor", getFDR::Bool=false,
        useRankPvalue::Bool=true, rankPvalueOptions=(calculateQvalue=getFDR, pValueMethod="scale"), setNames=nothing,
        excludeGrey::Bool=true, greyLabel=_numeric_labels(moduleLabels) ? 0 : "grey", reportWeightType=nothing,
        getOwnModuleZ::Bool=true, getBestModuleZ::Bool=true, getOwnConsensusKME::Bool=true, getBestConsensusKME::Bool=true,
        getAverageKME::Bool=false, getConsensusKME::Bool=true, getMetaColsFor1Set::Bool=false, getMetaP::Bool=false,
        getMetaFDR::Bool=getMetaP && getFDR, getSetKME::Bool=true, getSetZ::Bool=false, getSetP::Bool=false,
        getSetFDR::Bool=getSetP && getFDR, includeID::Bool=true, additionalGeneInfo=nothing,
        includeWeightTypeInColnames::Bool=true)
    nSets_ = length(multiExpr)
    _check_meta_weights(metaAnalysisWeights, nSets_)
    kinds = something(reportWeightType, metaAnalysisWeights === nothing ? "rootDoF" : "user")
    kinds = kinds isa AbstractString ? [kinds] : collect(String, kinds)
    (!isempty(kinds) && all(in(("equal", "rootDoF", "DoF", "user")), kinds)) ||
        throw(ArgumentError("'reportWeightType' must be among \"equal\", \"rootDoF\", \"DoF\" and \"user\"."))
    "user" in kinds && metaAnalysisWeights === nothing &&
        throw(ArgumentError("reportWeightType \"user\" needs 'metaAnalysisWeights'."))
    (; labels, levels, kME, p, Z, nObs) = _set_kme(multiExpr, moduleLabels; multiEigengenes, useModules, corAndPvalueFnc, corOptions,
        corComponent, signed, excludeGrey, greyLabel, multiWeights)
    metaCols = length(consensusTreeInputs(consensusTree)) > 1 || getMetaColsFor1Set
    sets = something(setNames, multiExpr.names)
    weights(kind, n) = kind == "equal" ? n .^ 0 : kind == "rootDoF" ? _root.(n) : kind == "DoF" ? n :
                       _set_weights(metaAnalysisWeights, size(kME))
    W = [weights(kind, nObs .- 2) for kind in kinds]
    consensus = simpleHierarchicalConsensusCalculation([n => kME[:, :, s] for (s, n) in enumerate(multiExpr.names)], consensusTree)
    metaZ = Z === nothing ? Matrix{Float64}[] : [_meta_z(Z, w) for w in W]
    metaP = [signed ? _norm_upper.(z) : 2 .* _norm_upper.(abs.(z)) for z in metaZ]

    column = indexin(_r_string.(labels), levels)
    own(M) = [c === nothing ? NaN : M[i, c] for (i, c) in enumerate(column)]
    function best(M)
        at = [all(isnan, r) ? 0 : _which_max(r) for r in eachrow(M)]
        [a == 0 ? NaN : M[i, a] for (i, a) in enumerate(at)], [a == 0 ? "" : levels[a] for a in at]
    end
    bestZ = getBestModuleZ && metaCols && Z !== nothing ? best(metaZ[1]) : (nothing, nothing)
    bestK = getBestConsensusKME ? best(consensus) : (nothing, nothing)

    t = _Table()
    if metaCols
        parts = Pair{String,Vector{Matrix{Float64}}}[]
        getAverageKME && push!(parts, "weightedAverage" => [_weighted_mean(kME, w) for w in W])
        push!(parts, "meta.Z" => metaZ)
        getMetaP && push!(parts, "meta.p" => metaP)
        getMetaFDR && push!(parts, "meta.FDR" => [_by_module(_p_adjust_fdr, x) for x in metaP])
        tag(kind) = includeWeightTypeInColnames || length(kinds) > 1 ? "$(kind)Weights." : ""
        for (m, l) in enumerate(levels)
            getConsensusKME && _add!(t, "consensus.kME$l", consensus[:, m])
            for (name, Ms) in parts, (kind, M) in zip(kinds, Ms)
                _add!(t, "$name.$(tag(kind))kME$l", M[:, m])
            end
        end
        useRankPvalue && for (m, l) in enumerate(levels), kind in kinds
            r = _rank_columns(kME[:, m, :], weights(kind, nObs)[:, m, :], rankPvalueOptions)
            foreach(f -> _add!(t, "$f.ME$l.$(kind)Weights", r[f]), keys(r))
        end
    end
    for (m, l) in enumerate(levels), s in 1:nSets_
        getSetKME && _add!(t, "kME$l.$(sets[s])", kME[:, m, s])
        getSetP && _add!(t, "p.kME$l.$(sets[s])", p[:, m, s])
        getSetFDR && _add!(t, "FDR.kME$l.$(sets[s])", _p_adjust_fdr(p[:, m, s]))
        getSetZ && Z !== nothing && _add!(t, "Z.kME$l.$(sets[s])", Z[:, m, s])
    end
    (ID=includeID ? _gene_ids(multiExpr) : nothing, additionalGeneInfo=additionalGeneInfo, _module=labels,
     Z_kME_inOwnModule=getOwnModuleZ && Z !== nothing ? own(metaZ[1]) : nothing, maxZ_kME=bestZ[1], moduleOfMaxZ_kME=bestZ[2],
     consKME_inOwnModule=getOwnConsensusKME ? own(consensus) : nothing, maxConsKME=bestK[1], moduleOfMaxConsKME=bestK[2],
     names=t.names, data=isempty(t.columns) ? zeros(length(labels), 0) : _values(t))
end

# ---------------------------------------------------------------------------- representatives

# Match variables to their groups. Returns the group of each column of the data, "" if none.
function _column_groups(mdx, group, colID)
    p = checkSets(mdx).nGenes
    length(group) == length(colID) || throw(ArgumentError("'group' and 'colID' must have the same length."))
    allunique(colID) || throw(ArgumentError("'colID' contains duplicate entries."))
    names = mtd_colnames(mdx)
    if names === nothing
        length(colID) == p || throw(ArgumentError("'mdx' has no column names, and 'colID' does not have one entry per column."))
        names = String.(colID)
    end
    groupOf = Dict(String(c) => String(g) for (c, g) in zip(colID, group) if !ismissing(g))
    [get(groupOf, n, "") for n in names], names
end

"""
    selectFewestConsensusMissing(mdx, colID, group; minProportionPresent=1, consensusQuantile=0)
        -> Vector{Bool}

For each column of the data, whether its proportion of present values (the `consensusQuantile`
quantile over sets) is at least `minProportionPresent` times the best in its group. `group`
gives the group of each column named in `colID`. Columns without a group are not kept.
"""
function selectFewestConsensusMissing(mdx::MultiData, colID::AbstractVector, group::AbstractVector; minProportionPresent::Real=1,
        consensusQuantile::Real=0)
    groups, _ = _column_groups(mdx, group, colID)
    present = simpleConsensusCalculation([[count(isfinite, c) / size(s.data, 1) for c in eachcol(s.data)] for s in mdx],
                                         newConsensusOptions(; consensusQuantile))
    best = Dict{String,Float64}()
    foreach((g, x) -> best[g] = max(get(best, g, 0.0), x), groups, present)
    [g != "" && x >= minProportionPresent * best[g] for (g, x) in zip(groups, present)]
end

"""
    consensusRepresentatives(mdx, group, colID; consensusQuantile=0, method="MaxMean",
        useGroupHubs=true, calibration="none", selectionStatisticFnc=nothing, connectivityPower=1,
        minProportionPresent=1, getRepresentativeData=true, statisticFncArguments=(;),
        adjacencyArguments=(;), verbose=0)
        -> (representatives, varSelected, representativeData)

One column for each group, the same in all sets. After
[`selectFewestConsensusMissing`](@ref), groups of three or more are represented by the column
of highest connectivity in the group (signed adjacency with `connectivityPower`), if
`useGroupHubs`; others by the highest selection statistic. In both cases the consensus over
sets decides, after quantile normalization with `calibration="full quantile"`.

`method` is `"MaxMean"`, `"MinMean"`, `"absMaxMean"`, `"absMinMean"`, `"maxVariance"`, or
`"function"` for `selectionStatisticFnc(X; statisticFncArguments...)`, one number per column.
Built-in methods take `statisticFncArguments=(robust=true,)` for medians instead of means.

`representatives` has the columns `group` and `selectedColID`, sorted by group, and
`varSelected` marks them in the data. R requires `robust` to be given, and returns column names
as `varSelected`.
"""
function consensusRepresentatives(mdx, group::AbstractVector, colID::AbstractVector; consensusQuantile::Real=0,
        method::AbstractString="MaxMean", useGroupHubs::Bool=true, calibration::AbstractString="none", selectionStatisticFnc=nothing,
        connectivityPower::Real=1, minProportionPresent::Real=1, getRepresentativeData::Bool=true, statisticFncArguments=(;),
        adjacencyArguments=(;), verbose::Integer=0, indent::Integer=0)
    mdx = fixDataStructure(mdx)
    calibration in ("none", "full quantile") || throw(ArgumentError("calibration must be \"none\" or \"full quantile\"."))
    connectivityPower > 0 || throw(ArgumentError("connectivityPower must be positive."))
    if method == "function"
        selectionStatisticFnc === nothing && throw(ArgumentError("method \"function\" needs 'selectionStatisticFnc'."))
        statistic = X -> vec(selectionStatisticFnc(X; statisticFncArguments...))
    else
        method in ("MaxMean", "MinMean", "absMaxMean", "absMinMean", "maxVariance") ||
            throw(ArgumentError("Unrecognized method \"$method\"."))
        robust = get(NamedTuple(statisticFncArguments), :robust, false)
        centre = robust ? (v -> quantile_type7(v, 0.5)) : _mean_narm
        spread(v) = (m = quantile_type7(v, 0.5); quantile_type7(abs.(v .- m), 0.5))
        f = method == "MaxMean" ? centre : method == "MinMean" ? (v -> -centre(v)) : method == "absMaxMean" ? (v -> centre(abs.(v))) :
            method == "absMinMean" ? (v -> -centre(abs.(v))) : robust ? spread : (v -> sqrt(_var_narm(v)))
        statistic = X -> [f(collect(c)) for c in eachcol(X)]
    end
    groups, names = _column_groups(mdx, group, colID)
    kept = findall(selectFewestConsensusMissing(mdx, colID, group; minProportionPresent, consensusQuantile))
    isempty(kept) && throw(ArgumentError("None of the variable names in 'mdx' are in 'colID'."))
    kept = kept[sortperm(names[kept])]                          # ties go to the first in this order
    groups = groups[kept]
    X = [Matrix{Float64}(s.data[:, kept]) for s in mdx]
    o = newConsensusOptions(; consensusQuantile, calibration)
    combined(values) = (all(v -> length(v) == length(values[1]), values) || throw(ArgumentError(
            "Calculation of selection statistics produced results of unequal lengths."));
        calibration == "none" || length(values) == 1 || _quantile_normalize!(values); simpleConsensusCalculation(values, o))
    members = Dict{String,Vector{Int}}()
    foreach((i, g) -> push!(get!(members, g, Int[]), i), eachindex(groups), groups)
    stat = combined([collect(Float64, statistic(x)) for x in X])
    length(stat) == length(kept) || throw(ArgumentError("The selection statistic must have one value per column."))
    large = [i for (i, g) in enumerate(groups) if length(members[g]) > 2]
    if useGroupHubs && !isempty(large)
        verbose > 0 && println("  "^indent, "..selecting representatives by connectivity..")
        hub = combined(map(X) do x
            k = zeros(length(kept))
            for m in values(members)
                length(m) > 2 && (k[m] = vec(sum(adjacency(x[:, m]; type="signed", power=connectivityPower, adjacencyArguments...); dims=1)))
            end
            k[large]
        end)
        stat[large] = hub
    end
    order = sort!(collect(keys(members)))
    chosen = [members[g][_which_max(stat[members[g]])] for g in order]
    out = MultiData([DataSet(x[:, chosen]; colnames=order, (haskey(s.attrs, :rownames) ? (rownames=s.attrs[:rownames],) : (;))...)
                     for (x, s) in zip(X, mdx)], mdx.names)
    selected = fill(false, length(names))
    selected[kept[chosen]] .= true
    (representatives=(group=order, selectedColID=names[kept[chosen]]), varSelected=selected,
     representativeData=getRepresentativeData ? out : nothing)
end
