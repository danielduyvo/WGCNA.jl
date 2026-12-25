# Eigengenes over several sets and merging of similar modules (R/Functions.R,
# R/moduleMergeUsingKME.R, R/Functions-multiData.R).

# Eigengenes as (matrix, column names), whatever form they come in.
_me_table(m::ModuleEigengenes, names=nothing) = (m.eigengenes, moduleColor_getMEprefix() .* m.levels)
function _me_table(s::DataSet, names=nothing)
    nm = something(names, get(s.attrs, :colnames, nothing), Some(nothing))
    nm === nothing && throw(ArgumentError("the eigengenes need column names."))
    (_colmat(s.data), String.(nm))
end
_me_table(M::AbstractMatrix{<:Real}, names=nothing) = _me_table(DataSet(M), names)

_empty_MEs(nPC) = ModuleEigengenes(zeros(0, 0), zeros(0, 0), zeros(nPC, 0), nPC, Bool[], nothing, true, true,
                                   Bool[], Bool[], Bool[], true, String[])

"""
    multiSetMEs(exprData, colors=nothing; universalColors=nothing, useSets=nothing, useGenes=nothing,
                impute=true, nPC=1, align="along average", excludeGrey=false, grey, subHubs=true,
                trapErrors=false, returnValidOnly=trapErrors, softPower=6)
        -> Vector{ModuleEigengenes}

[`moduleEigengenes`](@ref) of each set of a [`MultiData`](@ref). `universalColors` is one
label per gene for all sets; otherwise `colors` has a column of labels per set. With
universal labels, a module that fails in one set (under `trapErrors`) is invalid in all.

Sets outside `useSets` yield an empty result; in R any use of `useSets` that omits a set is
an error. `useGenes` restricts the genes, given as indices or a mask.
"""
function multiSetMEs(exprData::MultiData, colors=nothing; universalColors=nothing, useSets=nothing, useGenes=nothing,
                     impute::Bool=true, nPC::Integer=1, align::AbstractString="along average", excludeGrey::Bool=false,
                     grey=nothing, subHubs::Bool=true, trapErrors::Bool=false, returnValidOnly::Bool=trapErrors,
                     softPower::Real=6, verbose::Integer=1, indent::Integer=0, _caches=nothing)
    dims = checkSets(exprData; useSets=useSets)
    universal = universalColors !== nothing
    universal || colors !== nothing || throw(ArgumentError("give either 'colors' or 'universalColors'."))
    labels = universal ? universalColors : colors
    size(labels, 1) == dims.nGenes || throw(ArgumentError("the colors must have one entry per gene."))
    universal || size(labels, 2) == dims.nSets || throw(ArgumentError("'colors' must have one column per set."))
    grey = something(grey, _numeric_labels(labels) ? 0 : "grey")
    genes = useGenes === nothing ? collect(1:dims.nGenes) : _nonneg_indices(useGenes, dims.nGenes, "useGenes")
    verbose > 0 && println("  "^indent, "multiSetMEs: Calculating module MEs.")

    MEs = [_empty_MEs(max(nPC, 1)) for _ in 1:dims.nSets]
    validColors = universal ? collect(universalColors) : nothing
    valid = nothing
    use = useSets === nothing ? (1:dims.nSets) : useSets
    for set in use
        verbose > 0 && println("  "^indent, "  Working on set ", set, "...")
        setColors = universal ? labels[genes] : labels[genes, set]
        X = exprData[set].data
        m = moduleEigengenes(useGenes === nothing ? X : X[:, genes], setColors; impute=impute, nPC=Int(nPC),
                align=align, excludeGrey=excludeGrey, grey=grey, trapErrors=trapErrors, subHubs=subHubs,
                returnValidOnly=false, softPower=softPower, _cache=_caches === nothing ? nothing : _caches[set])
        MEs[set] = m
        if universal && !m.allOK
            valid = valid === nothing ? m.validMEs : valid .& m.validMEs
            changed = m.validColors .!= setColors
            validColors[genes[changed]] = m.validColors[changed]
        end
    end
    for set in use
        m = MEs[set]
        ok = something(valid, m.validMEs)
        keep = returnValidOnly ? findall(ok) : collect(eachindex(m.levels))
        MEs[set] = ModuleEigengenes(m.eigengenes[:, keep], m.averageExpr[:, keep], m.varExplained[:, keep], m.nPC,
            ok[keep], universal ? validColors : m.validColors, all(ok), all(m.isPC[keep]), m.isPC[keep], m.isHub[keep],
            m.validAEs[keep], all(m.validAEs[keep]), m.levels[keep])
    end
    MEs
end

"""
    dynamicMergeCut(n; mergeCor=0.9, Zquantile=2.35) -> Float64

Merging threshold for `n` samples: one minus the lower confidence bound of a correlation of
`mergeCor`. With fewer than 4 samples, 0.35.
"""
function dynamicMergeCut(n::Real; mergeCor::Real=0.9, Zquantile::Real=2.35)
    0 <= mergeCor <= 1 || throw(ArgumentError("'mergeCor' must be between 0 and 1."))
    if mergeCor == 1
        @warn "dynamicMergeCut: given mergeCor=1 will be set to .999."
        mergeCor = 0.999
    end
    if n < 4
        @warn "dynamicMergeCut: too few observations for the dynamic assignment of the merge threshold; using 0.35."
        return 0.35
    end
    E = exp(2 * (0.5 * log((1 + mergeCor) / (1 - mergeCor)) - Zquantile / sqrt(n - 3)))
    min(1.0, 1 - (E - 1) / (E + 1))
end

"""
    mergeCloseModules(exprData, colors; MEs=nothing, useSets=nothing, impute=true,
        checkDataFormat=true, unassdColor, corFnc="cor", corOptions=(;), useAbs=false,
        equalizeQuantiles=false, quantileSummary="mean", consensusQuantile=0, cutHeight=0.2,
        iterate=true, relabel=false, colorSeq=nothing, getNewMEs=true, getNewUnassdME=true,
        trapErrors=false, verbose=1)
        -> (colors, dendro, oldDendro, cutHeight, oldMEs, newMEs, allOK)

Merge modules whose eigengenes are closer than `cutHeight`. Eigengenes are clustered by
their dissimilarity `1 - cor` (with several sets, the `1 - consensusQuantile` quantile over
sets), branches below the cut are merged, and this repeats until nothing changes unless
`iterate=false`. The first module on a branch gives the merged module its label.

`exprData` is a matrix or a [`MultiData`](@ref); eigengenes come back as one
[`ModuleEigengenes`](@ref) or a vector of them, and `MEs` takes the same form. They are
recomputed if their number differs from the number of labels, counting `unassdColor`.
`relabel` renames modules by decreasing size, from `colorSeq` if given.

With `trapErrors`, a failure returns the input colors and `allOK=false`. `equalizeQuantiles`
and a partial `useSets` always fail in R; here they work as documented. If fewer than two
modules remain, both dendrograms are `nothing`, as in R. Genes whose label is missing stay out of all modules.
"""
function mergeCloseModules(exprData, colors::AbstractVector; MEs=nothing, useSets=nothing, impute::Bool=true,
        checkDataFormat::Bool=true, unassdColor=_numeric_labels(colors) ? 0 : "grey", corFnc="cor", corOptions=(;),
        useAbs::Bool=false, equalizeQuantiles::Bool=false, quantileSummary::AbstractString="mean",
        consensusQuantile::Real=0, cutHeight::Real=0.2, iterate::Bool=true, relabel::Bool=false, colorSeq=nothing,
        getNewMEs::Bool=true, getNewUnassdME::Bool=true, trapErrors::Bool=false, verbose::Integer=1, indent::Integer=0)
    single = !(exprData isa MultiData)
    single && !checkDataFormat && throw(ArgumentError("Given exprData appear to be misformatted."))
    X = single ? fixDataStructure(exprData) : exprData
    dims = checkSets(X; useSets=useSets)
    dims.nGenes == length(colors) || throw(ArgumentError(
        "Number of genes in exprData is different from the length of original colors. They must equal."))
    0 <= cutHeight <= 1 + useAbs || throw(ArgumentError("cutHeight must be between 0 and $(1 + useAbs)."))
    quantileSummary in ("mean", "median") || throw(ArgumentError("quantileSummary must be \"mean\" or \"median\"."))
    use = useSets === nothing ? collect(1:dims.nSets) : collect(Int, useSets)
    given = MEs isa ModuleEigengenes ? [MEs] : MEs
    if given !== nothing
        length(given) == dims.nSets || throw(ArgumentError("numbers of sets in exprData and MEs differ."))
        all(s -> size(given[s].eigengenes, 1) == dims.nSamples[s], use) ||
            throw(ArgumentError("Number of samples in MEs is incompatible with exprData."))
    end
    verbose > 0 && println("  "^indent, "mergeCloseModules: Merging modules whose distance is less than ", cutHeight)
    try
        caches = [Dict{Vector{Int},NamedTuple}() for _ in 1:length(X)]
        greyName = moduleColor_getMEprefix() * _r_string(unassdColor)
        eigengenes(cols, excludeGrey, final) = consensusOrderMEs(
            multiSetMEs(X; universalColors=cols, useSets=use, impute=impute, excludeGrey=excludeGrey, grey=unassdColor,
                        verbose=verbose - 1, indent=indent + 1, _caches=caches);
            useAbs=useAbs, useSets=use, greyLast=final, greyName=greyName)
        dissimilarity(m) = _consensusMEDissimilarity(m; useSets=use, greyName, corFnc, corOptions, useAbs, equalizeQuantiles,
                                                     quantileSummary, consensusQuantile)
        r = _merge_close(collect(colors), given, use[1], unassdColor, eigengenes, dissimilarity; cutHeight, iterate, relabel,
                         colorSeq, getNewMEs, getNewUnassdME, verbose, indent)
        pick(m) = m === nothing || !single ? m : m[1]
        return (colors=r.colors, dendro=r.dendro, oldDendro=r.oldDendro, cutHeight=cutHeight, oldMEs=pick(r.oldMEs),
                newMEs=pick(r.newMEs), allOK=true)
    catch e
        (trapErrors && !(e isa InterruptException)) || rethrow()
        @warn "mergeCloseModules: merging of modules failed; returning unmerged modules and no eigengenes." exception = e
        return (colors=collect(colors), dendro=nothing, oldDendro=nothing, cutHeight=cutHeight, oldMEs=nothing,
                newMEs=nothing, allOK=false)
    end
end

# The merging itself. `eigengenes(colors, excludeGrey, final)` calculates one ModuleEigengenes
# per set, of which `ref` gives the order, and `dissimilarity(MEs)` compares all but grey ones.
function _merge_close(colors, MEs, ref, grey, eigengenes, dissimilarity; cutHeight, iterate, relabel, colorSeq, getNewMEs,
                      getNewUnassdME, verbose, indent)
    original = copy(colors)
    prefix = moduleColor_getMEprefix()
    greyName = prefix * _r_string(grey)
    function tree(m)
        D = dissimilarity(m)
        names = [prefix * l for l in m[ref].levels if prefix * l != greyName]
        length(D) > 1 ? (hclust(D; method="average", labels=names), names) : (nothing, names)
    end

    oldMEs = oldTree = Tree = nothing
    merged = colors
    nOld = nNew = 1
    first_ = true
    while true
        if MEs === nothing || length(_label_levels(colors)) != length(MEs[ref].levels)
            MEs = eigengenes(colors, true, false)
        end
        first_ && (oldMEs = MEs)
        merged = copy(colors)
        if count(l -> l != _r_string(grey), _label_levels(colors)) < 2
            verbose > 0 && println("  "^indent, "mergeCloseModules: less than two proper modules; nothing to merge.")
            oldTree = Tree = nothing
            nOld = nNew = 1
            break
        end
        Tree, leaves = tree(MEs)
        first_ && (oldTree = Tree)
        first_ = false
        value = Dict(prefix * _r_string(c) => c for c in unique(colors) if !isnan_or_missing(c))
        keep = Dict{Int,Any}()                          # branch => label of its first module
        target = Dict{eltype(colors),eltype(colors)}()
        for (leaf, branch) in zip(leaves, cutree(Tree; h=cutHeight))
            target[value[leaf]] = get!(keep, branch, value[leaf])
        end
        merged = [get(target, c, c) for c in colors]
        nOld, nNew = length(unique(colors)), length(unique(merged))
        nNew < nOld && iterate || break
        colors, MEs = merged, nothing
    end

    new = merged
    if relabel
        levels = sort(unique(filter(!isnan_or_missing, merged)))
        bySize = levels[sortperm([-count(isequal(l), merged) for l in levels])]
        bySize = [l for l in bySize if l != grey]
        seq = something(colorSeq, _numeric_labels(original) ? (1:length(unique(original))) :
                                  labels2colors(collect(1:length(levels))))
        length(seq) >= length(bySize) || throw(ArgumentError("colorSeq is shorter than the number of modules."))
        rename = Dict(zip(bySize, seq))
        new = [convert(eltype(original), get(rename, c, c)) for c in merged]
    end
    newMEs = nothing
    if getNewMEs
        if nNew < nOld || relabel || getNewUnassdME
            newMEs = eigengenes(new, !getNewUnassdME, true)
            Tree = tree(newMEs)[1]
        else
            newMEs = MEs
        end
    end
    (colors=new, dendro=Tree, oldDendro=oldTree, oldMEs=oldMEs, newMEs=newMEs)
end

# The k-th largest non-missing value, NaN when there are fewer.
function _kth_largest(v, k)
    w = _nn(v)
    k = _r_index(k)
    1 <= k <= length(w) ? partialsort!(w, k; rev=true) : NaN
end

"""
    moduleMergeUsingKME(datExpr, colorh; ME=nothing, MEnames=nothing, threshPercent=50,
        mergePercent=25, reassignModules=true, convertGrey=true, omitColors="grey",
        reassignScale=1, threshNumber=nothing) -> (moduleColors, mergeLog)

Reassign genes to the module of highest kME, then merge modules that share many of their top
genes, until the number of modules is stable. A module's cutoff is the kME of its top
`threshPercent` percent of genes (at least 10 genes), or of its `threshNumber`-th. It merges
into the module holding the largest share of the genes above that cutoff, if the share
exceeds `mergePercent` percent. `mergeLog` has a row (old, new) per merge, or is `nothing`.

`omitColors` become `"grey"`. As in R, modules smaller than the cutoff rank get no
reassigned genes, and a merge needs genes of at least two *other* modules above the cutoff.
Also as in R, giving `threshNumber` turns merging off, leaving only reassignment; that is
an upstream bug, and a warning says so. R fails when only one module is given.
"""
function moduleMergeUsingKME(datExpr::AbstractMatrix{<:Real}, colorh::AbstractVector; ME=nothing, MEnames=nothing,
        threshPercent::Real=50, mergePercent::Real=25, reassignModules::Bool=true, convertGrey::Bool=true,
        omitColors="grey", reassignScale::Real=1, threshNumber::Union{Nothing,Real}=nothing, verbose::Integer=0)
    datExpr = _float(datExpr)
    colorOut = _r_string.(colorh)
    length(colorOut) == size(datExpr, 2) || throw(ArgumentError("color vector must match the columns of datExpr."))
    E, names = _me_table(ME === nothing ? moduleEigengenes(datExpr, colorOut; excludeGrey=true) : ME, MEnames)
    size(E, 1) == size(datExpr, 1) || throw(ArgumentError("ME rows must match the rows (samples) of datExpr."))
    modules = _strip_module_prefix(names)
    issubset(modules, colorOut) || throw(ArgumentError("ME cannot include colors with no genes assigned."))
    omit = omitColors isa AbstractString ? [omitColors] : _r_string.(omitColors)
    o = [i for i in sortperm(modules) if !(modules[i] in omit)]
    isempty(o) && throw(ArgumentError("there are no modules outside omitColors."))
    threshNumber === nothing ||
        @warn "moduleMergeUsingKME: as in WGCNA 1.74, no modules are merged when threshNumber is given; use threshPercent."
    modules, D = modules[o], _cor(datExpr, E[:, o])
    colorOut[in(omit).(colorOut)] .= "grey"
    log = Vector{String}[]

    # Modules in the coloring, and how many genes define the cutoff of each.
    function cutoffs()
        lv = sort(unique(c for c in colorOut if c != "grey"))
        lv, [max(threshNumber === nothing ? round(count(==(l), colorOut) * threshPercent / 100) : threshNumber, 10) for l in lv]
    end
    while true
        verbose > 0 && println("moduleMergeUsingKME: there are ", length(modules), " modules.")
        best = [(k = _which_max(view(D, g, :)); k == 0 ? "" : modules[k]) for g in axes(D, 1)]
        _, cut = cutoffs()
        for (i, m) in enumerate(modules)
            i <= length(cut) || continue            # matched by position, as in R
            value = _kth_largest(D[colorOut .== m, i], cut[i]) * reassignScale
            for g in eachindex(colorOut)
                D[g, i] > value && best[g] == m && (colorOut[g] == "grey" ? convertGrey : reassignModules) &&
                    (colorOut[g] = m)
            end
        end
        for (i, m) in enumerate(modules)
            lv, cut = cutoffs()
            j = threshNumber === nothing ? findfirst(==(m), lv) : nothing
            j === nothing && continue
            inModule = colorOut .== m
            value = _kth_largest(D[inModule, i], min(count(inModule), cut[j]))
            isnan(value) && continue
            total, shared = 0, Dict{String,Int}()
            for g in eachindex(colorOut)
                if isnan(D[g, i])
                    total += 1                      # R keeps these as NA in the denominator
                elseif D[g, i] >= value && colorOut[g] != "grey"
                    total += 1
                    shared[colorOut[g]] = get(shared, colorOut[g], 0) + 1
                end
            end
            others = sort([k for k in keys(shared) if k != m])
            length(others) > 1 || continue
            share = [100 * shared[k] / total for k in others]
            maximum(share) > mergePercent || continue
            into = others[argmax(share)]
            colorOut[inModule] .= into
            push!(log, [m, into])
            verbose > 0 && println("  ", m, " has been merged into ", into)
        end
        left = sort(unique(c for c in colorOut if c != "grey"))
        length(left) == length(modules) && break
        modules = left
        e = moduleEigengenes(datExpr, colorOut; excludeGrey=true)
        D = _cor(datExpr, e.eigengenes)
    end
    (moduleColors=colorOut, mergeLog=isempty(log) ? nothing : permutedims(reduce(hcat, log)))
end

"""
    propVarExplained(datExpr, colors, MEs; MEnames=nothing, corFnc="cor", corOptions=(;))
        -> (PVE, modules)

Proportion of the variance of each module's genes explained by its eigengene: the mean
squared correlation. `MEs` is a [`ModuleEigengenes`](@ref), or a matrix with column names
`MEnames` ("ME" plus the label), with one column per distinct color.
"""
function propVarExplained(datExpr::AbstractMatrix{<:Real}, colors::AbstractVector, MEs; MEnames=nothing,
                          corFnc="cor", corOptions=(;))
    datExpr = _float(datExpr)
    E, names = _me_table(MEs, MEnames)
    mods = _label_levels(colors)
    length(mods) == size(E, 2) || throw(ArgumentError("number of distinct colors differs from the number of eigengenes."))
    size(datExpr, 2) == length(colors) || throw(ArgumentError("datExpr must have one column per entry of colors."))
    size(datExpr, 1) == size(E, 1) || throw(ArgumentError("numbers of samples in datExpr and MEs differ."))
    col = indexin(mods, [chop(n; head=2, tail=0) for n in names])
    any(isnothing, col) && throw(ArgumentError("not all given colors could be matched to names of module eigengenes."))
    f, labels = _assoc_function(corFnc, corOptions), _r_string.(colors)
    (PVE=[mean(abs2, f(datExpr[:, labels .== m], E[:, [c]])) for (m, c) in zip(mods, col)], modules=mods)
end

"""
    addTraitToMEs(multiME, multiTraits) -> MultiData

Append each set's traits (samples x traits) to its eigengenes. `multiME` is the result of
[`multiSetMEs`](@ref) or a [`MultiData`](@ref) with column names. Traits without column names
are called `trait1`, `trait2`, ...
"""
function addTraitToMEs(multiME, multiTraits::MultiData)
    dims = checkSets(multiTraits)
    length(multiME) == dims.nSets || throw(ArgumentError("Numbers of sets in multiME and multiTraits must be the same."))
    MultiData([begin
        E, names = _me_table(m)
        DataSet(hcat(E, _colmat(t.data)); colnames=vcat(names, get(t.attrs, :colnames, ["trait$i" for i in 1:dims.nGenes])))
    end for (m, t) in zip(multiME, multiTraits)], multiTraits.names)
end

# qvalue.restricted: q-values of the finite p-values; NaN throughout when they cannot be computed.
function _qvalue_restricted(p)
    q = fill(NaN, length(p))
    fin = isfinite.(p)
    try
        q[fin] = qvalue(p[fin]).qvalues
    catch e
        e isa Union{ArgumentError,DomainError,SingularException} || rethrow()
    end
    q
end

"""
    multiData_eigengeneSignificance(multiData, multiTrait, moduleLabels; multiEigengenes=nothing,
        useModules=nothing, corAndPvalueFnc=corAndPvalue, corOptions=(;), corComponent="cor",
        getQvalues=false, setNames=nothing, excludeGrey=true, greyLabel)
        -> (eigengeneSignificance, p_value, q_value, Z, nObservations, modules, setNames)

Association of module eigengenes with one trait per set, as modules x sets matrices.
`corAndPvalueFnc` returns `p` (or `p_value`), a component whose name contains
`corComponent`, and optionally `Z` and `nObs`. `q_value` and `Z` are `nothing` when not available.
"""
function multiData_eigengeneSignificance(multiData::MultiData, multiTrait::MultiData, moduleLabels::AbstractVector;
        multiEigengenes=nothing, useModules=nothing, corAndPvalueFnc=corAndPvalue, corOptions=(;),
        corComponent::AbstractString="cor", getQvalues::Bool=false, setNames=nothing, excludeGrey::Bool=true,
        greyLabel=_numeric_labels(moduleLabels) ? 0 : "grey")
    n = checkSets(multiData).nSets
    length(multiTrait) == n || throw(ArgumentError("multiTrait must have one set per set of multiData."))
    MEs = multiEigengenes !== nothing ? multiEigengenes :
        multiSetMEs(multiData; universalColors=moduleLabels, verbose=0, excludeGrey=excludeGrey, grey=greyLabel)
    tables = [_me_table(m) for m in MEs]
    length(tables) == n && all(k -> size(tables[k][1], 1) == size(multiData[k].data, 1), 1:n) ||
        throw(ArgumentError("Numbers of samples in multiData and multiEigengenes must agree."))
    names = tables[1][2]
    if useModules !== nothing
        have, want = [chop(x; head=2, tail=0) for x in names], _r_string.(useModules)
        issubset(want, have) || throw(ArgumentError("Some entries in 'useModules' do not exist in the module labels or eigengenes."))
        keep = findall(in(want), have)
        isempty(keep) && throw(ArgumentError("'useModules' is empty."))
        tables, names = [(t[1][:, keep], names[keep]) for t in tables], names[keep]
    end
    S, P, Z, N = ntuple(_ -> fill(NaN, length(names), n), 4)
    haveZ = false
    for k in 1:n
        E, y = tables[k][1], _colmat(multiTrait[k].data)
        size(y, 2) == 1 || throw(ArgumentError("multiTrait must hold a single trait in each set."))
        r = corAndPvalueFnc(E, y; _cor_options(corOptions)...)
        c = findfirst(s -> occursin(corComponent, String(s)), keys(r))
        c === nothing && throw(ArgumentError("corAndPvalueFnc did not return a component named like \"$corComponent\"."))
        p = haskey(r, :p) ? r.p : haskey(r, :p_value) ? r.p_value :
            throw(ArgumentError("corAndPvalueFnc did not return a p-value."))
        S[:, k], P[:, k] = vec(r[c]), vec(p)
        haskey(r, :Z) && (haveZ = true; Z[:, k] = vec(r.Z))
        N[:, k] = haskey(r, :nObs) ? vec(r.nObs) : vec((.!isnan.(E))' * .!isnan.(y))
    end
    q = getQvalues ? reduce(hcat, [_qvalue_restricted(P[:, k]) for k in 1:n]) : nothing
    (eigengeneSignificance=S, p_value=P, q_value=q, Z=haveZ ? Z : nothing, nObservations=N, modules=names,
     setNames=something(setNames, multiData.names))
end

"""
    hubGeneSignificance(datKME, GS) -> Vector

Slope through the origin of gene significance `GS` on each column of kME, scaled to a
largest absolute value of 1 (Horvath and Dong 2008).
"""
function hubGeneSignificance(datKME::AbstractVecOrMat{<:Real}, GS::AbstractVector{<:Real})
    K = _colmat(datKME)
    length(GS) == size(K, 1) || throw(ArgumentError("Numbers of genes in 'datKME' and 'GS' are not compatible."))
    map(eachcol(K)) do k
        k = k ./ maximum(abs, _nn(k); init=0.0)         # all NaN, hence 0 below, for an empty column
        den = sum(abs2, _nn(k); init=0.0)
        sum(_nn(GS .* k); init=0.0) / (den == 0 ? 1 : den)
    end
end

"""
    alignExpr(datExpr, y=datExpr[:, 1]) -> Matrix

Standardized columns of `datExpr`, flipped where needed to correlate positively with `y`.
"""
function alignExpr(datExpr::AbstractMatrix{<:Real}, y::Union{Nothing,AbstractVector{<:Real}}=nothing)
    X = _colmat(datExpr)
    ref = y === nothing ? X[:, 1] : Float64.(y)
    length(ref) == size(X, 1) || throw(ArgumentError("Incompatible number of samples in 'datExpr' and 'y'."))
    _r_scale(X .* sign.(_cor(_colmat(ref), X)))
end
