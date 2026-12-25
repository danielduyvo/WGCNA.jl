# Block-by-block network construction and module detection (R/blockwiseModulesC.R).
#
# blockwiseModules, recutBlockwiseTrees and their consensus counterparts (consensusmodules.jl)
# differ in where a block's tree and dissimilarity come from; all run _detect_modules.

# R's .orderLabelsBySize: hand out the same labels again by decreasing cluster size.
function _order_labels_by_size(labels)
    levels = sort(unique(labels))
    r = _rank_first([-count(==(l), labels) for l in levels])
    [levels[r[searchsortedfirst(levels, l)]] for l in labels]
end

_check_cor_type(t) = t in ("pearson", "bicor") ? t :
    throw(ArgumentError("Invalid corType=\"$t\"; expected \"pearson\" or \"bicor\"."))
_check_blocks(blocks, p) = blocks === nothing || length(blocks) == p ||
    throw(ArgumentError("Length of 'blocks' must equal the number of genes."))

# R carries on after any error in a block. Only errors that data or options can cause are
# treated so here, or a programming error would pass for "no modules found".
_is_data_error(e) = e isa Union{ArgumentError,DomainError,SingularException,LinearAlgebra.LAPACKException}

_expand_samples(M::Nothing, good) = nothing
# Eigengenes on all samples, NaN for those that were left out.
function _expand_samples(M::ModuleEigengenes, good)
    all(good) && return M
    full(E) = (F = fill(NaN, length(good), size(E, 2)); F[good, :] = E; F)
    ModuleEigengenes((f in (:eigengenes, :averageExpr) ? full(getfield(M, f)) : getfield(M, f)
                      for f in fieldnames(ModuleEigengenes))...)
end

# External split criteria for cutreeDynamic: functions (data of each set, block, b1, b2) and thresholds.
function _split_criteria(; useBranchEigennodeDissim, minBranchEigennodeDissim, stabilityLabels, stabilityCriterion,
                         minStabilityDissim, useBranchSplit, minBranchSplit, corFnc, corOptions, signed)
    criteria = Tuple{Function,Float64}[]
    if useBranchEigennodeDissim
        f = _assoc_function(corFnc, corOptions)
        function eigen(xs, _, b1, b2)
            c = f(_colmat(alignedFirstPC(xs[1][:, b1])), _colmat(alignedFirstPC(xs[1][:, b2])))[1]
            1 - (signed ? c : abs(c))
        end
        push!(criteria, (eigen, minBranchEigennodeDissim))
    end
    if stabilityLabels !== nothing
        minStabilityDissim === nothing && throw(ArgumentError("'minStabilityDissim' must be given with 'stabilityLabels'."))
        stability = stabilityCriterion == "Individual fraction" ? branchSplitFromStabilityLabels_individualFraction :
                    stabilityCriterion == "Common fraction" ? branchSplitFromStabilityLabels :
                    throw(ArgumentError("stabilityCriterion must be \"Individual fraction\" or \"Common fraction\"."))
        push!(criteria, ((_, genes, b1, b2) -> stability(genes[b1], genes[b2], stabilityLabels), minStabilityDissim))
    end
    if useBranchSplit
        minBranchSplit === nothing && throw(ArgumentError("'minBranchSplit' must be given with 'useBranchSplit'."))
        push!(criteria, ((xs, _, b1, b2) -> branchSplit(xs[1], b1, b2; discardProp=0.08, minCentralProp=0.75, nConsideredPCs=3,
                                                       signed=signed, getDetails=false), minBranchSplit))
    end
    criteria
end

function _split_arguments(criteria, scaled, block, genes)
    isempty(criteria) && return (;)
    xs = [X[:, block] for X in scaled()]
    (externalBranchSplitFnc=[(; branch1, branch2, _...) -> f(xs, genes, branch1, branch2) for (f, _) in criteria],
     minExternalSplit=last.(criteria), externalSplitOptions=[(;) for _ in criteria],
     externalSplitFncNeedsDistance=falses(length(criteria)), assumeSimpleExternalSpecification=false)
end

# Options of _detect_modules, with fixed types so that it is compiled only once.
Base.@kwdef struct _ModuleOptions
    cut::Dict{Symbol,Any}
    networkType::String
    detectCutHeight::Float64
    minModuleSize::Union{Nothing,Float64}
    minCoreKME::Float64
    minCoreKMESize::Union{Nothing,Float64}
    minKMEtoStay::Float64
    reassignThreshold::Float64
    mergeCutHeight::Float64
    impute::Bool
    trapErrors::Bool
    numericLabels::Bool
    verbose::Int
    indent::Int
end

# Standardized data of each set with missing values imputed, calculated when first needed.
function _scaled_sets(Xs)
    done = nothing
    () -> done === nothing ? (done = map(Xs) do X
        S = _r_scale(X)
        any(isnan, S) ? Matrix(impute_knn(S')') : S
    end) : done
end

# Detect modules in each block, clean them up, reassign genes and merge close modules.
# `Xs` holds good samples and genes of each set; `network(b, block)` returns the block's tree
# and dissimilarity; `kme(s, genes, E)` gives correlations with eigengenes in set `s`, whose
# `trimQuantile` over sets decides on trimming. `reassign!(labels, index, MEs)` moves genes.
# `merge_(labels)` returns merged labels and eigengenes. Eigengenes come back as one per set.
function _detect_modules(Xs, gBlocks, goodSamples, goodGenes, network; o, criteria, kme, reassign!, merge_, trimQuantile=0.0)
    say(level, args...) = o.verbose > level && println("  "^o.indent, args...)
    eigengenes(cols, labels) = [moduleEigengenes(X[:, cols], labels; impute=o.impute) for X in Xs]
    p = size(Xs[1], 2)
    minModuleSize = something(o.minModuleSize, min(20, p / 2))
    minCoreKMESize = something(o.minCoreKMESize, minModuleSize / 3)
    geneIndex = findall(goodGenes)
    scaled = _scaled_sets(Xs)

    blockLevels = sort(unique(gBlocks))
    trees = Vector{Union{Nothing,HclustResult}}(nothing, length(blockLevels))
    cuts = Vector{Union{Nothing,Vector{Int}}}(nothing, length(blockLevels))
    labels = zeros(Int, p)
    MEs = [Matrix{Float64}[] for _ in Xs]
    index = Int[]                       # label of each column of MEs
    maxUsed = 0
    for (b, level) in enumerate(blockLevels)
        say(1, "..Working on block ", b, ".")
        block = findall(==(level), gBlocks)
        if length(block) < 2            # R stops here: one gene cannot be clustered
            cuts[b] = zeros(Int, length(block))
            continue
        end
        tree, D = network(b, block)
        trees[b] = tree
        say(2, "....detecting modules..")
        cut = try
            Int.(cutreeDynamic(tree; method="hybrid", distM=D, cutHeight=o.detectCutHeight, minClusterSize=minModuleSize,
                               o.cut..., _split_arguments(criteria, scaled, block, geneIndex[block])...))
        catch e
            _is_data_error(e) || rethrow()
            @warn "Tree cutting failed in block $b; its genes stay unassigned." exception = e
            nothing
        end
        D = nothing
        cuts[b] = cut === nothing ? nothing : copy(cut)
        if cut === nothing || !any(>(0), cut)
            say(1, "No modules detected in block ", b)
            continue
        end
        cut[cut .> 0] .+= maxUsed
        maxUsed = maximum(cut)

        inModule = cut .!= 0
        M = try
            eigengenes(block[inModule], cut[inModule])
        catch e
            (o.trapErrors && _is_data_error(e)) || rethrow()
            @warn "Eigengene calculation failed in block $b; its genes stay unassigned." exception = e
            continue
        end
        found = parse.(Int, M[1].levels)
        keep = trues(length(found))
        for (m, l) in enumerate(found)
            genes = findall(==(l), cut)
            K = [vec(kme(s, block[genes], M[s].eigengenes[:, m:m])) for s in eachindex(Xs)]
            K = length(K) == 1 ? K[1] : [quantile_type7([k[i] for k in K], trimQuantile) for i in eachindex(genes)]
            if count(>(o.minCoreKME), K) < minCoreKMESize
                keep[m] = false
            elseif any(<(o.minKMEtoStay), K)
                cut[genes[K .< o.minKMEtoStay]] .= 0
                keep[m] = count(>(0), cut[genes]) >= minModuleSize
            end
            keep[m] || (cut[genes] .= 0; say(3, "    ..deleting module ", l, ": too few genes near its eigengene."))
        end
        any(keep) || continue
        foreach((E, m) -> push!(E, m.eigengenes[:, keep]), MEs, M)
        append!(index, found[keep])
        labels[block[cut .!= 0]] = cut[cut .!= 0]
    end

    isempty(index) || reassign!(labels, index, [reduce(hcat, E) for E in MEs], minModuleSize)
    say(1, "..merging modules that are too close..")
    all_ = zeros(Int, length(goodGenes))
    all_[goodGenes] = labels
    unmerged = o.numericLabels ? all_ : labels2colors(all_)
    merged = copy(unmerged)
    newMEs = try
        merged[goodGenes], M = merge_(unmerged[goodGenes])
        M
    catch e
        _is_data_error(e) || rethrow()
        any(!=(0), labels) && @warn "Merging of close modules failed; returning unmerged colors." exception = e
        try
            eigengenes(1:p, unmerged[goodGenes])
        catch e2
            (o.trapErrors && _is_data_error(e2)) || rethrow()
            @warn "Eigengene calculation failed; returning no module eigengenes." exception = e2
            nothing
        end
    end
    (colors=merged, unmergedColors=unmerged, MEs=newMEs === nothing ? nothing : _expand_samples.(newMEs, goodSamples), trees=trees, cuts=cuts)
end

# Everything that _detect_modules needs to know about a single set.
function _single_set(X, W, goodSamples, o; corType, kmeOptions, mergeCor)
    function kme(_, cols, E)
        C = corType == "pearson" ? _cor(X[:, cols], E; weights_x=W === nothing ? nothing : W[:, cols], kmeOptions...) :
                                   _bicor(X[:, cols], E; kmeOptions...)
        o.networkType == "unsigned" ? map!(abs, C, C) : C
    end
    function reassign!(labels, index, MEs, minModuleSize)
        n = length(goodSamples)             # R counts removed samples too
        assigned = findall(!=(0), labels)
        _move_genes!(labels, assigned, index, kme(1, assigned, MEs[1]), minModuleSize) do own, best
            ratio = corPvalueFisher(best, n) / corPvalueFisher(own, n)
            isfinite(ratio) && ratio < o.reassignThreshold
        end
    end
    function merge_(colors)
        r = mergeCloseModules(X, colors; cutHeight=o.mergeCutHeight, relabel=true, impute=o.impute, verbose=o.verbose - 2,
                              indent=o.indent + 2, mergeCor...)
        r.colors, [r.newMEs]
    end
    (; o, kme, reassign!, merge_)
end

# Move assigned genes to the module (column of `scores`) where they score best, if
# `moves(own, best)`. Modules left with fewer than `minModuleSize` genes are dissolved.
function _move_genes!(moves, labels, assigned, index, scores, minModuleSize)
    own = labels[assigned]
    emptied = Int[]
    for (m, l) in enumerate(index)
        genes = findall(==(l), own)
        nMoved = 0
        for g in genes
            best = maximum(view(scores, g, :))
            (scores[g, m] < best && moves(scores[g, m], best)) || continue
            # As in R, the new label is the eigengene's column number. The two differ once
            # a module has been deleted, and the gene then gets another module's label.
            labels[assigned[g]] = _which_max(view(scores, g, :))
            nMoved += 1
        end
        nMoved > 0 && length(genes) - nMoved < minModuleSize && push!(emptied, l)
    end
    labels[in.(labels, Ref(emptied))] .= 0
    labels
end

"""
    blockwiseModules(datExpr; ...) -> (colors, unmergedColors, MEs, goodSamples, goodGenes,
                                       dendrograms, TOMFiles, blockGenes, blocks, MEsOK)

Network construction and module detection in one step. Genes are split into blocks of at
most `maxBlockSize` by [`projectiveKMeans`](@ref); in each block the topological overlap is
clustered (average linkage) and the tree cut with [`cutreeDynamic`](@ref). Genes far from
their module's eigengene are dropped, genes much closer to another module are moved, and
modules with close eigengenes are merged across blocks.

`datExpr` has samples in rows. Results are in the order of its genes and samples.

| Options (defaults) | |
|---|---|
| `weights=nothing`, `checkMissingData=true` | observation weights; remove genes and samples with too many missing values |
| `blocks=nothing`, `maxBlockSize=5000`, `blockSizePenaltyPower=5`, `nPreclusteringCenters`, `randomSeed=54321` | blocks, given or computed |
| `corType="pearson"`, `maxPOutliers=1`, `quickCor=0`, `pearsonFallback="individual"`, `cosineCorrelation=false` | correlation |
| `power=6`, `networkType="unsigned"`, `replaceMissingAdjacencies=false` | adjacency |
| `TOMType="signed"`, `TOMDenom="min"`, `suppressTOMForZeroAdjacencies=false`, `suppressNegativeTOM=false` | topological overlap |
| `loadTOM=false`, `saveTOMs=false`, `saveTOMFileBase="blockwiseTOM"` | reuse or keep overlaps in `<base>-block.<b>.tom` |
| `deepSplit=2`, `detectCutHeight=0.995`, `minModuleSize=min(20, p/2)`, `maxCoreScatter`, `minGap`, `maxAbsCoreScatter`, `minAbsGap`, `minSplitHeight`, `minAbsSplitHeight`, `pamStage=true`, `pamRespectsDendro=true` | tree cutting |
| `useBranchEigennodeDissim=false`, `minBranchEigennodeDissim=mergeCutHeight`, `stabilityLabels=nothing`, `stabilityCriterion="Individual fraction"`, `minStabilityDissim`, `useBranchSplit=false`, `minBranchSplit` | extra split criteria |
| `minCoreKME=0.5`, `minCoreKMESize=minModuleSize/3`, `minKMEtoStay=0.3`, `reassignThreshold=1e-6` | trimming and reassignment |
| `mergeCutHeight=0.15`, `impute=true`, `useCorOptionsThroughout=true`, `trapErrors=false`, `numericLabels=false`, `nThreads=0`, `verbose=0` | merging and general |

`MEs` is a [`ModuleEigengenes`](@ref) of the merged modules, `NaN` for removed samples. In
`blocks`, removed genes have 0 (`NA` in R). Saved overlaps are in this package's own format
([`readBlockFile`](@ref)), and `loadTOM` recomputes any that is missing or does not fit.

Where several blocks meet weights or stability labels R misaligns genes; here each block
uses its own. Moved genes follow R, including a flaw: after a module has been deleted, a gene
can get the label of a module other than the one it is closest to.

Time per block of `m` genes is O(m^3 + m^2 n). Peak memory is about three `m` by `m`
matrices (24 m^2 bytes): 0.6 GB for 5000 genes, 2.4 GB for 10,000.
"""
function blockwiseModules(datExpr::AbstractMatrix{<:Real}; weights=nothing, checkMissingData::Bool=true, blocks=nothing,
        maxBlockSize::Real=5000, blockSizePenaltyPower::Real=5, nPreclusteringCenters::Union{Nothing,Integer}=nothing,
        randomSeed::Union{Nothing,Integer,RRNG}=54321, loadTOM::Bool=false, corType::AbstractString="pearson",
        maxPOutliers::Real=1, quickCor::Real=0, pearsonFallback::AbstractString="individual",
        cosineCorrelation::Bool=false, power::Real=6, networkType::AbstractString="unsigned",
        replaceMissingAdjacencies::Bool=false, TOMType::AbstractString="signed", TOMDenom::AbstractString="min",
        suppressTOMForZeroAdjacencies::Bool=false, suppressNegativeTOM::Bool=false, saveTOMs::Bool=false,
        saveTOMFileBase::AbstractString="blockwiseTOM", deepSplit=2, detectCutHeight::Real=0.995, minModuleSize=nothing,
        maxCoreScatter=nothing, minGap=nothing, maxAbsCoreScatter=nothing, minAbsGap=nothing, minSplitHeight=nothing,
        minAbsSplitHeight=nothing, useBranchEigennodeDissim::Bool=false, mergeCutHeight::Real=0.15,
        minBranchEigennodeDissim::Real=mergeCutHeight, stabilityLabels=nothing,
        stabilityCriterion::AbstractString="Individual fraction", minStabilityDissim=nothing, useBranchSplit::Bool=false,
        minBranchSplit=nothing, pamStage::Bool=true, pamRespectsDendro::Bool=true, reassignThreshold::Real=1e-6,
        minCoreKME::Real=0.5, minCoreKMESize=nothing, minKMEtoStay::Real=0.3, impute::Bool=true, trapErrors::Bool=false,
        numericLabels::Bool=false, nThreads::Integer=0, useCorOptionsThroughout::Bool=true, verbose::Integer=0,
        indent::Integer=0)
    _check_cor_type(corType)
    1 <= power <= 30 || throw(ArgumentError("power must be between 1 and 30."))
    tomOptions = _tom_options(; networkType, TOMType, TOMDenom, maxPOutliers, quickCor, pearsonFallback, cosineCorrelation,
                              replaceMissingAdjacencies, suppressTOMForZeroAdjacencies, suppressNegativeTOM, corType)
    X = Matrix{Float64}(datExpr)
    p = size(X, 2)
    _check_blocks(blocks, p)
    stabilityLabels === nothing || size(stabilityLabels, 1) == p ||
        throw(ArgumentError("'stabilityLabels' must have one row per gene."))
    W = _checkAndScaleWeights(weights, X; scaleByMax=false)
    goodSamples, goodGenes = fill(true, size(X, 1)), fill(true, p)
    if checkMissingData
        gsg = goodSamplesGenes(X; weights=W, verbose=verbose - 1, indent=indent + 1)
        goodSamples, goodGenes = gsg.goodSamples, gsg.goodGenes
        if !gsg.allOK
            X = X[goodSamples, goodGenes]
            W === nothing || (W = W[goodSamples, goodGenes])
        end
    end
    corOptions = !useCorOptionsThroughout ? (;) : corType == "pearson" ? (cosine=cosineCorrelation,) :
        (cosine=cosineCorrelation, maxPOutliers=maxPOutliers, pearsonFallback=pearsonFallback)
    corFnc = corType == "pearson" ? "cor" : "bicor"
    criteria = _split_criteria(; useBranchEigennodeDissim, minBranchEigennodeDissim, stabilityLabels, stabilityCriterion,
        minStabilityDissim, useBranchSplit, minBranchSplit, corFnc, corOptions, signed=networkType != "unsigned")

    nGood = size(X, 2)
    if blocks === nothing
        gBlocks = ones(Int, nGood)
        if nGood > maxBlockSize
            k = something(nPreclusteringCenters, max(1, floor(Int, min(nGood / 20, 100nGood / maxBlockSize))))
            gBlocks = _order_labels_by_size(projectiveKMeans(X; preferredSize=maxBlockSize, checkData=false,
                sizePenaltyPower=blockSizePenaltyPower, nCenters=k, randomSeed=randomSeed, verbose=verbose - 2,
                indent=indent + 1).clusters)
        end
        blocks = _spread_clusters(gBlocks, goodGenes)
    else
        gBlocks = blocks[goodGenes]
    end
    nBlocks = length(unique(gBlocks))
    files = ["$saveTOMFileBase-block.$b.tom" for b in 1:nBlocks]

    function network(b, block)
        tom = nothing
        if loadTOM
            tom = try
                _load_tom(files[b], length(block))
            catch e
                e isa Union{SystemError,ArgumentError,EOFError} || rethrow()
                @warn "Could not load the topological overlap of block $b; it will be recalculated." exception = e
                nothing
            end
        end
        if tom === nothing
            tom = _tom_from_expr(X[:, block], W === nothing ? nothing : W[:, block], power, tomOptions; nThreads=nThreads,
                                 verbose=verbose - 1, indent=indent + 2)
            saveTOMs && _save_tom(files[b], tom)
        end
        D = map!(t -> 1 - t, tom, tom)
        verbose > 2 && println("  "^indent, "....clustering..")
        hclust(D; method="average"), D
    end
    cut = Dict{Symbol,Any}(pairs((; deepSplit, maxCoreScatter, minGap, maxAbsCoreScatter, minAbsGap, minSplitHeight,
                                   minAbsSplitHeight, pamStage, pamRespectsDendro)))
    o = _ModuleOptions(; cut, networkType, detectCutHeight, minModuleSize, minCoreKME, minCoreKMESize, minKMEtoStay, reassignThreshold,
        mergeCutHeight, impute, trapErrors, numericLabels, verbose, indent)
    r = _detect_modules([X], gBlocks, [goodSamples], goodGenes, network; criteria,
        _single_set(X, W, goodSamples, o; corType, kmeOptions=corOptions, mergeCor=(corFnc=corFnc, corOptions=corOptions))...)
    (colors=r.colors, unmergedColors=r.unmergedColors, MEs=r.MEs === nothing ? nothing : r.MEs[1], goodSamples=goodSamples, goodGenes=goodGenes,
     dendrograms=r.trees, TOMFiles=saveTOMs ? files : nothing, blockGenes=_block_genes(gBlocks, goodGenes), blocks=blocks,
     MEsOK=r.MEs !== nothing)
end

_block_genes(gBlocks, goodGenes) = [findall(goodGenes)[gBlocks .== l] for l in sort(unique(gBlocks))]

"""
    recutBlockwiseTrees(datExpr, goodSamples, goodGenes, blocks, TOMFiles, dendrograms; ...)
        -> (colors, unmergedColors, cutreeLabels, MEs, MEsOK)

Repeat the module detection of [`blockwiseModules`](@ref) with other tree cutting, trimming or
merging options, reusing its trees and saved overlaps. Takes the tree cutting, trimming and
merging options of `blockwiseModules`, with `corType` and `networkType`; the arguments are
fields of its result. `cutreeLabels` holds the labels in each block before any trimming.

As in R, modules are merged by Pearson correlation even when `corType="bicor"`, so with that
setting the result can differ from `blockwiseModules`. R mislabels genes here when any were
removed for missing data.
"""
function recutBlockwiseTrees(datExpr::AbstractMatrix{<:Real}, goodSamples::AbstractVector{Bool},
        goodGenes::AbstractVector{Bool}, blocks::AbstractVector, TOMFiles::AbstractVector, dendrograms::AbstractVector;
        corType::AbstractString="pearson", networkType::AbstractString="unsigned", deepSplit=2, detectCutHeight::Real=0.995,
        minModuleSize=nothing, maxCoreScatter=nothing, minGap=nothing, maxAbsCoreScatter=nothing, minAbsGap=nothing,
        minSplitHeight=nothing, minAbsSplitHeight=nothing, useBranchEigennodeDissim::Bool=false, mergeCutHeight::Real=0.15,
        minBranchEigennodeDissim::Real=mergeCutHeight, useBranchSplit::Bool=false, minBranchSplit=nothing,
        pamStage::Bool=true, pamRespectsDendro::Bool=true, minCoreKME::Real=0.5, minCoreKMESize=nothing,
        minKMEtoStay::Real=0.3, reassignThreshold::Real=1e-6, impute::Bool=true, trapErrors::Bool=false,
        numericLabels::Bool=false, verbose::Integer=0, indent::Integer=0)
    _check_cor_type(corType)
    _check_network_type(networkType)
    n, p = size(datExpr)
    _check_blocks(blocks, p)
    (length(goodSamples) == n && length(goodGenes) == p) ||
        throw(ArgumentError("'goodSamples' and 'goodGenes' must match the dimensions of 'datExpr'."))
    X = Matrix{Float64}(datExpr[goodSamples, goodGenes])
    gBlocks = blocks[goodGenes]
    nBlocks = length(unique(gBlocks))
    length(TOMFiles) == length(dendrograms) == nBlocks ||
        throw(ArgumentError("There must be one TOM file and one dendrogram for each of the $nBlocks blocks."))
    criteria = _split_criteria(; useBranchEigennodeDissim, minBranchEigennodeDissim, stabilityLabels=nothing,
        stabilityCriterion="", minStabilityDissim=nothing, useBranchSplit, minBranchSplit,
        corFnc=corType == "pearson" ? "cor" : "bicor", corOptions=(;), signed=networkType != "unsigned")
    function network(b, block)
        length(dendrograms[b]) == length(block) || throw(ArgumentError("Dendrogram $b does not have $(length(block)) genes."))
        D = _load_tom(TOMFiles[b], length(block))
        dendrograms[b], map!(t -> 1 - t, D, D)
    end
    cut = Dict{Symbol,Any}(pairs((; deepSplit, maxCoreScatter, minGap, maxAbsCoreScatter, minAbsGap, minSplitHeight,
                                   minAbsSplitHeight, pamStage, pamRespectsDendro)))
    o = _ModuleOptions(; cut, networkType, detectCutHeight, minModuleSize, minCoreKME, minCoreKMESize, minKMEtoStay, reassignThreshold,
        mergeCutHeight, impute, trapErrors, numericLabels, verbose, indent)
    r = _detect_modules([X], gBlocks, [goodSamples], goodGenes, network; criteria,
        _single_set(X, nothing, goodSamples, o; corType, kmeOptions=(;), mergeCor=(;))...)
    (colors=r.colors, unmergedColors=r.unmergedColors, cutreeLabels=r.cuts, MEs=r.MEs === nothing ? nothing : r.MEs[1], MEsOK=r.MEs !== nothing)
end

"""
    blockwiseIndividualTOMs(multiExpr; multiWeights=nothing, checkMissingData=true, blocks=nothing,
        maxBlockSize=5000, blockSizePenaltyPower=5, nPreclusteringCenters=nothing, randomSeed=54321,
        corType="pearson", maxPOutliers=1, quickCor=0, pearsonFallback="individual",
        cosineCorrelation=false, power=6, networkType="unsigned", checkPower=true,
        replaceMissingAdjacencies=false, TOMType="unsigned", TOMDenom="min",
        suppressTOMForZeroAdjacencies=false, suppressNegativeTOM=false, saveTOMs=true,
        individualTOMFileNames="individualTOM-Set%s-Block%b.tom", nThreads=0, verbose=2)

Topological overlap of every block in every set, with blocks common to all sets (from
[`consensusProjectiveKMeans`](@ref) if not given). `power` may differ by set.

With `saveTOMs`, overlaps go to files (see [`readBlockFile`](@ref)) named by replacing `%s`
with the set number, `%N` with its name and `%b` with the block; otherwise `TOMSimilarities`
has one matrix per block, gene pairs by sets. The other fields are `actualTOMFileNames` (sets
by blocks), `blocks` (0 for removed genes), `blockGenes`, `goodSamplesAndGenes`, `nGGenes`,
`gBlocks`, `nThreads`, `saveTOMs`, `networkType`, `corType`, `nSets` and `setNames`.

A plain matrix is taken as a single set, which R documents but cannot do.
"""
function blockwiseIndividualTOMs(multiExpr; multiWeights=nothing, checkMissingData::Bool=true, blocks=nothing,
        maxBlockSize::Real=5000, blockSizePenaltyPower::Real=5, nPreclusteringCenters::Union{Nothing,Integer}=nothing,
        randomSeed::Union{Nothing,Integer,RRNG}=54321, corType::AbstractString="pearson", maxPOutliers::Real=1,
        quickCor::Real=0, pearsonFallback::AbstractString="individual", cosineCorrelation::Bool=false, power=6,
        networkType::AbstractString="unsigned", checkPower::Bool=true, replaceMissingAdjacencies::Bool=false,
        TOMType::AbstractString="unsigned", TOMDenom::AbstractString="min", suppressTOMForZeroAdjacencies::Bool=false,
        suppressNegativeTOM::Bool=false, saveTOMs::Bool=true,
        individualTOMFileNames::AbstractString="individualTOM-Set%s-Block%b.tom", nThreads::Integer=0, verbose::Integer=2,
        indent::Integer=0)
    d = _split_into_blocks(multiExpr, multiWeights; checkMissingData, blocks, maxBlockSize, blockSizePenaltyPower,
                           nPreclusteringCenters, randomSeed, verbose, indent)
    (; Xs, WS, gBlocks) = d
    nSets_ = length(Xs)
    powers = _set_powers(power, nSets_, checkPower)
    tomOptions = _tom_options(; networkType, TOMType, TOMDenom, maxPOutliers, quickCor, pearsonFallback, cosineCorrelation,
                              replaceMissingAdjacencies, suppressTOMForZeroAdjacencies, suppressNegativeTOM, corType)
    levels = sort(unique(gBlocks))
    files = saveTOMs ? _tom_files(individualTOMFileNames, d.names, length(levels)) : nothing
    overlaps = Matrix{Float64}[]
    for (b, l) in enumerate(levels)
        block = findall(==(l), gBlocks)
        m = length(block)
        saveTOMs || push!(overlaps, Matrix{Float64}(undef, m * (m - 1) ÷ 2, nSets_))
        for s in 1:nSets_
            verbose > 2 && println("  "^indent, "....Working on block ", b, ", set ", s)
            tom = _tom_from_expr(Xs[s][:, block], WS === nothing ? nothing : WS[s][:, block], powers[s], tomOptions;
                                 nThreads=nThreads, verbose=verbose - 1, indent=indent + 2)
            saveTOMs ? _save_tom(files[s, b], tom) : (overlaps[b][:, s] = _lower_triangle(tom))
        end
    end
    _tom_info(d; files, overlaps=saveTOMs ? nothing : overlaps, saveTOMs, networkType, corType, nThreads)
end

# Check several sets and split their genes into common blocks. `imputed` serves for splitting.
# `weightedCheck` lets weights count in the check for missing data, as individualTOMs does.
function _split_into_blocks(multiExpr, multiWeights; checkMissingData, blocks, maxBlockSize, blockSizePenaltyPower,
                            nPreclusteringCenters, randomSeed, imputed=nothing, weightedCheck=false, verbose, indent)
    single = !(multiExpr isa MultiData)
    single && (multiExpr = fixDataStructure(multiExpr))
    single && multiWeights isa AbstractMatrix && (multiWeights = fixDataStructure(multiWeights))
    size_ = checkSets(multiExpr)
    p = size_.nGenes
    WS = _multi_weights(multiWeights, multiExpr)
    _check_blocks(blocks, p)
    Xs = [Matrix{Float64}(s.data) for s in multiExpr]
    gsg = (goodGenes=fill(true, p), goodSamples=[fill(true, n) for n in size_.nSamples], allOK=true)
    if checkMissingData
        gsg = goodSamplesGenesMS(MultiData(Xs); multiWeights=weightedCheck && WS !== nothing ? MultiData(WS) : nothing,
                                 verbose=verbose - 1, indent=indent + 1)
    end
    good(Ms) = [M[s, gsg.goodGenes] for (M, s) in zip(Ms, gsg.goodSamples)]
    if !gsg.allOK
        Xs = good(Xs)
        WS === nothing || (WS = good(WS))
    end
    nGood = size(Xs[1], 2)
    if blocks === nothing
        gBlocks = ones(Int, nGood)
        if nGood > maxBlockSize
            basis = imputed === nothing ? Xs : good(data(fixDataStructure(imputed)))
            gBlocks = _order_labels_by_size(consensusProjectiveKMeans(MultiData(basis); preferredSize=maxBlockSize,
                sizePenaltyPower=blockSizePenaltyPower, checkData=false, nCenters=nPreclusteringCenters,
                randomSeed=randomSeed isa RRNG ? copy(randomSeed) : randomSeed,     # as R restores its stream afterwards
                verbose=verbose - 2, indent=indent + 1).clusters)
        end
        blocks = _spread_clusters(gBlocks, gsg.goodGenes)
    else
        gBlocks = blocks[gsg.goodGenes]
    end
    (; Xs, WS, gsg, gBlocks, blocks, single, names=names(multiExpr))
end
_single_gsg(d) = d.single ? merge(d.gsg, (goodSamples=d.gsg.goodSamples[1],)) : d.gsg

function _set_powers(power, nSets, check)
    length(power) in (1, nSets) ||
        throw(ArgumentError("Length of 'power' must equal number of sets given in 'multiExpr'."))
    check && !all(x -> 1 <= x <= 50, power) && throw(ArgumentError("power must be between 1 and 50."))
    length(power) == 1 ? fill(Float64(only(power)), nSets) : collect(Float64, power)
end

function _tom_files(pattern, names, nBlocks)
    files = [_process_file_name(pattern, s, names[s], b) for s in eachindex(names), b in 1:nBlocks]
    allunique(files) || throw(ArgumentError("File names for some set/block combinations are not unique."))
    files
end

_tom_info(d; files, overlaps, saveTOMs, networkType, corType, nThreads) =
    (actualTOMFileNames=files, TOMSimilarities=overlaps, blocks=d.blocks, blockGenes=_block_genes(d.gBlocks, d.gsg.goodGenes),
     goodSamplesAndGenes=_single_gsg(d), nGGenes=length(d.gBlocks), gBlocks=d.gBlocks, nThreads=_nthreads(nThreads),
     saveTOMs=saveTOMs, networkType=networkType, corType=corType, nSets=length(d.Xs), setNames=d.names)

_process_file_name(format, set, name, block; analysis="") =
    foldl(replace, ("%s" => string(set), "%N" => name, "%b" => string(block), "%a" => analysis); init=format)

"""
    sampledBlockwiseModules(datExpr, nRuns; startRunIndex=1, endRunIndex, replace=false,
        fraction=replace ? 1.0 : 0.63, randomSeed=12345, checkSoftPower=true, nPowerCheckSamples=2000,
        skipUnsampledCalculation=false, corType="pearson", power=6, networkType="unsigned",
        saveTOMs=false, saveTOMFileBase="TOM", weights=nothing, verbose=2, kwargs...)

Run [`blockwiseModules`](@ref) (which receives `kwargs`) on all samples and then on `nRuns`
random subsets, for judging module stability. `skipUnsampledCalculation` leaves out the first
run. With `checkSoftPower`, each run's power is adjusted so that the mean adjacency of
`nPowerCheckSamples` random genes (all genes, if fewer) stays that of the full data.

Returns a vector indexed by run, of `(mods, samples, powers)`; as in R, entries before
`startRunIndex` are empty (`nothing`). Runs are seeded by `randomSeed` and the run number, so
they can be split between processes. That includes splitting into blocks, which in R is
random and differs each time.
"""
function sampledBlockwiseModules(datExpr::AbstractMatrix{<:Real}, nRuns::Integer; startRunIndex::Integer=1,
        skipUnsampledCalculation::Bool=false, endRunIndex::Integer=startRunIndex + nRuns - skipUnsampledCalculation,
        replace::Bool=false, fraction::Real=replace ? 1.0 : 0.63, randomSeed::Union{Nothing,Integer}=12345,
        checkSoftPower::Bool=true, nPowerCheckSamples::Integer=2000, corType::AbstractString="pearson", power::Real=6,
        networkType::AbstractString="unsigned", saveTOMs::Bool=false, saveTOMFileBase::AbstractString="TOM",
        weights=nothing, verbose::Integer=2, indent::Integer=0, kwargs...)
    _check_cor_type(corType)
    1 <= startRunIndex <= endRunIndex || throw(ArgumentError("Run indices must be positive and increasing."))
    X = Matrix{Float64}(datExpr)
    n, p = size(X)
    W = _checkAndScaleWeights(weights, X; scaleByMax=false)
    seed = something(randomSeed, Int(_random_seed()))
    useGenes = checkSoftPower ? r_sample(RRNG(seed), p, min(nPowerCheckSamples, p)) : Int[]
    function meanAdjacency(rows)
        A = adjacency(X[rows, useGenes]; power=power, type=networkType, corFnc=corType == "pearson" ? "cor" : "bicor",
                      weights=W === nothing || corType == "bicor" ? nothing : W[rows, useGenes])
        k = length(useGenes)
        sum(A[i, j] for j in 1:(k - 1) for i in (j + 1):k) / (k * (k - 1) / 2)
    end
    reference = checkSoftPower ? meanAdjacency(1:n) : NaN
    function run_(run)
        rng = RRNG(seed + 2run + 1)
        verbose > 0 && println("  "^indent, "...working on run ", run, " ..")
        sampled = run > startRunIndex || skipUnsampledCalculation
        samples = sampled ? r_sample(rng, n, trunc(Int, n * fraction); replace=replace) : collect(1:n)
        runPower = power
        if checkSoftPower
            runPower = power * log(reference) / log(meanAdjacency(samples))
            isfinite(runPower) || (runPower = power)
        end
        mods = blockwiseModules(X[samples, :]; weights=W === nothing ? nothing : W[samples, :], randomSeed=rng, power=runPower,
            corType=corType, networkType=networkType, saveTOMs=saveTOMs,
            saveTOMFileBase=saveTOMs ? "$saveTOMFileBase-run-$run" : saveTOMFileBase, verbose=verbose - 2, indent=indent + 2,
            kwargs...)
        (mods=mods, samples=samples, powers=runPower)
    end
    [run < startRunIndex ? nothing : run_(run) for run in 1:endRunIndex]
end
