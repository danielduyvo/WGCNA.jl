# Consensus modules (R/blockwiseModulesC.R, R/hierarchicalConsensusModules.R, and the
# hierarchical functions of R/Functions.R and R/branchSplit.R).

# What _detect_modules needs to know about several sets.
function _several_sets(Xs, nSamples, o; corType, mergeOptions)
    unsigned = o.networkType == "unsigned"
    function kme(s, cols, E)
        C = corType == "pearson" ? _cor(Xs[s][:, cols], E) : _bicor(Xs[s][:, cols], E)
        unsigned ? map!(abs, C, C) : C
    end
    k = length(Xs)
    function reassign!(labels, index, MEs, minModuleSize)
        # R compares lower instead of upper tails, so a better score never has the smaller
        # "p-value", and no gene moves unless the threshold is above 1.
        o.reassignThreshold > 1 || return labels
        assigned = findall(!=(0), labels)
        score, signs = zeros(length(assigned), length(index)), zeros(length(assigned), length(index))
        for s in 1:k
            K = kme(s, assigned, MEs[s])
            score .-= 2 .* log.(corPvalueFisher(K, nSamples[s]; twoSided=false))
            signs .+= sign.(K)
        end
        score .*= (k .+ signs) ./ 2k
        map!(x -> isfinite(x) ? x : 0.001, score, score)
        logp(x) = log(gamma_inc(k / 2, x / 2)[1])
        limit = k * log(o.reassignThreshold)
        _move_genes!(labels, assigned, index, score, minModuleSize) do own, best
            d = logp(best) - logp(own)
            isfinite(d) && d < limit
        end
    end
    function merge_(colors)
        r = mergeCloseModules(MultiData(Xs), colors; cutHeight=o.mergeCutHeight, relabel=true, impute=o.impute,
                              verbose=o.verbose - 2, indent=o.indent + 2, mergeOptions...)
        r.colors, r.newMEs
    end
    (; o, kme, reassign!, merge_)
end

# Split criterion from the branches' eigengenes in every set.
function _consensus_eigen_criterion(corFnc, signed, q)
    f = _pairwise(_cor_function(corFnc))
    (xs, _, b1, b2) -> quantile_type7([begin
        c = f(_colmat(alignedFirstPC(x[:, b1])), _colmat(alignedFirstPC(x[:, b2])))[1]
        1 - (signed ? c : abs(c))
    end for x in xs], q)
end

"""
    blockwiseConsensusModules(multiExpr; ...) -> (colors, unmergedColors, multiMEs, goodSamples,
        goodGenes, dendrograms, TOMFiles, blockGenes, blocks, originCount, networkCalibrationSamples,
        individualTOMInfo, consensusTOMInfo, consensusQuantile)

Modules common to several data sets. As [`blockwiseModules`](@ref), but trees are built from
the consensus of the sets' topological overlaps ([`consensusTOM`](@ref)), and a gene's or
module's quality is a quantile over sets.

| Options (defaults) | |
|---|---|
| `checkMissingData=true`, `blocks=nothing`, `maxBlockSize=5000`, `blockSizePenaltyPower=5`, `nPreclusteringCenters`, `randomSeed=54321` | data check and blocks |
| `corType="pearson"`, `maxPOutliers=1`, `quickCor=0`, `pearsonFallback="individual"`, `cosineCorrelation=false`, `power=6` (or one per set), `networkType="unsigned"`, `checkPower=true`, `replaceMissingAdjacencies=false`, `TOMType="unsigned"`, `TOMDenom="min"`, `suppressNegativeTOM=false` | network of each set |
| `individualTOMInfo`, `useIndivTOMSubset`, `consensusTOMInfo` | results of [`blockwiseIndividualTOMs`](@ref) or [`consensusTOM`](@ref) to use instead |
| `saveIndividualTOMs=false`, `individualTOMFileNames="individualTOM-Set%s-Block%b.tom"`, `saveConsensusTOMs=false`, `consensusTOMFilePattern="consensusTOM-block.%b.tom"` | files to keep |
| `networkCalibration="single quantile"`, `calibrationQuantile=0.95`, `sampleForCalibration=true`, `sampleForCalibrationFactor=1000`, `getNetworkCalibrationSamples=false`, `consensusQuantile=0`, `useMean=false`, `setWeights` | consensus, see [`newConsensusOptions`](@ref) |
| `deepSplit=2`, `detectCutHeight=0.995`, `minModuleSize=20`, `checkMinModuleSize=true`, `maxCoreScatter`, `minGap`, `maxAbsCoreScatter`, `minAbsGap`, `minSplitHeight`, `minAbsSplitHeight`, `pamStage=true`, `pamRespectsDendro=true` | tree cutting |
| `useBranchEigennodeDissim=false`, `minBranchEigennodeDissim=mergeCutHeight`, `reproduceBranchEigennodeQuantileError=false`, `stabilityLabels`, `minStabilityDissim` | extra split criteria |
| `trimmingConsensusQuantile=consensusQuantile`, `minCoreKME=0.5`, `minCoreKMESize=minModuleSize/3`, `minKMEtoStay=0.2`, `reassignThresholdPS=1e-4` | trimming and reassignment |
| `mergeCutHeight=0.15`, `mergeConsensusQuantile=consensusQuantile`, `equalizeQuantilesForModuleMerging=false`, `quantileSummaryForModuleMerging="mean"` | merging |
| `impute=true`, `trapErrors=false`, `numericLabels=false`, `useDiskCache=false`, `cacheDir="."`, `nThreads=0`, `verbose=0` | general |

`multiMEs` holds one [`ModuleEigengenes`](@ref) per set. Overlaps are calculated one block at
a time and dropped unless they are to be saved; R always deletes the individual ones. A block
of `m` genes in `k` sets needs about `4 k m^2` bytes for them, on disk in `cacheDir` with
`useDiskCache`, plus 24 m^2 bytes.

As in R: genes are not reassigned unless `reassignThresholdPS` exceeds 1, because of a flaw in
its test; merging uses Pearson correlation for any `corType`; and calibration samples do not
depend on `randomSeed`. Unlike in R, `stabilityLabels` work with several blocks,
`equalizeQuantilesForModuleMerging` does not prevent merging, `blocks` can have any labels, and
`originCount` covers all blocks.
"""
function blockwiseConsensusModules(multiExpr::MultiData; checkMissingData::Bool=true, blocks=nothing, maxBlockSize::Real=5000,
        blockSizePenaltyPower::Real=5, nPreclusteringCenters::Union{Nothing,Integer}=nothing,
        randomSeed::Union{Nothing,Integer,RRNG}=54321, individualTOMInfo=nothing, useIndivTOMSubset=nothing,
        corType::AbstractString="pearson", maxPOutliers::Real=1, quickCor::Real=0, pearsonFallback::AbstractString="individual",
        cosineCorrelation::Bool=false, power=6, networkType::AbstractString="unsigned", checkPower::Bool=true,
        replaceMissingAdjacencies::Bool=false, TOMType::AbstractString="unsigned", TOMDenom::AbstractString="min",
        suppressNegativeTOM::Bool=false, saveIndividualTOMs::Bool=false,
        individualTOMFileNames::AbstractString="individualTOM-Set%s-Block%b.tom",
        networkCalibration::AbstractString="single quantile", calibrationQuantile::Real=0.95, sampleForCalibration::Bool=true,
        sampleForCalibrationFactor::Real=1000, getNetworkCalibrationSamples::Bool=false, consensusQuantile::Real=0,
        useMean::Bool=false, setWeights=nothing, saveConsensusTOMs::Bool=false,
        consensusTOMFilePattern::AbstractString="consensusTOM-block.%b.tom", useDiskCache::Bool=false,
        cacheDir::AbstractString=".", consensusTOMInfo=nothing, deepSplit=2, detectCutHeight::Real=0.995, minModuleSize::Real=20,
        checkMinModuleSize::Bool=true, maxCoreScatter=nothing, minGap=nothing, maxAbsCoreScatter=nothing, minAbsGap=nothing,
        minSplitHeight=nothing, minAbsSplitHeight=nothing, useBranchEigennodeDissim::Bool=false, mergeCutHeight::Real=0.15,
        minBranchEigennodeDissim::Real=mergeCutHeight, reproduceBranchEigennodeQuantileError::Bool=false, stabilityLabels=nothing,
        minStabilityDissim=nothing, pamStage::Bool=true, pamRespectsDendro::Bool=true, reassignThresholdPS::Real=1e-4,
        trimmingConsensusQuantile::Real=consensusQuantile, minCoreKME::Real=0.5, minCoreKMESize=nothing, minKMEtoStay::Real=0.2,
        impute::Bool=true, trapErrors::Bool=false, equalizeQuantilesForModuleMerging::Bool=false,
        quantileSummaryForModuleMerging::AbstractString="mean", mergeConsensusQuantile::Real=consensusQuantile,
        numericLabels::Bool=false, nThreads::Integer=0, verbose::Integer=0, indent::Integer=0)
    dims = checkSets(multiExpr)
    p = dims.nGenes
    minModuleSize = _module_size(minModuleSize, p / 2, checkMinModuleSize)
    stabilityLabels === nothing || size(stabilityLabels, 1) == p ||
        throw(ArgumentError("'stabilityLabels' must have one row per gene."))
    o = newConsensusOptions(; calibration=networkCalibration, calibrationQuantile, sampleForCalibration, sampleForCalibrationFactor,
                            consensusQuantile, useMean)
    getNetworkCalibrationSamples && !(sampleForCalibration && networkCalibration == "single quantile") && throw(ArgumentError(
        "Calibration samples can only be returned with networkCalibration=\"single quantile\" and sampleForCalibration=true."))
    saveConsensusTOMs && !occursin("%b", consensusTOMFilePattern) &&
        throw(ArgumentError("'consensusTOMFilePattern' must contain the tag %b, which is replaced by the block number."))

    given = consensusTOMInfo !== nothing
    info = individualTOMInfo === nothing && given ? consensusTOMInfo.individualTOMInfo : individualTOMInfo
    own = nothing                       # data for calculating overlaps here, block by block
    if info === nothing
        tomOptions = _tom_options(; networkType, TOMType, TOMDenom, maxPOutliers, quickCor, pearsonFallback, cosineCorrelation,
            replaceMissingAdjacencies, suppressTOMForZeroAdjacencies=false, suppressNegativeTOM, corType)
        powers = _set_powers(power, dims.nSets, checkPower)
        own = _split_into_blocks(multiExpr, nothing; checkMissingData, blocks, maxBlockSize, blockSizePenaltyPower,
                                 nPreclusteringCenters, randomSeed, verbose=verbose, indent)
        nBlocks = length(unique(own.gBlocks))
        info = _tom_info(own; files=saveIndividualTOMs ? _tom_files(individualTOMFileNames, own.names, nBlocks) : nothing,
                         overlaps=nothing, saveTOMs=saveIndividualTOMs, networkType, corType, nThreads)
    end
    length(info.blocks) == p || throw(ArgumentError("The overlaps given are for a different number of genes."))
    use = _tom_subset(useIndivTOMSubset, info, dims.nSets)
    o = _with_weights(o, setWeights, info.nSets, use)
    goodGenes, goodSamples, gBlocks = info.goodSamplesAndGenes.goodGenes, info.goodSamplesAndGenes.goodSamples[use], info.gBlocks
    Xs = own === nothing ? [Matrix{Float64}(x.data[s, goodGenes]) for (x, s) in zip(multiExpr, goodSamples)] : own.Xs
    nBlocks = length(unique(gBlocks))
    if given
        consensusTOMInfo.consensusQuantile == consensusQuantile || @warn "blockwiseConsensusModules: 'consensusQuantile' differs " *
            "from the value recorded in 'consensusTOMInfo'. This is normally undesirable and may indicate a mistake."
        saved = consensusTOMInfo.saveConsensusTOMs
        held = saved ? consensusTOMInfo.TOMFiles : consensusTOMInfo.consensusTOM
        held !== nothing && length(held) == nBlocks ||
            throw(ArgumentError("'consensusTOMInfo' must hold the consensus of all $nBlocks blocks, saved or returned."))
    end

    # R draws calibration samples from one stream for all blocks if it calculates them in one
    # go, and starts again for each block otherwise.
    stream = nBlocks == 1 || saveConsensusTOMs || getNetworkCalibrationSamples ? RRNG(54321) : nothing
    taken = info.saveTOMs ? Set{String}(abspath.(info.actualTOMFileNames)) : Set{String}()
    files, samples, counts = String[], NamedTuple[], zeros(Int, length(use))
    function overlap(s, b, block)
        own === nothing && return _info_values(info, s, b)
        tom = _tom_from_expr(Xs[s][:, block], nothing, powers[s], tomOptions; nThreads, verbose=verbose - 1, indent=indent + 2)
        saveIndividualTOMs && _save_tom(info.actualTOMFileNames[s, b], tom)
        saveIndividualTOMs && return _info_values(info, s, b)
        useDiskCache || return _lower_triangle(tom)
        file = tempname(cacheDir; cleanup=false)
        try
            _save_tom(file, tom)
            _map_block(file, length(block) * (length(block) - 1) ÷ 2)
        finally
            rm(file; force=true)
        end
    end
    function consensus(b, block)
        given && return saved ? _map_block(held[b], length(block) * (length(block) - 1) ÷ 2) : held[b]
        r = _combine_block([overlap(s, b, block) for s in use], o, something(stream, RRNG(54321)); useDiskCache, cacheDir)
        counts .+= r.counts
        getNetworkCalibrationSamples && push!(samples, (sampleIndex=r.sample, TOMSamples=r.samples))
        if saveConsensusTOMs
            push!(files, _claim!(taken, _process_file_name(consensusTOMFilePattern, "", "", b)))
            _save_block(files[end], r.values)
        end
        r.values
    end
    function network(b, block)
        D = _dissimilarity(consensus(b, block), length(block))
        hclust(D; method="average"), D
    end

    criteria = _split_criteria(; useBranchEigennodeDissim=false, minBranchEigennodeDissim, stabilityLabels,
        stabilityCriterion="Common fraction", minStabilityDissim, useBranchSplit=false, minBranchSplit=nothing, corFnc="cor",
        corOptions=(;), signed=true)
    useBranchEigennodeDissim && push!(criteria, (_consensus_eigen_criterion(info.corType == "bicor" ? "bicor" : "cor",
        networkType != "unsigned", reproduceBranchEigennodeQuantileError ? consensusQuantile : 1 - consensusQuantile),
        minBranchEigennodeDissim))
    cut = Dict{Symbol,Any}(pairs((; deepSplit, maxCoreScatter, minGap, maxAbsCoreScatter, minAbsGap, minSplitHeight,
                                   minAbsSplitHeight, pamStage, pamRespectsDendro)))
    mo = _ModuleOptions(; cut, networkType=info.networkType, detectCutHeight, minModuleSize, minCoreKME, minCoreKMESize, minKMEtoStay,
        reassignThreshold=reassignThresholdPS, mergeCutHeight, impute, trapErrors, numericLabels, verbose, indent)
    r = _detect_modules(Xs, gBlocks, goodSamples, goodGenes, network; criteria, trimQuantile=Float64(trimmingConsensusQuantile),
        _several_sets(Xs, count.(goodSamples), mo; corType=info.corType, mergeOptions=(consensusQuantile=mergeConsensusQuantile,
            equalizeQuantiles=equalizeQuantilesForModuleMerging, quantileSummary=quantileSummaryForModuleMerging))...)
    originCount = given ? consensusTOMInfo.originCount : counts
    calibrationSamples = given ? consensusTOMInfo.networkCalibrationSamples : getNetworkCalibrationSamples ? samples : nothing
    tomFiles = given ? consensusTOMInfo.TOMFiles : saveConsensusTOMs ? files : nothing
    (colors=r.colors, unmergedColors=r.unmergedColors, multiMEs=r.MEs, goodSamples=goodSamples, goodGenes=goodGenes,
     dendrograms=r.trees, TOMFiles=tomFiles, blockGenes=info.blockGenes, blocks=info.blocks, originCount=originCount,
     networkCalibrationSamples=calibrationSamples, individualTOMInfo=merge(info, (TOMSimilarities=nothing,)),
     consensusTOMInfo=given ? consensusTOMInfo : !saveConsensusTOMs ? nothing : (consensusTOM=nothing, TOMFiles=files,
         saveConsensusTOMs=true, individualTOMInfo=info, useIndivTOMSubset=use,
         goodSamplesAndGenes=merge(info.goodSamplesAndGenes, (goodSamples=goodSamples,)), nGGenes=length(gBlocks), nSets=length(use),
         saveCalibratedIndividualTOMs=false, calibratedIndividualTOMFileNames=nothing, networkCalibrationSamples=calibrationSamples,
         consensusQuantile=consensusQuantile, originCount=counts),
     consensusQuantile=consensusQuantile)
end

function _module_size(size, most, check)
    check && size > most || return Float64(size)
    @warn "minModuleSize appeared too large and was lowered to $most. To keep it, set checkMinModuleSize=false."
    Float64(most)
end

"""
    recutConsensusTrees(multiExpr, goodSamples, goodGenes, blocks, TOMFiles, dendrograms; ...)
        -> (colors, unmergedColors, multiMEs)

Repeat the module detection of [`blockwiseConsensusModules`](@ref) with other options, from its
trees and saved consensus overlaps. The arguments are fields of its result; `goodSamples` has
one mask per set. Takes its options for tree cutting (except `stabilityLabels`), trimming,
reassignment and merging, with `corType` and `networkType`. Here `trimmingConsensusQuantile=0`
and `mergeConsensusQuantile` follows it.

R never returns if some block has no modules, and mislabels genes if any were removed.
"""
function recutConsensusTrees(multiExpr::MultiData, goodSamples::AbstractVector, goodGenes::AbstractVector{Bool},
        blocks::AbstractVector, TOMFiles::AbstractVector, dendrograms::AbstractVector; corType::AbstractString="pearson",
        networkType::AbstractString="unsigned", deepSplit=2, detectCutHeight::Real=0.995, minModuleSize::Real=20,
        checkMinModuleSize::Bool=true, maxCoreScatter=nothing, minGap=nothing, maxAbsCoreScatter=nothing, minAbsGap=nothing,
        minSplitHeight=nothing, minAbsSplitHeight=nothing, useBranchEigennodeDissim::Bool=false, mergeCutHeight::Real=0.15,
        minBranchEigennodeDissim::Real=mergeCutHeight, pamStage::Bool=true, pamRespectsDendro::Bool=true,
        trimmingConsensusQuantile::Real=0, minCoreKME::Real=0.5, minCoreKMESize=nothing, minKMEtoStay::Real=0.2,
        reassignThresholdPS::Real=1e-4, mergeConsensusQuantile::Real=trimmingConsensusQuantile, impute::Bool=true,
        trapErrors::Bool=false, numericLabels::Bool=false, verbose::Integer=0, indent::Integer=0)
    _check_cor_type(corType)
    _check_network_type(networkType)
    dims = checkSets(multiExpr)
    _check_blocks(blocks, dims.nGenes)
    (length(goodSamples) == dims.nSets && length.(goodSamples) == dims.nSamples && length(goodGenes) == dims.nGenes) ||
        throw(ArgumentError("'goodSamples' and 'goodGenes' must match the dimensions of 'multiExpr'."))
    Xs = [Matrix{Float64}(x.data[s, goodGenes]) for (x, s) in zip(multiExpr, goodSamples)]
    gBlocks = blocks[goodGenes]
    nBlocks = length(unique(gBlocks))
    length(TOMFiles) == length(dendrograms) == nBlocks ||
        throw(ArgumentError("There must be one TOM file and one dendrogram for each of the $nBlocks blocks."))
    function network(b, block)
        m = length(block)
        length(dendrograms[b]) == m || throw(ArgumentError("Dendrogram $b does not have $m genes."))
        dendrograms[b], _dissimilarity(_map_block(TOMFiles[b], m * (m - 1) ÷ 2), m)
    end
    criteria = Tuple{Function,Float64}[]
    useBranchEigennodeDissim && push!(criteria, (_consensus_eigen_criterion(corType == "bicor" ? "bicor" : "cor",
        networkType != "unsigned", 1 - mergeConsensusQuantile), minBranchEigennodeDissim))
    cut = Dict{Symbol,Any}(pairs((; deepSplit, maxCoreScatter, minGap, maxAbsCoreScatter, minAbsGap, minSplitHeight,
                                   minAbsSplitHeight, pamStage, pamRespectsDendro)))
    o = _ModuleOptions(; cut, networkType, detectCutHeight, minModuleSize=_module_size(minModuleSize, dims.nGenes / 2, checkMinModuleSize),
        minCoreKME, minCoreKMESize, minKMEtoStay, reassignThreshold=reassignThresholdPS, mergeCutHeight, impute, trapErrors,
        numericLabels, verbose, indent)
    r = _detect_modules(Xs, gBlocks, goodSamples, goodGenes, network; criteria, trimQuantile=Float64(trimmingConsensusQuantile),
        _several_sets(Xs, count.(goodSamples), o; corType, mergeOptions=(consensusQuantile=mergeConsensusQuantile,))...)
    (colors=r.colors, unmergedColors=r.unmergedColors, multiMEs=r.MEs)
end

# ---------------------------------------------------------------------------- hierarchical consensus

_pick_sets(x::MultiData, names) = MultiData([x[_find_set(x.names, n)] for n in names], names)
_weights_of(W::Nothing, names) = fill(nothing, length(names))
_weights_of(W::MultiData, names) = data(_pick_sets(W, names))

"""
    hierarchicalBranchEigengeneDissim(multiExpr, branch1, branch2, networkOptions, consensusTree)

One minus the hierarchical consensus of [`branchEigengeneSimilarity`](@ref) over sets. The data
must be standardized and complete. As in R, similarities are absolute for every network type.
"""
hierarchicalBranchEigengeneDissim(multiExpr::MultiData, branch1, branch2, networkOptions, consensusTree::ConsensusTree) =
    1 - simpleHierarchicalConsensusCalculation([n => branchEigengeneSimilarity(x.data, branch1, branch2; networkOptions=o,
        returnDissim=false) for (n, x, o) in zip(multiExpr.names, multiExpr, _networks(networkOptions, multiExpr.names))], consensusTree)

function _me_names(MEs, setNames, networkOptions, tree)
    MEs isa MultiData && return MEs.names
    setNames === nothing || return setNames
    networkOptions isa MultiData && length(networkOptions) == length(MEs) && return networkOptions.names
    inputs = consensusTreeInputs(tree)
    length(inputs) == length(MEs) || throw(ArgumentError("Give 'setNames', the names of the sets in 'MEs'."))
    inputs
end

"""
    hierarchicalConsensusMEDissimilarity(MEs, networkOptions, consensusTree; setNames=nothing,
                                         greyName="ME0", calibrate=false) -> Matrix

One minus the consensus of eigengene correlations over sets, without the `greyName`
eigengene. `MEs` is a vector of [`ModuleEigengenes`](@ref), or a [`MultiData`](@ref) of
matrices with column names. `setNames` default to those of `networkOptions` or the inputs of
the tree. With `calibrate`, the sets are calibrated as the tree says.

As in R, correlations are signed even for unsigned networks.
"""
function hierarchicalConsensusMEDissimilarity(MEs, networkOptions, consensusTree::ConsensusTree; setNames=nothing,
        greyName::AbstractString="ME0", calibrate::Bool=false)
    names = _me_names(MEs, setNames, networkOptions, consensusTree)
    tables = [_me_table(m) for m in MEs]
    keep = findall(!=(greyName), tables[1][2])
    isempty(keep) && return zeros(0, 0)
    sims = [n => _network_cor(o, E[:, keep]) for (n, o, (E, _)) in zip(names, _networks(networkOptions, names), tables)]
    calibrate || return 1 .- simpleHierarchicalConsensusCalculation(sims, consensusTree)
    1 .- BD_getData(hierarchicalConsensusCalculation(sims, consensusTree; randomSeed=12345, saveConsensusData=false,
                                                     verbose=0).consensusData; blocks=1)
end

"""
    orderMEsByHierarchicalConsensus(MEs, networkOptions, consensusTree; setNames=nothing,
                                    greyName="ME0", calibrate=false)

Eigengenes in the order of the tree of their
[`hierarchicalConsensusMEDissimilarity`](@ref), with the grey one last. If there is a grey
eigengene, R returns wrong columns: grey among the others and one module missing.
"""
function orderMEsByHierarchicalConsensus(MEs, networkOptions, consensusTree::ConsensusTree; setNames=nothing,
        greyName::AbstractString="ME0", calibrate::Bool=false)
    D = hierarchicalConsensusMEDissimilarity(MEs, networkOptions, consensusTree; setNames, greyName, calibrate)
    names = _me_table(first(MEs))[2]
    proper, grey = findall(!=(greyName), names), findall(==(greyName), names)
    order = vcat(length(proper) > 1 ? proper[hclust(D; method="average").order] : proper, grey)
    MEs isa MultiData ? mtd_subset(MEs; colIndex=order) : [orderMEs(m; order=order) for m in MEs]
end

"""
    hierarchicalMergeCloseModules(multiExpr, labels; networkOptions, consensusTree,
        multiExpr_imputed=nothing, MEs=nothing, unassdColor, impute=true,
        calibrateMESimilarities=false, cutHeight=0.2, iterate=true, relabel=false, colorSeq=nothing,
        getNewMEs=true, getNewUnassdME=true, verbose=1)
        -> (labels, dendro, oldDendro, cutHeight, oldMEs, newMEs, allOK)

[`mergeCloseModules`](@ref) by the [`hierarchicalConsensusMEDissimilarity`](@ref) of
eigengenes. Uses the sets named in the tree, in that order; `MEs`, `multiExpr_imputed` and the
eigengenes returned follow it. If no gene is in a module, `allOK` is `false`.
"""
function hierarchicalMergeCloseModules(multiExpr::MultiData, labels::AbstractVector; networkOptions, consensusTree::ConsensusTree,
        multiExpr_imputed=nothing, MEs=nothing, unassdColor=_numeric_labels(labels) ? 0 : "grey", impute::Bool=true,
        calibrateMESimilarities::Bool=false, cutHeight::Real=0.2, iterate::Bool=true, relabel::Bool=false, colorSeq=nothing,
        getNewMEs::Bool=true, getNewUnassdME::Bool=true, verbose::Integer=1, indent::Integer=0)
    names = consensusTreeInputs(consensusTree)
    X = _pick_sets(multiExpr, names)
    dims = checkSets(X)
    dims.nGenes == length(labels) || throw(ArgumentError(
        "Number of genes in multiExpr is different from the length of original labels. They must equal."))
    all(==(unassdColor), labels) && return (labels=collect(labels), dendro=nothing, oldDendro=nothing, cutHeight=cutHeight,
                                            oldMEs=nothing, newMEs=nothing, allOK=false)
    if multiExpr_imputed !== nothing
        checkSets(multiExpr_imputed) == dims ||
            throw(ArgumentError("'multiExpr_imputed' must have the dimensions of the sets in the consensus tree."))
        X = multiExpr_imputed
    elseif impute
        X = MultiData([DataSet(imputeByModule(s.data, labels; unassignedLabel=unassdColor)) for s in X], names)
    end
    if MEs !== nothing
        length(MEs) == dims.nSets && all(size(m.eigengenes, 1) == n for (m, n) in zip(MEs, dims.nSamples)) ||
            throw(ArgumentError("'MEs' must have the sets and samples of the consensus tree's inputs."))
    end
    nets = _networks(networkOptions, names)
    how = (setNames=names, greyName=moduleColor_getMEprefix() * _r_string(unassdColor), calibrate=calibrateMESimilarities)
    function eigengenes(cols, excludeGrey, final)
        m = multiSetMEs(X; universalColors=cols, impute=impute, excludeGrey=excludeGrey, grey=unassdColor, verbose=verbose - 1,
                        indent=indent + 1)
        final ? orderMEsByHierarchicalConsensus(m, nets, consensusTree; how...) : m
    end
    r = _merge_close(collect(labels), MEs, 1, unassdColor, eigengenes,
        m -> hierarchicalConsensusMEDissimilarity(m, nets, consensusTree; how...);
        cutHeight, iterate, relabel, colorSeq, getNewMEs, getNewUnassdME, verbose, indent)
    (labels=r.colors, dendro=r.dendro, oldDendro=r.oldDendro, cutHeight=cutHeight, oldMEs=r.oldMEs, newMEs=r.newMEs, allOK=true)
end

"""
    pruneConsensusModules(multiExpr, labels; networkOptions, consensusTree, minModuleSize,
        multiWeights=nothing, multiExpr_imputed=nothing, MEs=nothing, unassignedLabel,
        minCoreKMESize=minModuleSize/3, minCoreKME=0.5, minKMEtoStay=0.2, impute=true, verbose=1)

Module labels after unassigning genes whose consensus kME is below `minKMEtoStay`, modules left
with fewer than `minModuleSize` genes, and modules with fewer than `minCoreKMESize` genes above
`minCoreKME`. Eigengenes are calculated from `multiExpr_imputed` if given.

As in R, kME is signed even in unsigned networks, where genes that go against their module are
therefore dropped. R confuses modules if labels are colors and some genes are grey.
"""
function pruneConsensusModules(multiExpr::MultiData, labels::AbstractVector; networkOptions, consensusTree::ConsensusTree,
        minModuleSize::Real, multiWeights=nothing, multiExpr_imputed=nothing, MEs=nothing,
        unassignedLabel=_numeric_labels(labels) ? 0 : "grey", minCoreKMESize::Real=minModuleSize / 3, minCoreKME::Real=0.5,
        minKMEtoStay::Real=0.2, impute::Bool=true, verbose::Integer=1, indent::Integer=0)
    names = consensusTreeInputs(consensusTree)
    X = _pick_sets(multiExpr, names)
    checkSets(X).nGenes == length(labels) || throw(ArgumentError("There must be one label per gene."))
    W = multiWeights === nothing ? nothing : MultiData(_multi_weights(multiWeights, multiExpr); names=multiExpr.names)
    out = collect(labels)
    all(==(unassignedLabel), out) && return out
    M = MEs !== nothing ? MEs : multiSetMEs(multiExpr_imputed === nothing ? X : _pick_sets(multiExpr_imputed, names);
        universalColors=out, excludeGrey=true, grey=unassignedLabel, impute=impute, verbose=verbose - 1, indent=indent + 1)
    K = simpleHierarchicalConsensusCalculation([n => _network_cor(o, x.data, m.eigengenes; weights=w) for (n, o, x, m, w) in
        zip(names, _networks(networkOptions, names), X, M, _weights_of(W, names))], consensusTree)
    for l in unique(labels)
        l == unassignedLabel && continue
        m = findfirst(==(_r_string(l)), M[1].levels)
        m === nothing && throw(ArgumentError("There is no eigengene for module $l."))
        genes = findall(==(l), labels)
        k = K[genes, m]
        if count(>(minCoreKME), k) < minCoreKMESize || count(>=(minKMEtoStay), k) < min(minModuleSize, length(genes))
            out[genes] .= unassignedLabel
            verbose > 1 && println("  "^indent, "    ..deleting module ", l)
        else
            out[genes[k .< minKMEtoStay]] .= unassignedLabel
        end
    end
    out
end

"""
    pruneAndMergeConsensusModules(multiExpr, labels; networkOptions, consensusTree, minModuleSize,
        multiWeights=nothing, multiExpr_imputed=nothing, unassignedLabel, minCoreKMESize=minModuleSize/3,
        minCoreKME=0.5, minKMEtoStay=0.2, impute=true, calibrateMergingSimilarities=false,
        mergeCutHeight=0.15, iterate=true, getDetails=true, verbose=1)

[`pruneConsensusModules`](@ref), then [`hierarchicalMergeCloseModules`](@ref), until labels stay
the same unless `iterate=false`. Returns the labels, or with `getDetails` `(labels,
lastMergeInfo, details)`, where `details` holds the original labels and, for each iteration,
the pruned labels and merging results.
"""
function pruneAndMergeConsensusModules(multiExpr::MultiData, labels::AbstractVector; networkOptions, consensusTree::ConsensusTree,
        minModuleSize::Real, multiWeights=nothing, multiExpr_imputed=nothing,
        unassignedLabel=_numeric_labels(labels) ? 0 : "grey", minCoreKMESize::Real=minModuleSize / 3, minCoreKME::Real=0.5,
        minKMEtoStay::Real=0.2, impute::Bool=true, calibrateMergingSimilarities::Bool=false, mergeCutHeight::Real=0.15,
        iterate::Bool=true, getDetails::Bool=true, verbose::Integer=1, indent::Integer=0)
    now = collect(labels)
    all(==(unassignedLabel), now) && return getDetails ? (labels=now, lastMergeInfo=nothing, details=nothing) : now
    names = consensusTreeInputs(consensusTree)
    X = _pick_sets(multiExpr, names)
    imputed = multiExpr_imputed === nothing ?
        MultiData([DataSet(Matrix(impute_knn(_r_scale(Matrix{Float64}(s.data))')')) for s in X], names) : multiExpr_imputed
    W = multiWeights === nothing ? nothing : _pick_sets(multiWeights, names)
    nets = MultiData([DataSet(o) for o in _networks(networkOptions, names)], names)
    steps, merged = NamedTuple[], nothing
    while true
        before = now
        pruned = pruneConsensusModules(X, now; networkOptions=nets, consensusTree, minModuleSize, multiWeights=W,
            multiExpr_imputed=imputed, unassignedLabel, minCoreKMESize, minCoreKME, minKMEtoStay, impute, verbose=verbose - 1,
            indent=indent + 1)
        now, info = pruned, nothing
        if isempty(steps) || pruned != before
            merged = info = hierarchicalMergeCloseModules(X, pruned; networkOptions=nets, consensusTree, unassdColor=unassignedLabel,
                calibrateMESimilarities=calibrateMergingSimilarities, cutHeight=mergeCutHeight, relabel=true, getNewUnassdME=false,
                getNewMEs=false, verbose=verbose - 1, indent=indent + 1)
            now = info.labels
        end
        push!(steps, (prunedLabels=pruned, mergeInfo=info))
        iterate && now != before || break
    end
    getDetails ? (labels=now, lastMergeInfo=merged, details=(originalLabels=collect(labels), iterations=steps)) : now
end

"""
    hierarchicalConsensusModules(multiExpr; consensusTree, networkOptions, ...)
        -> (labels, unmergedLabels, colors, unmergedColors, multiMEs, dendrograms, consensusTOMInfo,
            blockInfo, moduleIdentificationArguments, details)

Modules of a consensus defined by a [`newConsensusTree`](@ref), such as a consensus of
consensuses, with [`newNetworkOptions`](@ref) for all sets or for each.

| Options (defaults) | |
|---|---|
| `multiWeights`, `multiExpr_imputed`, `checkMissingData=true`, `blocks`, `maxBlockSize=5000`, `blockSizePenaltyPower=5`, `nPreclusteringCenters`, `randomSeed=12345` | data and blocks |
| `consensusTOMInfo` | result of [`hierarchicalConsensusTOM`](@ref) to use instead |
| `keepIndividualTOMs=false`, `individualTOMFileNames`, `saveConsensusTOM=true`, `keepConsensusTOM=saveConsensusTOM`, `consensusTOMFilePattern="consensusTOM-%a-Block%b.tom"`, `useDiskCache=false`, `cacheDir="."` | files |
| `deepSplit=2`, `detectCutHeight=0.995`, `minModuleSize=20`, `checkMinModuleSize=true`, `maxCoreScatter`, `minGap`, `maxAbsCoreScatter`, `minAbsGap`, `minSplitHeight`, `minAbsSplitHeight`, `pamStage=true`, `pamRespectsDendro=true` | tree cutting |
| `useBranchEigennodeDissim=false`, `minBranchEigennodeDissim=mergeCutHeight`, `stabilityLabels`, `stabilityCriterion="Individual fraction"`, `minStabilityDissim` | extra split criteria |
| `minCoreKME=0.5`, `minCoreKMESize=minModuleSize/3`, `minKMEtoStay=0.2`, `iteratePruningAndMerging=false`, `calibrateMergingSimilarities=false`, `mergeCutHeight=0.15` | [`pruneAndMergeConsensusModules`](@ref) |
| `impute=true`, `excludeGrey=false`, `getDetails=false`, `verbose=0` | general |

`multiMEs` has one [`ModuleEigengenes`](@ref) for each input of the tree. Genes removed for
missing data have label 0, where R gives them the label of some other gene. `stabilityLabels`
work with several blocks, unlike in R.
"""
function hierarchicalConsensusModules(multiExpr::MultiData; consensusTree::Union{Nothing,ConsensusTree}=nothing,
        networkOptions=nothing, multiWeights=nothing, multiExpr_imputed=nothing, checkMissingData::Bool=true, blocks=nothing,
        maxBlockSize::Real=5000, blockSizePenaltyPower::Real=5, nPreclusteringCenters::Union{Nothing,Integer}=nothing,
        randomSeed::Union{Nothing,Integer,RRNG}=12345, individualTOMFileNames::AbstractString="individualTOM-Set%s-Block%b.tom",
        keepIndividualTOMs::Bool=false, saveConsensusTOM::Bool=true,
        consensusTOMFilePattern::AbstractString="consensusTOM-%a-Block%b.tom", keepConsensusTOM::Bool=saveConsensusTOM,
        useDiskCache::Bool=false, cacheDir::AbstractString=".", consensusTOMInfo=nothing, deepSplit=2,
        detectCutHeight::Real=0.995, minModuleSize::Real=20, checkMinModuleSize::Bool=true, maxCoreScatter=nothing, minGap=nothing,
        maxAbsCoreScatter=nothing, minAbsGap=nothing, minSplitHeight=nothing, minAbsSplitHeight=nothing,
        useBranchEigennodeDissim::Bool=false, mergeCutHeight::Real=0.15, minBranchEigennodeDissim::Real=mergeCutHeight,
        stabilityLabels=nothing, stabilityCriterion::AbstractString="Individual fraction", minStabilityDissim=nothing,
        pamStage::Bool=true, pamRespectsDendro::Bool=true, iteratePruningAndMerging::Bool=false, minCoreKME::Real=0.5,
        minCoreKMESize=nothing, minKMEtoStay::Real=0.2, impute::Bool=true, excludeGrey::Bool=false,
        calibrateMergingSimilarities::Bool=false, getDetails::Bool=false, verbose::Integer=0, indent::Integer=0)
    dims = checkSets(multiExpr)
    p = dims.nGenes
    minModuleSize = _module_size(minModuleSize, p / 5, checkMinModuleSize)
    minCoreKMESize = something(minCoreKMESize, minModuleSize / 3)
    W = multiWeights === nothing ? nothing : MultiData(_multi_weights(multiWeights, multiExpr); names=multiExpr.names)
    multiExpr_imputed === nothing || checkSets(multiExpr_imputed) == dims || throw(ArgumentError(
        "If given, 'multiExpr_imputed' must have the same dimensions in each set as 'multiExpr'."))
    stabilityLabels === nothing || size(stabilityLabels, 1) == p ||
        throw(ArgumentError("'stabilityLabels' must have one row per gene."))
    criteria = _split_criteria(; useBranchEigennodeDissim=false, minBranchEigennodeDissim, stabilityLabels, stabilityCriterion,
        minStabilityDissim, useBranchSplit=false, minBranchSplit=nothing, corFnc="cor", corOptions=(;), signed=true)
    keep = saveConsensusTOM && keepConsensusTOM
    mine = consensusTOMInfo === nothing
    if mine
        consensusTree === nothing && throw(ArgumentError("Either 'consensusTOMInfo' or 'consensusTree' must be given."))
        consensusTOMInfo = hierarchicalConsensusTOM(consensusTree; multiExpr, networkOptions, multiWeights, checkMissingData, blocks,
            maxBlockSize, blockSizePenaltyPower, nPreclusteringCenters, randomSeed, keepIndividualTOMs, individualTOMFileNames,
            saveConsensusTOM=keep, consensusTOMFilePattern, keepIntermediateResults=false, useDiskCache, cacheDir, verbose, indent)
    elseif consensusTree === nothing
        consensusTree = consensusTOMInfo.consensusTree
    elseif consensusTreeInputs(consensusTree) != consensusTreeInputs(consensusTOMInfo.consensusTree)
        @warn "hierarchicalConsensusModules: the inputs of 'consensusTree' differ from those in 'consensusTOMInfo'."
    end
    names = consensusTreeInputs(consensusTree)
    nets = MultiData([DataSet(o) for o in _networks(consensusTOMInfo.individualTOMInfo.networkOptions, names)], names)
    blockInfo = consensusTOMInfo.individualTOMInfo.blockInfo
    length(blockInfo.blocks) == p || throw(ArgumentError("'consensusTOMInfo' is for a different number of genes."))
    gsg, gBlocks = blockInfo.goodSamplesAndGenes, blockInfo.gBlocks
    good(x::Nothing) = nothing
    good(x) = _pick_sets(gsg.allOK ? x : mtd_subset(x; rowIndex=gsg.goodSamples, colIndex=gsg.goodGenes), names)
    X, W = good(multiExpr), good(W)
    imputed = multiExpr_imputed === nothing ? MultiData(_scaled_sets(data(X))(); names) :
        good(MultiData(data(multiExpr_imputed); names=multiExpr.names))
    useBranchEigennodeDissim && push!(criteria, ((xs, _, b1, b2) -> hierarchicalBranchEigengeneDissim(MultiData(xs; names), b1, b2,
        nets, consensusTree), minBranchEigennodeDissim))

    levels = sort(unique(gBlocks))
    consensusData = consensusTOMInfo.consensusData
    consensusData !== nothing && BD_nBlocks(consensusData) == length(levels) ||
        throw(ArgumentError("'consensusTOMInfo' must hold the consensus of all $(length(levels)) blocks."))
    geneIndex = findall(gsg.goodGenes)
    trees, cuts = Vector{Union{Nothing,HclustResult}}(nothing, length(levels)), Vector{Int}[]
    labels = zeros(Int, length(gBlocks))
    for (b, level) in enumerate(levels)
        verbose > 1 && println("  "^indent, "..Working on block ", b, ".")
        block = findall(==(level), gBlocks)
        push!(cuts, zeros(Int, length(block)))
        length(block) < 2 && continue
        D = _dissimilarity(_block_values(consensusData, b), length(block))
        trees[b] = hclust(D; method="average")
        cuts[b] = Int.(cutreeDynamic(trees[b]; distM=D, deepSplit, cutHeight=detectCutHeight, minClusterSize=minModuleSize,
            method="hybrid", maxCoreScatter, minGap, maxAbsCoreScatter, minAbsGap, minSplitHeight, minAbsSplitHeight, pamStage,
            pamRespectsDendro, _split_arguments(criteria, () -> data(imputed), block, geneIndex[block])...))
        labels[block] = [l > 0 ? l + maximum(labels) : 0 for l in cuts[b]]
    end
    merged = pruneAndMergeConsensusModules(X, labels; networkOptions=nets, consensusTree, minModuleSize, multiWeights=W,
        multiExpr_imputed=imputed, minCoreKMESize, minCoreKME, minKMEtoStay, impute, calibrateMergingSimilarities, mergeCutHeight,
        iterate=iteratePruningAndMerging, getDetails=false, verbose, indent=indent + 1)
    MEs = try
        _expand_samples.(multiSetMEs(X; universalColors=merged, excludeGrey=excludeGrey, grey=0, verbose=verbose - 1,
                                     indent=indent + 1), [gsg.goodSamples[_find_set(multiExpr.names, n)] for n in names])
    catch e
        _is_data_error(e) || rethrow()
        @warn "hierarchicalConsensusModules: eigengene calculation failed; returning no module eigengenes." exception = e
        nothing
    end
    mine && !keep && (consensusTOMInfo = merge(consensusTOMInfo, (consensusData=nothing,)))
    all_, unmerged = _spread_clusters(merged, gsg.goodGenes), _spread_clusters(labels, gsg.goodGenes)
    (labels=all_, unmergedLabels=unmerged, colors=labels2colors(all_), unmergedColors=labels2colors(unmerged), multiMEs=MEs,
     dendrograms=trees, consensusTOMInfo=consensusTOMInfo, blockInfo=blockInfo,
     moduleIdentificationArguments=(; deepSplit, detectCutHeight, minModuleSize, maxCoreScatter, minGap, maxAbsCoreScatter,
         minAbsGap, minSplitHeight, minAbsSplitHeight, useBranchEigennodeDissim, minBranchEigennodeDissim, minStabilityDissim,
         pamStage, pamRespectsDendro, minCoreKME, minCoreKMESize, minKMEtoStay, calibrateMergingSimilarities, mergeCutHeight),
     details=getDetails ? (cutreeLabels=cuts,) : nothing)
end

"""
    sampledHierarchicalConsensusModules(multiExpr, nRuns; networkOptions, consensusTree,
        multiWeights=nothing, startRunIndex=1, endRunIndex=startRunIndex + nRuns - 1, replace=false,
        fraction=replace ? 1.0 : 0.63, randomSeed=12345, checkSoftPower=true, nPowerCheckSamples=2000,
        individualTOMFilePattern="individualTOM-Run.%r-Set%s-Block.%b.tom", keepConsensusTOMs=false,
        consensusTOMFilePattern="consensusTOM-Run.%r-%a-Block.%b.tom", skipUnsampledCalculation=false,
        saveRunningResults=false, runningResultsFile="results.tmp.jls", verbose=2, kwargs...)

[`hierarchicalConsensusModules`](@ref), which receives `kwargs`, on random subsets of the
samples of each set. The first run uses all samples unless `skipUnsampledCalculation`, and
counts towards `nRuns` (unlike in [`sampledBlockwiseModules`](@ref)). Powers are adjusted to
each subset with `checkSoftPower`. Returns a vector of `(mods, samples, powers)`.

`saveRunningResults` writes the results so far to `runningResultsFile` after every run, to be
read with Julia's `Serialization.deserialize`. R does this by default.
"""
function sampledHierarchicalConsensusModules(multiExpr::MultiData, nRuns::Integer; networkOptions, consensusTree::ConsensusTree,
        multiWeights=nothing, startRunIndex::Integer=1, endRunIndex::Integer=startRunIndex + nRuns - 1, replace::Bool=false,
        fraction::Real=replace ? 1.0 : 0.63, randomSeed::Union{Nothing,Integer}=12345, checkSoftPower::Bool=true,
        nPowerCheckSamples::Integer=2000, individualTOMFilePattern::AbstractString="individualTOM-Run.%r-Set%s-Block.%b.tom",
        keepConsensusTOMs::Bool=false, consensusTOMFilePattern::AbstractString="consensusTOM-Run.%r-%a-Block.%b.tom",
        skipUnsampledCalculation::Bool=false, saveRunningResults::Bool=false,
        runningResultsFile::AbstractString="results.tmp.jls", verbose::Integer=2, indent::Integer=0, kwargs...)
    startRunIndex <= endRunIndex || throw(ArgumentError("There must be at least one run."))
    dims, names = checkSets(multiExpr), multiExpr.names
    W = _multi_weights(multiWeights, multiExpr)
    nets = _networks(networkOptions, names)
    seed = something(randomSeed, Int(_random_seed()))
    genes = checkSoftPower ? r_sample(RRNG(seed), dims.nGenes, min(nPowerCheckSamples, dims.nGenes)) : Int[]
    function meanAdjacency(s, rows)
        o, c = nets[s], nets[s].correlationOptions
        A = adjacency(Matrix{Float64}(multiExpr[s].data[rows, genes]); power=o.power, type=o.networkType, corFnc=c.corFnc,
            corOptions=c.corOptions, weights=W === nothing || c.corFnc == "bicor" ? nothing : W[s][rows, genes])
        mean(_lower_triangle(A))
    end
    reference = checkSoftPower ? [meanAdjacency(s, 1:n) for (s, n) in enumerate(dims.nSamples)] : Float64[]
    results = NamedTuple[]
    for run in startRunIndex:endRunIndex
        verbose > 0 && println("  "^indent, "Working on run ", run, " ..")
        rng = RRNG(seed + 2run + 1)
        sampled = run > startRunIndex || skipUnsampledCalculation
        samples = [sampled ? r_sample(rng, n, trunc(Int, n * fraction); replace=replace) : collect(1:n) for n in dims.nSamples]
        powers = map(eachindex(nets)) do s
            checkSoftPower || return nets[s].power
            power = nets[s].power * log(reference[s]) / log(meanAdjacency(s, samples[s]))
            isfinite(power) ? power : nets[s].power
        end
        mods = hierarchicalConsensusModules(mtd_subset(multiExpr; rowIndex=samples); consensusTree, randomSeed=rng,
            multiWeights=W === nothing ? nothing : MultiData([w[r, :] for (w, r) in zip(W, samples)]; names),
            networkOptions=MultiData([DataSet(_with_power(o, x)) for (o, x) in zip(nets, powers)], names),
            consensusTOMFilePattern=Base.replace(consensusTOMFilePattern, "%r" => run),
            individualTOMFileNames=Base.replace(individualTOMFilePattern, "%r" => run), keepConsensusTOM=keepConsensusTOMs,
            verbose=verbose - 2, indent=indent + 2, kwargs...)
        push!(results, (mods=mods, samples=samples, powers=powers))
        saveRunningResults && Serialization.serialize(runningResultsFile, results)
    end
    results
end
