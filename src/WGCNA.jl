"""
    WGCNA

Weighted Gene Co-Expression Network Analysis for Julia — a port of the R package
WGCNA (Langfelder & Horvath 2008; Langfelder et al. 2008), written against the
version 1.74 sources vendored in this repository.

Design contract:

- **Equivalence.** Deterministic kernels reproduce R/WGCNA values to full Float64
  precision where the C reference is exact, and to `1e-10` relative error where it
  is not. RNG-consuming stages are deterministic given a seed.
- **Complexity-aware.** Every high-level operation states its time/space
  complexity, and napkin-math runtime estimates are compared against measurements
  in both R and Julia.

Source of truth for kernel semantics: `src/corFunctions-utils.c` (`prepareColCor`,
`prepareColBicor`, `basic2variableCorrelation`) and `src/pivot.c`.
"""
module WGCNA

export quantile_type7, quantile_type1, median_type7, colQuantileC_type7,
       rowQuantileC_type7, colQuantileC, rowQuantileC
export cor, bicor, cor1, corFast, corAndPvalue, bicorAndPvalue
export adjacency, TOMsimilarity, TOMdist
export dist
export WGCNAnThreads, allowWGCNAThreads, enableWGCNAThreads, disableWGCNAThreads
export allocateJobs, blockSize
export hclust, cutree, HclustResult
export cutreeDynamic, cutreeDynamicTree, cutree_hybrid
export standardColors, normalizeLabels, labels2colors, moduleNumber,
       cutreeStatic, cutreeStaticColor, moduleColor_getMEprefix
export moduleEigengenes, ModuleEigengenes
export removeGreyME, orderMEs, consensusOrderMEs, consensusMEDissimilarity
export modifiedBisquareWeights, bicovWeights, bicovWeightsFromFactors, bicovWeightFactors
export removePrincipalComponents, qvalue, impute_knn
export RRNG, r_runif, r_sample, r_rnorm, r_rexp, normalize_quantiles
export standardScreeningBinaryTrait, TrueTrait
export empiricalBayesLM, nearestCentroidPredictor, votingLinearPredictor
export alignedFirstPC, branchEigengeneDissim, branchEigengeneSimilarity
export rgcolors_func
export matchLabels, overlapTable
export matrixToNetwork, checkSimilarity, checkAdjMat
export adjacency_fromSimilarity, softConnectivity, softConnectivity_fromSimilarity
export intramodularConnectivity, intramodularConnectivity_fromExpr, signedKME
export scaleFreeFitIndex
export pickHardThreshold, pickHardThreshold_fromSimilarity
export pickSoftThreshold, pickSoftThreshold_fromSimilarity
export selectBranch, reflectBranch, swapTwoBranches
export chooseOneHubInEachModule, chooseTopHubInEachModule, orderBranchesUsingHubGenes
export exportNetworkToVisANT, exportNetworkToCytoscape
export overlapTableUsingKME, collapseRows, collapseRowsUsingKME
export MultiData, DataSet, multiData, list2multiData, multiData2list
export checkSets, nSets, isMultiData, fixDataStructure, keepCommonProbes
export mtd_apply, mtd_applyToSubset, mtd_mapply, mtd_simplify, mtd_subset, mtd_rbindSelf,
       mtd_setAttr, mtd_setColnames, mtd_colnames
export pmean, pmean_fromlist, pmean_fromList, pquantile, pquantile_fromlist, pquantile_fromList,
       pmedian, minWhichMin, pminWhich_fromList
export goodGenes, goodSamples, goodSamplesGenes, goodGenesMS, goodSamplesMS, goodSamplesGenesMS
export nPresent, stdErr, corPvalueFisher, corPvalueStudent, collectGarbage
export replaceMissing, imputeByModule, vectorizeMatrix, lowerTri2matrix, transposeBigData, signifNumeric
export spaste, prepComma, prependZeros, prependZeros_int, multiUnion, multiIntersect
export multiGSub, multiSub, multiGrep, multiGrepl, shortenStrings, initProgInd, updateProgInd
export simulateEigengeneNetwork, simulateModule, simulateSmallLayer, simulateDatExpr,
       simulateMultiExpr, simulateDatExpr5Modules
export signumAdjacencyFunction, sigmoidAdjacencyFunction, unsignedAdjacency, GTOMdist, vectorTOM, subsetTOM,
       TOMsimilarityFromExpr, clusterCoef, nearestNeighborConnectivity, nearestNeighborConnectivityMS
export multiSetMEs, mergeCloseModules, dynamicMergeCut, moduleMergeUsingKME, propVarExplained, addTraitToMEs,
       multiData_eigengeneSignificance, hubGeneSignificance, alignExpr
export branchSplit, branchSplit_dissim, branchSplitFromStabilityLabels, mtd_branchEigengeneDissim,
       branchSplitFromStabilityLabels_prediction, branchSplitFromStabilityLabels_individualFraction
export projectiveKMeans, sizeRestrictedClusterMerge, consensusProjectiveKMeans
export blockwiseModules, recutBlockwiseTrees, blockwiseIndividualTOMs, sampledBlockwiseModules
export BlockwiseData, newBlockwiseData, mergeBlockwiseData, addBlockToBlockwiseData, readBlockFile,
       BD_actualFileNames, BD_nBlocks, BD_blockLengths, BD_getMetaData, BD_getData, BD_checkAndDeleteFiles

export newConsensusOptions, newConsensusTree, consensusTreeInputs, newCorrelationOptions, newNetworkOptions,
       newBlockInformation, ConsensusOptions, ConsensusTree, CorrelationOptions, NetworkOptions
export consensusCalculation, hierarchicalConsensusCalculation, simpleConsensusCalculation,
       simpleHierarchicalConsensusCalculation, individualTOMs, hierarchicalConsensusTOM, consensusTOM, consensusDissTOMandTree
export blockwiseConsensusModules, recutConsensusTrees, hierarchicalConsensusModules, sampledHierarchicalConsensusModules,
       pruneConsensusModules, pruneAndMergeConsensusModules, hierarchicalMergeCloseModules,
       hierarchicalConsensusMEDissimilarity, orderMEsByHierarchicalConsensus, hierarchicalBranchEigengeneDissim
export consensusKME, hierarchicalConsensusKME, rankPvalue, qvalue_restricted, consensusRepresentatives,
       selectFewestConsensusMissing

export modulePreservation, coClustering, coClustering_permutationTest, randIndex, accuracyMeasures
export correlationPreservation, setCorrelationPreservation, preservationNetworkConnectivity
export coxRegressionResiduals, standardScreeningCensoredTime, standardScreeningNumericTrait, metaZfunction, metaAnalysis,
       corPredictionSuccess, relativeCorPredictionSuccess
export networkScreening, networkScreeningGS, automaticNetworkScreening, automaticNetworkScreeningGS
export conformityDecomposition, networkConcepts, fundamentalNetworkConcepts, conformityBasedNetworkConcepts
export mutualInfoAdjacency, AFcorMI
export adjacency_polyReg, adjacency_splineReg, populationMeansInAdmixture, proportionsInAdmixture
export Factor, binarizeCategoricalVariable, binarizeCategoricalColumns, binarizeCategoricalColumns_forRegression,
       binarizeCategoricalColumns_forPlots, binarizeCategoricalColumns_pairwise, convertNumericColumnsToNumeric,
       factorizeNonNumericColumns
export userListEnrichment, returnGeneSetsAsList, GOenrichmentAnalysis
export WGCNAPlot, plotFigure, savePlot, sizeGrWindow, displayColors, addErrorBars, addGrid, addGuideLines, labelPoints, formatLabels
export numbers2colors, greenBlackRed, greenWhiteRed, redWhiteGreen, blueWhiteRed
export plotDendroAndColors, plotColorUnderTree, plotOrderedColors, plotClusterTreeSamples, TOMplot, plotNetworkHeatmap, labeledHeatmap,
       labeledHeatmap_multiPage, labeledBarplot, plotEigengeneNetworks, plotMEpairs, plotCor, plotMat
export scaleFreePlot, plotModuleSignificance, verboseScatterplot, verboseBoxplot, verboseBarplot, verboseIplot, stratifiedBarplot,
       plotMultiHist, kMEcomparisonScatterplot, interpolationPlots

import LinearAlgebra
import Mmap
import Serialization
import LinearAlgebra: mul!, BlasInt, svd, norm, lu, inv, opnorm, qr, issuccess,
                      SingularException, cholesky, Symmetric, dot
import Statistics: mean, cov, median, var
import Printf
import Printf: @sprintf
import Random: Xoshiro
import SpecialFunctions: digamma, beta_inc, gamma_inc, erfc, logerfc, logfactorial

include("rng.jl")
include("rrandom.jl")
include("rnumeric.jl")
include("imputeknn.jl")
include("smoothspline.jl")
include("pretty.jl")
include("scalefree.jl")
include("pickhard.jl")
include("picksoft.jl")
include("quantile.jl")
include("threads.jl")
include("textutils.jl")
include("smallutils.jl")
include("normquantiles.jl")
include("correlation.jl")
include("corandpvalue.jl")
include("bicovweights.jl")
include("removepc.jl")
include("qvalue.jl")
include("standardscreening.jl")
include("truetrait.jl")
include("empiricalbayeslm.jl")
include("nearestcentroid.jl")
include("votinglinear.jl")
include("multidata.jl")
include("goodgenes.jl")
include("network.jl")
include("networkvariants.jl")
include("distances.jl")
include("hclust.jl")
include("dendrogram.jl")
include("treecut.jl")
include("stdcolors.jl")
include("modulecolor.jl")
include("moduleeigengenes.jl")
include("moduleorder.jl")
include("consensusme.jl")
include("branchsplit.jl")
include("rgcolors.jl")
include("graphics.jl")
include("colors.jl")
include("matchlabels.jl")
include("crosscor.jl")
include("connectivity.jl")
include("export.jl")
include("merge.jl")
include("mergemodules.jl")
include("simulate.jl")
include("blockdata.jl")
include("projectivekmeans.jl")
include("blockwise.jl")
include("consensus.jl")
include("consensusmodules.jl")
include("consensuskme.jl")
include("preservation.jl")
include("clustercomparison.jl")
include("categorical.jl")
include("coxph.jl")
include("screening.jl")
include("networkconcepts.jl")
include("regressionadjacency.jl")
include("mutualinfo.jl")
include("admixture.jl")
include("genesets.jl")
include("plots.jl")

# Compile the main workflow with the package, so that its first call in a session is quicker.
let X = [sin(i * j) + sin(i * (j % 5)) for i in 1:16, j in 1:60]
    if ccall(:jl_generating_output, Cint, ()) == 1
        blockwiseModules(X; minModuleSize=5, networkType="signed")
    end
end

end # module WGCNA