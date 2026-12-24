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
       rowQuantileC_type7
export cor, bicor, corAndPvalue, bicorAndPvalue
export adjacency, TOMsimilarity, TOMdist
export dist
export hclust, cutree, HclustResult
export cutreeDynamic, cutreeDynamicTree, cutree_hybrid
export standardColors, normalizeLabels, labels2colors, moduleNumber,
       cutreeStatic, cutreeStaticColor, moduleColor_getMEprefix
export moduleEigengenes, ModuleEigengenes
export removeGreyME, orderMEs, consensusOrderMEs, consensusMEDissimilarity
export bicovWeights, bicovWeightsFromFactors, bicovWeightFactors
export removePrincipalComponents, qvalue, impute_knn
export RRNG, r_runif, r_sample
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
export pmean, pmean_fromlist, pquantile, pquantile_fromlist, pmedian, minWhichMin

import LinearAlgebra: mul!, BlasInt, svd, norm, lu, inv, opnorm, qr, issuccess,
                      SingularException, cholesky, Symmetric, dot
import Statistics: mean, cov, median, var
import Printf
import Printf: @sprintf
import Random: Xoshiro
import SpecialFunctions: beta_inc, gamma_inc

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
include("correlation.jl")
include("corcross.jl")
include("corandpvalue.jl")
include("bicovweights.jl")
include("removepc.jl")
include("qvalue.jl")
include("standardscreening.jl")
include("truetrait.jl")
include("empiricalbayeslm.jl")
include("nearestcentroid.jl")
include("votinglinear.jl")
include("network.jl")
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
include("multidata.jl")
include("rgcolors.jl")
include("matchlabels.jl")
include("crosscor.jl")
include("connectivity.jl")
include("export.jl")
include("merge.jl")

end # module WGCNA