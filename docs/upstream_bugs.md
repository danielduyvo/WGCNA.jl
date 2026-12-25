# Known upstream bugs (WGCNA 1.74) — candidates for PRs

Discovered while porting M8 in worktree `m8`. The vendored `WGCNA_R/` is
byte-identical to the CRAN 1.74 tarball, so these are upstream bugs.

## 1. `matrixToNetwork` (`R/Functions-fromSimilarity.R`)

```r
nd = 0
x = try({nd = dim(mat)});
if (inherits(x, 'try-error') | (nd != 2)) stop(...)
```

`nd` becomes `dim(mat)` (length-2 vector), so `nd != 2` is a length-2 logical
vector and the `if` condition has length != 1, which errors for every 2-D
input. Intended test: `length(nd) != 2`.

**Fix:** `if (inherits(x, 'try-error') || length(nd) != 2)`.

Behind it is a second bug: `sm = match.arg(symmetrizeMethod)` is text but is compared with 1 and 2, so with
only the first fix every method takes the maximum. **Fix:** compare with "average" and "min".

## 2. `softConnectivity.fromSimilarity` (`R/Functions-fromSimilarity.R`)

Delegates to `softConnectivity(..., corFnc = "I", ...)`, which calls
`adjacency(..., corFnc = "I", selectCols = index1, ...)`. For non-null
`selectCols`, `adjacency` runs `match.fun("I")` and then
`I(datExpr, datExpr[, selectCols])`, but R's `I()` does not accept a second
argument, so it errors. Intended behaviour is an identity transform of the
similarity matrix.

**Fix:** handle `corFnc == "I"` in `adjacency` by returning the
(type-transformed) similarity directly, or special-case it in
`softConnectivity.fromSimilarity`.

## Found in Phase 0 (2026-12-24)

"Same" means Julia returns R's answer; "intended" means R errors, or the result cannot be
what was meant, and Julia does what the code was for.

| # | Where | Problem | Julia |
|---|---|---|---|
| 3 | `selectBranch` | when `g1` is itself a leaf joined directly to `g2`'s branch, returns the *other* branch | same |
| 4 | `selectBranch`, `swapTwoBranches` | look up the join by its height, so tied heights break them | intended |
| 5 | `orderBranchesUsingHubGenes` | errors when no swap is accepted (`colnames` on `NULL`) | empty log |
| 6 | `orderBranchesUsingHubGenes` | with two hub genes, `diag(scalar)` builds an identity matrix, so the score is `floor(adj)` | same |
| 7 | `chooseTopHubInEachModule` | errors on a single-gene module | returns the gene |
| 8 | `chooseOneHubInEachModule` | `sample(inMod, 1)` on one index samples from `1:inMod` | intended |
| 9 | `nearestCentroidPredictor` | `returnFactor=TRUE` and `useQuantile` without `xtest` always error | not offered; works |
| 10 | `nearestCentroidPredictor` | with `scaleFeatureMean=FALSE`, test data are scaled by `sqrt(sum(x^2))/(n-1)`, training data by the root mean square | same |
| 11 | `votingLinearPredictor` | every vector `priorWeights` is rejected | intended |
| 12 | `votingLinearPredictor` | `variableImportance` is filled in the wrong order with several traits | intended |
| 13 | `empiricalBayesLM` | `beta.all[varYZero] = 0` indexes a matrix linearly, corrupting unrelated coefficients when a column is constant | intended |
| 14 | `TrueTrait` | `addLinearModel=TRUE` errors without `datXtest` | works |
| 15 | `impute:::mean.miss` | `x[imiss] <- 0` with an integer 0/1 mask zeroes `x[1,1]`, shifting the first column's mean | same |
| 16 | `impute:::knnimp.split` | missing values count as 0 when clustering, and stay 0 in clusters of `k` rows or fewer | same |

### Found in Phase 1 (2026-12-24)

| # | Where | Problem | Julia |
|---|---|---|---|
| 17 | `impute:::knnimp` (Fortran) | with `k` or fewer rows, unused neighbour slots hold index 0, so it reads outside `x` and averages in unrelated values (the last row's entry in the previous column) | intended: every other row is a neighbour |
| 18 | `imputeByModule` | calls `impute.knn` with the default `k=10`, so modules of 10 genes or fewer hit 17. `moduleEigengenes` caps `k`, but by all genes of the module, so 17 still happens if genes with over half their values missing leave too few | intended |
| 19 | `corFast` | passes `quick` and `nThreads` positionally into `weights.x`, `weights.y`; always errors | intended |
| 20 | `mtd.applyToSubset` | uses the function `nSets` where a number is needed; always errors | intended |
| 21 | `goodGenes` | with weights, `colWeightedVars` applies the first gene's weights to every gene | same |
| 22 | `goodGenesMS` | compares the number of present samples with `minNGenes`, not `minNSamples` | same |
| 23 | `corPvalueFisher` | `twoSided=FALSE` gives small p-values for negative correlations; its comment says positive | same |
| 24 | `mtd.subset` | column names are matched in the first set only and the positions reused, so sets with differently ordered columns return the wrong genes | same, documented; `permissive=true` matches per set |
| 25 | `mtd.subset` | `invert=TRUE` without `colIndex` errors | intended |
| 26 | `keepCommonProbes` | errors on a single set | returns it |
| 27 | `bicor` | `robustX=FALSE` without `y` drops `quick` and `cosine` | same |
| 28 | `modifiedBisquareWeights` | a one-sample group is judged by a quantile across genes instead of per gene | same |

### Found in Phase 2 (2026-12-24)

| # | Where | Problem | Julia |
|---|---|---|---|
| 29 | `TOMsimilarityFromExpr` (C `adjacency`) | `replaceMissingAdjacencies=TRUE` tests an error code that is never set, so nothing is replaced and one constant gene makes the whole TOM `NA` (except on signed hybrid networks) | intended |
| 30 | `TOMsimilarityFromExpr` | `TOMType` `"signed 2"` and `"signed Nowick 2"` on an unsigned network drop the correlation sign that `"signed"` and `"signed Nowick"` keep, so they equal `"unsigned 2"` | same, documented |
| 31 | `TOMsimilarityFromExpr` | `weights` are silently ignored for `corType="bicor"` | same, documented |
| 32 | `moduleMergeUsingKME` | `threshNumber` drops the names used to look up cutoffs, so no modules are ever merged | same, with a warning |
| 33 | `moduleMergeUsingKME` | a merge needs genes of at least two other modules above the cutoff (`length(modPercent)>1`), so two modules never merge | same, documented |
| 34 | `moduleMergeUsingKME` | errors when only one module is given | works |
| 35 | `multiSetMEs`, `mergeCloseModules` | any `useSets` that omits a set errors | intended |
| 36 | `multiSetMEs` | with `useGenes`, colors of failed modules are written to the wrong genes | intended |
| 37 | `mergeCloseModules` | `equalizeQuantiles=TRUE` always errors | intended |
| 38 | `simulateMultiExpr` | `geneMeans` is checked, then ignored | intended |
| 39 | `simulateModule` | near-module genes are never negatively correlated: the sign multiplies only their noise | same |
| 40 | `simulateModule` | `propNegativeCor=0` errors unless `signed=TRUE`; so does `nGenes=0` | works |
| 41 | `simulateDatExpr5Modules` | errors when the rounded module sizes do not add up to `nGenes` (17 of the 41 values from 20 to 60 with tripled default proportions) | grey takes the rest |
| 42 | `simulateEigengeneNetwork` | never returns when `causeMat` has a cycle reachable from the anchors | error |
| 43 | `simulateEigengeneNetwork` | `1:HighestLevel` runs over 1, 0 when the anchors have no children | same |
| 44 | `vectorTOM` | errors for a single vector, and when the last block holds one gene | works |
| 45 | `branchSplit.dissim` | errors when a single gene is selected | works |

### Found in Phase 3 (2026-12-24)

| # | Where | Problem | Julia |
|---|---|---|---|
| 46 | `blockwiseModules`, `recutBlockwiseTrees` | a reassigned gene gets the *column number* of its best eigengene as label; once a module has been deleted that is another module's label, or none's | same, documented |
| 47 | `recutBlockwiseTrees` | labels go to the wrong genes when `goodGenes` leaves any out (238 of 240 labels changed in a test) | intended |
| 48 | `recutBlockwiseTrees` | never returns if tree cutting fails, or eigengenes fail with `trapErrors=TRUE`: `next` skips the block counter | continues |
| 49 | `recutBlockwiseTrees` | merges modules by Pearson correlation for `corType="bicor"` too | same, documented |
| 50 | `blockwiseModules` | `weights` are not split by block: errors with more than one block | intended |
| 51 | `blockwiseModules` | `stabilityLabels` are not matched to blocks or to the genes kept, so other genes' labels are used | intended |
| 52 | `blockwiseModules` | `useBranchSplit=TRUE` overwrites the stability criterion | both apply |
| 53 | `blockwiseModules` | `stabilityLabels` without `minStabilityDissim` leaves every gene unassigned, with a warning | error |
| 54 | `blockwiseModules` | errors when a block has one gene | gene stays unassigned |
| 55 | `projectiveKMeans`, `consensusProjectiveKMeans` | `rank(changedKeep)` should be `match(changedKeep, keep)`: after a move the first few centers are recomputed instead of the changed ones | same, documented |
| 56 | `projectiveKMeans` | the result leaves out genes removed by `checkData`, so it does not line up with the input | full length, 0 for removed genes |
| 57 | `projectiveKMeans` | stopping at `maxIterations` merges by outdated sizes, or errors if a cluster has emptied | current sizes |
| 58 | `projectiveKMeans` | errors with fewer than 20 genes by default (no centers) | one center |
| 59 | `sizeRestrictedClusterMerge` | errors when no cluster is below `maxSize` | returned unchanged |
| 60 | `consensusProjectiveKMeans` | once a cluster is full, a wrong index keeps later small clusters from merging | same, documented |
| 61 | `consensusProjectiveKMeans` | `impute.knn` reseeds R's random stream, so `randomSeed` has no effect with missing data | same, documented |
| 62 | `blockwiseIndividualTOMs` | a plain matrix is documented but errors | works |
| 63 | `sampledBlockwiseModules` | errors with fewer than `nPowerCheckSamples` (2000) genes | uses all genes |
| 64 | `sampledBlockwiseModules` | blocks are drawn with `set.seed(NULL)`, so runs with several blocks cannot be repeated | seeded |

### Found in Phase 4 (2026-12-24)

| # | Where | Problem | Julia |
|---|---|---|---|
| 65 | `consensusCalculation`, `hierarchicalConsensusCalculation` | `getCalibrationSamples=TRUE` errors | works |
| 66 | `hierarchicalConsensusCalculation` | saving the results of nested trees without `analysisName` errors | trees are named by position |
| 67 | `hierarchicalConsensusCalculation` | `useBlocks` is ignored: all blocks come back | intended |
| 68 | `consensusCalculation` | `useBlocks` keeps the attributes and metadata of the first blocks | intended |
| 69 | `consensusCalculation` | with `useMean=TRUE`, `originCount` counts missing entries as if they were 0 | missing entries are not counted |
| 70 | `simpleConsensusCalculation` | `useMean=TRUE` always errors, and so do pruning, merging and eigengene dissimilarities for trees that use a mean | intended |
| 71 | `hierarchicalConsensusTOM`, `individualTOMs`, `hierarchicalConsensusModules` | genes are split into blocks after `set.seed(NULL)`, so results with several automatic blocks differ from run to run whatever `randomSeed` says | seeded |
| 72 | `consensusTOM` | `useIndivTOMSubset` errors | works |
| 73 | `consensusDissTOMandTree` | errors with fewer than 201 genes, or one set | works |
| 74 | `blockwiseConsensusModules`, `recutConsensusTrees` | reassignment compares lower instead of upper tails, so no gene ever moves unless `reassignThresholdPS` exceeds 1 | same, documented |
| 75 | `blockwiseConsensusModules`, `recutConsensusTrees` | errors when exactly one gene of a module scores better elsewhere (`drop=FALSE` is missing), at any threshold | works |
| 76 | `blockwiseConsensusModules` | errors if block labels are not 1 to n | works |
| 77 | `blockwiseConsensusModules` | `getNetworkCalibrationSamples=TRUE` errors with two or more blocks | works |
| 78 | `blockwiseConsensusModules` | `originCount` is that of the last block | all blocks |
| 79 | `blockwiseConsensusModules` | `saveIndividualTOMs=TRUE` (the default) saves files and then deletes them | files are kept if asked for; default `false` |
| 80 | `blockwiseConsensusModules` | `stabilityLabels` are not matched to blocks, so other genes' labels are used | intended |
| 81 | `blockwiseConsensusModules` | `equalizeQuantilesForModuleMerging=TRUE` prevents all merging, because of 37 | intended |
| 82 | `blockwiseConsensusModules`, `recutConsensusTrees` | modules are merged by Pearson correlation for `corType="bicor"` too | same, documented |
| 83 | `recutConsensusTrees` | never returns when a block has no modules | continues |
| 84 | `recutConsensusTrees` | labels go to the wrong genes when `goodGenes` leaves any out | intended |
| 85 | `hierarchicalConsensusModules` | removed genes get the labels of other genes | 0 |
| 86 | `orderMEsByHierarchicalConsensus`, `hierarchicalMergeCloseModules` | with a grey eigengene, the result keeps it among the others and loses a real module | grey last, none lost |
| 87 | `pruneConsensusModules` | with color labels, the wrong modules are pruned and "0" is written into the result | intended |
| 88 | `pruneConsensusModules`, `hierarchicalConsensusMEDissimilarity` | `grepl("signed", type)` is true for "unsigned" as well, so correlations are never made absolute | same, documented |
| 89 | `branchEigengeneSimilarity` with `networkOptions` | similarity is absolute for every network type | same, documented |
| 90 | `rankPvalue` | with `calculateQvalue=FALSE`, the names of the rank columns lack "Rank" | names always have it |
| 91 | `consensusKME` | errors for one set with rank p-values; with one module, column names come out as `.b.2` | works |
| 92 | `consensusKME`, `hierarchicalConsensusKME` | if the correlation function returns no `nObs`, missing values are counted instead of present ones | intended |
| 93 | `hierarchicalConsensusKME` | errors with default options (`includeWeightTypeInColnames=TRUE`) and with two weight types | works |
| 94 | `hierarchicalConsensusKME` | rank p-values use equal weights whatever `reportWeightType` says | requested weights |
| 95 | `consensusRepresentatives` | errors unless `robust` is given in `statisticFncArguments` | `robust=false` |
| 96 | `consensusRepresentatives` | `varSelected` holds column names, not a logical vector | logical, as documented |
| 97 | `selectFewestConsensusMissing` | columns without a group are kept or not depending on how they lack one, and always kept if no data are missing | never kept |
| 98 | `selectFewestConsensusMissing`, `consensusRepresentatives` | errors if `colID` names a column that is not in the data | ignored |
| 99 | `modulePreservation` | `dataIsExpr=FALSE` errors ("object 'weightsRef' not found") unless some module exceeds `maxModuleSize` | works |
| 100 | `modulePreservation` | `useInterpolation=TRUE` errors whenever interpolation is needed: undefined `adjacency1`, then `apply` on a vector | works |
| 101 | `modulePreservation` | with `multiWeights` and genes without a label, weights go to the wrong genes, silently | intended |
| 102 | `modulePreservation` | permuted accuracy statistics compare the reference labels with a shuffled copy of themselves, not with the test labels, so `Z.accuracy`, `Z.minusLogFisherP` and `Z.coClustering` have the wrong null distribution | same, documented |
| 103 | `modulePreservation` | when a module exceeds `maxModuleSize`, the permuted test data are drawn from the first genes, not the ones kept | same, noted in the source |
| 104 | `modulePreservation` | separability should use absolute eigengene correlations in unsigned networks, but tests for a network type that never occurs | same, documented |
| 105 | `modulePreservation` | connectivities, clustering coefficients and maximum adjacency ratios add the unit diagonal and subtract it again; in small modules with small adjacencies few or no correct digits remain, which can change Z of the adjacency ratios visibly (-5.2 for -9.5 in one test with 4 permutations). With the diagonal set to 0 instead, R agrees with Julia | no cancellation |
| 106 | `modulePreservation` | errors if a module carries the gold label (color "gold"), if the reference has a single module, or if two sets share no genes | clear error; the other two skip that pair |
| 107 | `modulePreservation` | interpolation leaves out the grey and gold modules only if labels are numeric | always |
| 108 | `coClustering`, `coClustering.permutationTest` | error if the test clustering has one cluster besides the unassigned | works |
| 109 | `accuracyMeasures` | "MedianAbsoluteError" is the median squared error; rows of a table are taken to be in the order of its columns, whatever their names | same, documented |
| 110 | `preservationNetworkConnectivity` | errors if the last block has one gene | works |
| 111 | `preservationNetworkConnectivity` | hyperbolic measures are missing for a gene with an adjacency of 0 in both sets, so for practically all genes of signed hybrid networks | same, documented |
| 112 | `signedKME` | `MEWeights` are ignored, or an error if `exprWeights` are given too | used |
| 113 | `cor`, `bicor` | a constant column gives `NA`, 0 or noise near 1e-9, depending on how the mean of the repeated value rounds (0.1 four times: 0; twenty times: `NA`) | same quirk, but not always for the same columns |
| 114 | `standardScreeningCensoredTime` | fails if `event` is coded 1/2, which `Surv` accepts: the deviance residuals use the code as it is | both codings work |
| 115 | `standardScreeningCensoredTime` | `dichotomizationResults` fails if the expression has missing values | works |
| 116 | `standardScreeningCensoredTime` | `MinimumDichotPvalue` is `Inf` for a gene whose splits are all constant | `NaN` |
| 117 | `metaAnalysis` | a set where a gene has no statistic still counts in the denominator of the combined Z, which shrinks it | same, documented |
| 118 | `networkScreening` | p-values below about 1e-16 are returned as 0 | accurate |
| 119 | `networkScreening` | fails if a block has a single eigengene | works |
| 120 | `networkScreeningGS`, `automaticNetworkScreeningGS` | fail with one eigengene, or a block of one | work |
| 121 | `automaticNetworkScreening` | `...` is ignored | no such argument |
| 122 | `networkConcepts` | `VarExplained` holds the average expression, not the variance explained | proportion of variance explained |
| 123 | `conformityDecomposition` | fails if `Cl` has a single module (`Factorizability` not found) | works |
| 124 | `conformityDecomposition`, `conformityBasedNetworkConcepts` | fail for a network, or a module, without connections | `NaN` |
| 125 | `adjacency.polyReg`, `adjacency.splineReg` | the check for enough samples compares missing samples with the number of genes | checks samples |
| 126 | `adjacency.polyReg` | fails if a gene has no more distinct values than `degree` | works |
| 127 | `adjacency.splineReg` | fails if all knots fall on one boundary | works |
| 128 | `populationMeansInAdmixture` | centres only the last cell type, and fails if that column has missing values | centres the same column; missing values are skipped |
| 129 | `proportionsInAdmixture` | `data.frame` alters gene names such as `HLA-A`, so these markers are dropped silently | matched |
| 130 | `proportionsInAdmixture` | fails if a marker is listed twice, or with one cell type | works; the first row counts |
| 131 | `binarizeCategoricalVariable` | fails for one level with both kinds of indicator (subscript), and if no level is left while the first is dropped (negative `ncol`) | work |
| 132 | `convertNumericColumnsToNumeric` | `naStrings` is ignored | used |
| 133 | `userListEnrichment` | fails if no gene is in any list | empty result |
| 134 | `addGuideLines` | with more lines than leaves (the default is 50 lines), index 0 is dropped, so heights go to the wrong lines; `lty` is ignored | right heights; `lty` used |
| 135 | `formatLabels` | empty labels are dropped, so the result is shorter than the input; `capitalMultiplier` is ignored | kept; ignored too |
| 136 | `labeledHeatmap` | `ySymbols` on the right are placed at the left edge, and `xSymbols` at the top on the colors | placed outside |
| 137 | `labeledHeatmap` | with `showRows`, `bg.lab.y` colors the wrong rows; with `xLabelsAngle=0`, `bg.lab.x` divides by `tan(0)` and nothing is filled | right rows; filled |
| 138 | `labeledHeatmap` | a `verticalSeparator.x` of 0 shifts the color, type, width and extent of the other separators by one line | own style each |
| 139 | `plotOrderedColors`, `plotDendroAndColors` | a missing `rowText` hides the start of the next run of labels, which moves a label to a shorter run | longest run |
| 140 | `plotClusterTreeSamples` | `dendroLabels` is ignored when `y` is given | used |
| 141 | `plotEigengeneNetworks` | with `excludeGrey=FALSE`, the filter of modules is also applied to the samples of the trees, so with k eigengenes about every k-th sample is left out | all samples |
| 142 | `plotEigengeneNetworks` | `printPreservation` shows 0.05 as ".5" | ".05" |
| 143 | `verboseBarplot` | with `horiz=TRUE`, the limits, zero line and points go to the wrong axis | same plot, turned |
| 144 | `verboseBoxplot` | fails with one group, and with `addScatterplot` if a value is missing | works |
| 145 | `plotMEpairs` | fails if a value is missing | works |
| 146 | `kMEcomparisonScatterplot` | returns 0 on wrong input, and always writes a file | throws; writes if `fileName` is given |
| 147 | `labelPoints` | the vertical reach of label i uses the height of the other label, which matters for labels of several lines | same |
| 148 | `mutualInfoAdjacency` | `infotheo::discretize` adds 1 to the integer code of a missing value, so missing values form a bin of their own and genes missing in the same samples look related; with `discretizeColumns=FALSE` they are left out | left out in both cases |
| 149 | `mutualInfoAdjacency` | bins start at 2^31 at most and end at -2^31 at least, so columns beyond that get wrong bins; `NaN` or infinite values never return | right bins; `NaN` is missing, infinite throws |
| 150 | `mutualInfoAdjacency` | `"shrink"` overflows integers above 46,340 samples; the information of a constant column is `NaN` | works; `NaN` too |
| 151 | `mutualInfoAdjacency` | `"SG"` divides integers (`1/freq.size()`), so the prior weight behind the information is 0, unlike that of the entropies | same |
| 152 | `mutualInfoAdjacency` | with `discretizeColumns=FALSE`, fractions in rows with a missing value pass the check and are cut to whole numbers | throws |
| 153 | `softConnectivity` | the last gene is never calculated (`NA`) if the number of genes is one more than a multiple of `blockSize` | calculated |
| 154 | `matchLabels` | the search stops one short, so the least overlapping source module is never tried, even if it overlaps significantly | same, documented |
| 155 | `scaleFreeFitIndex`, `pickSoftThreshold` | `browser()` is called when a fit fails, which in a script runs the lines that follow as debugger input | `NaN` or an error |
| 156 | `moduleEigengenes`, `mergeCloseModules` | a gene with a missing label is taken into every module as a gene without data, which changes the eigengenes and can change which modules merge | left out |

15 to 17 belong to Bioconductor `impute`, and 148 to 152 to `infotheo`, not WGCNA. 16 affects real data: any input over
`maxp` (1500) rows can come back with zeros in place of missing values.

## Julia port handling

For 1 and 2, Julia implements the intended semantics (`matrixToNetwork`,
`softConnectivity_fromSimilarity`) and documents the divergence; oracle
references for M8 are generated with corrected R snippets.
