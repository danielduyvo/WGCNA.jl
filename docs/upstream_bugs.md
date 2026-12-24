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

15 and 16 belong to Bioconductor `impute`, not WGCNA. 16 affects real data: any input over
`maxp` (1500) rows can come back with zeros in place of missing values.

## Julia port handling

For 1 and 2, Julia implements the intended semantics (`matrixToNetwork`,
`softConnectivity_fromSimilarity`) and documents the divergence; oracle
references for M8 are generated with corrected R snippets.
