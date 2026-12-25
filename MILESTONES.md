# WGCNA.jl port — milestones

Reference for scope, status, and acceptance criteria of the R → Julia port.
Kept current as milestones land; the user commits, so this file is written but
not committed automatically.

## Goal

Port WGCNA from R to Julia. Three obligations, in order of priority:

1. **Correctness.** Every ported function is verified against the R oracle
   itself, not against a transcription of it. Outputs must match on values,
   on grouping, *and* on label/module numbering.
2. **Tests.** Each milestone ships the oracle-comparison harness and the
   generated reference corpus that makes the comparison a gate rather than a
   comment.
3. **Performance visibility.** For each high-level operation, predict the
   runtime from the algorithmic structure *before* benchmarking, then record the
   measurement next to the prediction. The pair says which kernels are worth
   optimizing and roughly what a fix could buy. The canonical record is
   [`docs/estimates.md`](docs/estimates.md); the harnesses are in
   `test/benchmark/`.

R is the specification, not a performance target. "Faster than R" is not
acceptance; "same output, sooner" is.

## Ground rules

- **R is the oracle.** WGCNA 1.74 / dynamicTreeCut 1.63.1 run in place to produce
  references; Julia is compared to those.
- **Exact where R is exact.** Module counts, partition membership, and module
  numbering must all match. Tolerances are used only where R itself is
  floating-point-loose, and they are stated in the comparator.
- **Divergences are deliberate, narrow, and written down.** A divergence must
  fail in the direction of *reporting a problem clearly*, never silently
  returning a different answer. Anything else is a bug.
- **Corpora are built to bite.** Each family is mutation-tested: a mutation that
  the corpus cannot detect is not coverage, and the mutation counts are recorded
  in `docs/estimates.md`.
- **Julia-native.** Scoped RNG helpers, explicit complexity notes, Makie.jl for
  plots, and no reliance on R-4.4-only syntax such as `%||%`.

## Current status (2026-12-25, all phases complete)

WGCNA 1.74 exports **274 functions**. `test/api.tsv` lists each with its state, and
`test/structure.jl` fails when a state stops matching the package, so these counts
come from a check. Update the manifest in the same change that ports a function.

| State | Count | Meaning |
|---|---|---|
| ported | 274 | defined and exported; argument gaps are listed below |
| throws | 0 | defined but not implemented |
| todo | 0 | not started |

The suite has 19,876 checks in three groups (see "Verification commands").

| Milestone | Scope | Status |
|---|---|---|
| M0 | RNG scoping, quantiles, harness, fixtures | done |
| M1 | `cor`, `bicor` | done, including `weights`, `cosine` and threads |
| M2 | `adjacency`, `TOMsimilarity`, `TOMdist` | done |
| M3 | `dist`, `hclust`, `cutree` | done; `centroid`/`median` ties differ |
| M4 | `cutreeDynamicTree`, `cutreeDynamic(method="hybrid")` | done |
| M5 | labels, colors, eigengenes, multiData | partial |
| M6 | eigengene comparison, branch ordering | done |
| M7 | p-values, trait screening, prediction | done, gated against R |
| M8 | hubs, connectivity, thresholds, export, `collapseRows` | done, gated against R |
| Phase 1 | shared foundations: random draws, multi-set tools, data filtering, text helpers | done, gated against R |
| Phase 2 | simulators, network variants, module merging, branch splits | done, gated against R |
| Phase 3 | blockwise modules, projective k-means, blockwise data | done, gated against R |
| Phase 4 | consensus overlaps, consensus and hierarchical modules, kME, representatives | done, gated against R |
| Phase 5 | module preservation, co-clustering, accuracy, preservation of eigengene networks | done, gated against R |
| Phase 6 | trait screening, meta-analysis, network concepts, regression adjacencies, admixture, categorical data, gene lists | done, gated against R |
| Phase 7 | plotting | done, drawings gated against R's PDFs; Makie renders them |
| Phase 8 | mutual information | done, gated against R |

### What Phase 0 repaired

Seventeen functions that crashed, were placeholders or gave wrong answers were rewritten
against R: `TrueTrait`, `standardScreeningBinaryTrait`, `nearestCentroidPredictor`,
`votingLinearPredictor`, `empiricalBayesLM`, `qvalue`, `chooseTopHubInEachModule`,
`chooseOneHubInEachModule`, `orderBranchesUsingHubGenes`, `selectBranch`,
`reflectBranch`, `swapTwoBranches`, `collapseRows`, `collapseRowsUsingKME`,
`overlapTableUsingKME`, `exportNetworkToVisANT`, `exportNetworkToCytoscape`.

The new oracles also exposed defects in functions the audit had called usable:

| Function | Was | Now |
|---|---|---|
| `cor`, `bicor` | a pair undefined after dropping missing values gave 0 | `NaN`, as in R |
| `bicor` | `pearsonFallback="all"` gave zeros; `robustX`/`robustY` ignored with missing data; two-matrix results could exceed 1 | follow the C code |
| `moduleEigengenes` | hub fallback divided by the signed sum, so mixed-sign modules were misscaled; `impute=true` threw on `NA` | matches R; uses `impute_knn` |
| `corAndPvalue` | p-values below about 1e-16 became 0 | the small tail is computed directly |
| `overlapTable` | overflowed at 400 genes | log-scale sum |
| `pickHardThreshold` | ignored `corFnc`; similarity input crashed or changed the caller's matrix | rewritten |

Phase 1 found one more: `cor` crashed on about half of all constant columns whose value is
inexact in binary (0.1, say), because a variance rounding below zero reached `sqrt`. It now
gives `NaN`, as R does.

Phase 2 found another: `moduleEigengenes` sorted numeric labels as text, so with labels of 10
or more its columns came out as 0, 1, 10, 11, 2 instead of 0, 1, 2, 10, 11. The eigengenes
were right and `levels` named them correctly, but the order differed from R's.

Phase 3 found two more:

- `cutreeDynamic(method="hybrid")` limited the assignment of leftover genes by the cut height
  after lowering it to the top of the tree; R uses the height as given. When the whole tree
  is below the cut, some genes stayed unassigned that R assigns.
- `alignedFirstPC` gave `NaN` for data with missing values instead of R's weighted mean.

Phase 4 found one: `corAndPvalue` crashed if some pair had fewer than two complete samples. It
now gives `NaN`, as R does.

Phase 5 found one: `signedKME` accepted `exprWeights` and `MEWeights` without using them.

Correction to the previous revision: it faulted `selectBranch` and `swapTwoBranches` for
failing on unlabelled trees. R refuses those too. The real defect was on labelled trees.

### Known gaps in ported functions

- `cor`: `use` takes `"all.obs"` and `"pairwise.complete.obs"`; R's `"complete.obs"`, `"everything"` and
  `"na.or.complete"` throw. Only Pearson. R passes `method="spearman"`/`"kendall"` to `stats::cor`; Julia has no
  `method` argument.
- `multiGSub` throws on patterns that match the empty string (other than `^` and `$`), and
  R's `perl`/`useBytes` options are not offered. `signifNumeric` takes `fnc="signif"` or a function.
- `votingLinearPredictor`: survival responses throw.
- `nearestCentroidPredictor`: no `returnFactor`, which always errors in R.
- `empiricalBayesLM`: no `initialFitFunction`; covariates must be numeric.
- `moduleMergeUsingKME` never merges when `threshNumber` is given, as in R; it warns.
- `dist` with infinite values can differ from R.
- `branchEigengeneDissim` takes gene positions, not a true/false mask.
- Names of network, TOM and denominator types must be given in full; R accepts unique abbreviations. Others throw.
- Strings sort by code point, not by R's locale, which can reorder modules or groups
  whose names mix case.

### Decisions already made by the user

- `moduleEigengenes` returns a `ModuleEigengenes` struct.
- `MultiData` wraps `Vector{DataSet}`, with attributes in a `Dict`.
- Plotting needs a Makie equivalent, not matching output format.
- `moduleTraitCorrelations` stays absent: it is not in 1.74.
- `rgcolors.func` may use a tolerance. `numbers2colors` and `formatLabels` wait for plotting.
- `impute.knn` is ported in full (2026-12-24, `src/imputeknn.jl`).
- Upstream R bugs are recorded for later PRs (`docs/upstream_bugs.md`).

Every file in `test/equivalence/ref/` is either referenced by a manifest or read
by a comparator or test — no orphans (last checked before this audit).

### M0 — scaffolding and harness

`src/rng.jl` (scoped, reproducible streams), `src/quantile.jl` (the R quantile
type variants WGCNA's `bicor` depends on), and `test/equivalence/harness.jl`
(`check_case`, `compare`, `readmat`, stated `RTOL`/`ATOL`).

The harness resolves references by convention — `data/{fixture}.csv` for input,
`ref/{fixture}_{case}.csv` for the expected output — so a case is added by
generating one file, not by editing a registry.

### M1 — `cor` / `bicor`

`cor(X; use=...)` over the `all.obs` / `pairwise.complete.obs` split, and
`bicor` with its median/MAD standardization, winsorizing, and `maxPOutliers`.
Dense path is a single BLAS `dsyrk`; see `docs/estimates.md` for why `bicor` is
also `dsyrk`-bound plus order-statistic passes.

Fixtures include the ones that break naive implementations: `na` (missing
values), `zerovar` (zero-variance columns), `outliers`, `tiny`, `wide`.

### M2 — `adjacency` / `TOMsimilarity` / `TOMdist`

All `type=` variants (`unsigned`, `signed`, `signed hybrid`, `distance`, with
and without `keepTakes`), the `TOMType` variants (`unsigned`/`signed`,
`Nowick`, `2`) crossed with `TOMDenom` (`min`/`mean`), plus
`suppressTOMForZeroAdjacencies` and `suppressNegativeTOM`. Every combination is
oracle-backed rather than spot-checked, because the sign and denominator
branches interact in ways that a sample of cases would miss.

This is where the largest Julia win is: R walks both TOM triangles with index
arithmetic, Julia dispatches the product as one `dsyrk` (~27x on the reference
shape).

### M3 — `dist` / `hclust` / `cutree`

All five `metric` values and all eight `method` values, with `cutree` at fixed
`k` and at fixed `h`. The clustering input is the R-published dissimilarity
matrix, so both sides cluster *identical* distances.

**hclust is a port of fastcluster's own algorithms for six of the eight
methods.** `single` (Rohlf's MST), `complete`, `average`, `mcquitty`, `ward.D`
and `ward.D2` (Murtagh's NN-chain) are line-by-line ports of fastcluster
1.3.0's `MST_linkage_core` / `NN_chain_core` and its R glue
(`generate_R_dendrogram`, `order_nodes`): same 0-based node numbers, active
list and condensed layout, the same strict-`<` scans in the same order (which
is fastcluster's tie rule), the same Lance-Williams operand order, and the same
stable sort / union-find / merge-sign post-processing. Exactness on ties comes
from replicating that process, and heights agree bitwise. Cost is O(n^2) with
one condensed `n(n-1)/2` working copy (none for `single`): `average` on
`1 - TOM` at 10,000 objects takes 0.80 s against fastcluster's 0.72 s, down
from 179 s with the previous NN-cache code. `centroid` and `median`
(fastcluster's `generic_linkage`) still use that NN cache. Details, the
prediction-vs-measurement table and the mutation counts are in
`docs/estimates.md`.

**Tie corpus.** `generate_hclust_ties.R` clusters 87 closed-form inputs
(integer, k/100, grid-metric, signed-zero and continuous kinds, n = 5-2000)
with fastcluster and stores merge, hex height and order; `hcties.jl` rebuilds
the inputs bit for bit (checked against a published value probe) and
`runtests.jl` requires all 522 (input, method) cases to match exactly, with a
coverage floor. `compare_hcties.jl` prints the same report, and reads the
`large` (n = 2000/5000) and `gateall` (all eight methods) profiles from a
scratch directory. All 18 mutants of the port are killed by the gate; two of
them only by targeted inputs found by a seed search.

**Remaining divergence — centroid/median tie-breaking.** On exact distance
collisions the NN cache picks a legal minimum (lowest node id) that need not be
the pair fastcluster's `generic_linkage` picks. The `ties` fixture is gated for
the six ported methods and reported but not gated for these two:
`compare_tree.jl` prints their 16 cases under a separate MATCH/DIFF tally, and
the `hclust tie-breaking` testset in `test/runtests.jl` pins their current
output in `ties_julia_tiebehavior.csv`, so it cannot drift unnoticed.

| method | `ties` fixture | tie-heavy gate inputs matching fastcluster exactly |
|---|---|---|
| `single`, `complete`, `average`, `mcquitty`, `ward.D`, `ward.D2` | gated, all pass | 84 / 84 each |
| `centroid` | 2 match, 6 differ (ungated) | 12 / 84 |
| `median` | 1 match, 7 differ (ungated) | 20 / 84 |

On tie-free input centroid/median match fastcluster's merges and order, with
heights equal to rounding. WGCNA uses `average`, so its path is exact.

### M4 — `cutreeDynamicTree` / `cutreeDynamic(method = "hybrid")`

The largest milestone, because R's hybrid cut is a five-criterion scoring loop
with a great deal of behaviour that only appears on unusual inputs.

- `cutHeight` auto and explicit, above / at / below the tree.
- `minClusterSize` (`minModuleSize` for the tree method) as a plain `Real` —
  R never narrows it, and a fractional value lands *between* neighbouring
  integers rather than collapsing onto one. Rounding it passes every integer
  case and still returns the wrong labels, so both corpora carry fractional
  families.
- `deepSplit` across every rung 0–4, both logicals, and fractional rungs. The
  logicals map to rungs 1/4; a numeric `x` uses `x + 1`, constrained to `[1,5]`,
  with interpolated thresholds.
- Both PAM variants (centroid and medoid), `pamRespectsDendro` and
  `respectSmallClusters` both ways, `maxPamDist` overrides, and explicit
  `maxCoreScatter`/`minGap` overrides.
- **External branch splits.** R reaches a criterion through `do.call`, so
  arguments arrive *by name*: `tree` always, `dissimMat` only when the criterion
  declares it wants distances, and `branch1`/`branch2` for the larger and
  smaller branch. A positional port satisfies none of that. The corpora rebuild
  criteria by name, including one that deliberately takes no matrix, so that
  withholding the matrix is itself pinned. Both single criteria and ordered
  pairs are covered, because with more than one criterion R walks them in order
  and stops at the first that asks to merge, while `externalSplitOptions` and
  `externalSplitFncNeedsDistance` are indexed *per criterion*.
  Mutation-tested: reversing the pair order fails 20 of 40 paired cases,
  forcing every criterion to merge fails 10, and across the single-criterion
  family forcing refusal fails 21 and swapping `branch1`/`branch2` fails 15.
- **`maxDistToLabel`** survives in R only as a deprecated alias for
  `maxPamDist`, and the assignment is unconditional, so the old spelling wins
  when both are given. Reproduced rather than merged.
- **`distM`** is validated for shape and not for values, as R does. Julia adds
  one narrow check: R's `if` rejects `NA` while Julia's `NaN > x` is quietly
  `false`, so an all-`NA` matrix returned an all-zero labelling instead of
  failing. The check fires only when a core scatter is actually consulted, so a
  lone `NA` away from any core and a single `±Inf` both still label normally,
  exactly as in R.

Deliberate divergences, all documented in `docs/estimates.md`:

- a negative `minClusterSize` is rejected at the argument, where R continues and
  then dies inside `if (NaN > maxAbsCoreScatter)`;
- a criterion that merges before any size/scatter/gap gate has run leaves R
  reading a `SmallerFailSize` it never assigned (`object 'SmallerFailSize' not
  found`); Julia seeds that flag with R's own `FALSE` default and returns a
  labelling. This is why the corpus pins that path at `minClusterSize=4`;
- R's `.processIndividualCluster` reads an unbound `minTailRunlength`, but the
  guard is unreachable for a valid `hclust` table, so Julia implements the rule
  rather than the crash.

Both corpora also run inside `test/runtests.jl` with coverage floors, so a
regeneration that silently degraded to all-zero labels would fail rather than
pass quietly.

## Performance discipline

`docs/estimates.md` is the record. The method, per kernel:

1. Derive complexity and a runtime estimate from the algorithmic structure of
   the R/WGCNA C kernels — **before** benchmarking, so the estimate is a
   prediction and not a rationalization.
2. Measure Julia and R on the same generated input.
3. Record estimate, R measured, and Julia measured side by side, plus input
   checksums to prove both sides computed the same quantity.
4. Note whether the estimate tracked. Where it did not, the write-up says why.

Reference shape for all estimates: `n = 200` samples, `p = 2000` variables,
dense, no missing values. Machine and library versions are recorded at the top
of `docs/estimates.md`.

Harnesses: `test/benchmark/bench_{cor,network,tree,treecut}.{jl,R}` — the `.R`
side generates the shared input and prints the R timings, the `.jl` side does
the same for Julia, so the two are directly comparable.

Scaling notes for unstarted milestones are kept in a clearly-labelled "estimates,
not yet measured" table at the end of `docs/estimates.md`, and are struck through
as each becomes measured.

## Known upstream bugs (WGCNA 1.74) — to be submitted as PRs

See [`docs/upstream_bugs.md`](docs/upstream_bugs.md). Where R errors, Julia does what was
intended; where R silently returns an answer, Julia returns the same one.

## Verification commands

The full suite is the gate:

    julia --project=. -e 'using Pkg; Pkg.test()'

The groups are independent, so run them at the same time instead (about 90 s):

    for g in '"core"' '"structure"' '"oracles"'; do
      julia --project=. -e "using Pkg; Pkg.test(test_args=[$g])" & done; wait

`oracles` runs every `test/equivalence/compare_*.jl`, each in its own module. Name some to
run only those, e.g. `test_args=["oracles", "impute", "qvalue"]`; two halves in separate
processes balance well. Each comparator also runs alone:
`julia --project=. test/equivalence/compare_impute.jl`.

New oracles use `test/equivalence/refio.R` (`put(case, field, value)`, one TSV per family)
with `loadcases` and `matches` in `harness.jl`. Regenerate with
`Rscript test/equivalence/generate_<name>.R`; this needs WGCNA 1.74, dynamicTreeCut
1.63.1, fastcluster 1.3.0 and impute 1.76.0. Regenerating refs invalidates the mutation
counts quoted in `docs/estimates.md`.

`Rscript test/equivalence/generate_colors.R > src/stdcolors.jl` regenerates the
frozen 435-entry palette; the output should diff clean.

## Finishing the port

### Definition of done, per function

1. Signature covers every R argument. An unsupported argument throws; it is
   never accepted and ignored.
2. `test/equivalence/generate_<name>.R` writes references from R itself.
3. `test/equivalence/compare_<name>.jl` compares them and runs inside `Pkg.test()`.
4. A mutation check for any discrete or tie-sensitive rule.
5. A `docs/estimates.md` entry where there is a real complexity claim.

A stub that returns a plausible value is worse than a missing function. If a
function cannot be finished, leave it undefined or make it throw.

### Dotted names

Follow the existing convention: `adjacency.fromSimilarity` becomes
`adjacency_fromSimilarity`. The exceptions already in the code are
`pmean_fromlist`, `pquantile_fromlist`, `colQuantileC_type7` and
`rowQuantileC_type7`; add the conventional spellings when touching them.

### R's random stream is reproducible

`src/rrandom.jl` reproduces R's default generator: `RRNG(seed)`, `r_runif`, `r_sample`.
Functions that draw take `rng`, a seed or an `RRNG`, so `rng=s` matches `set.seed(s)` and
they can be compared end to end. `r_rnorm` and `r_rexp` follow R as well.

### Phase 0 — make the baseline honest (done 2026-12-24)

All of it landed, plus `impute.knn`. One leftover: the comparators written before Phase 0
still report one pass/fail per file. Traps met on the way, worth remembering:

- `(0:18) .* 0.05` is a range with extended-precision steps and gives 0.15; R's `seq`
  gives 0.15000000000000002. Build a real vector where ties matter.
- `Dict` keys, `unique`, `sort` and `searchsorted` tell `-0.0` from `0.0`; R does not.

### Phase 1 — shared foundations (done 2026-12-24)

54 functions, plus `r_rnorm`, `r_rexp` and `normalize_quantiles`. What later phases need:

- **Names.** Row and column names live in `DataSet.attrs[:rownames]` and `[:colnames]`;
  `mtd_subset` and `keepCommonProbes` carry them along. Functions on plain matrices take
  names as keyword arguments.
- **`MultiData{T}`** holds any type, so `mtd_apply` results are `MultiData` too.
  `mtd_simplify` turns them into an array; set names stay in `names(m)`.
- **Threads.** `_parallel(work, n, nThreads)` in `src/threads.jl` hands out indices to tasks
  with private buffers; `nThreads=0` means `WGCNAnThreads()`. Results must not depend on it.
- **Small inputs to `impute_knn`.** R reads out of bounds with `k` or fewer rows (upstream
  bug 17), so keep oracle inputs above `k` rows.
- A constant column that is inexact in binary has a variance made of rounding noise, whose
  sign depends on the compiler. Do not put one in a corpus.

### Phase 2 — simulators, network variants, module merging (done 2026-12-24)

31 functions, in `src/simulate.jl`, `src/networkvariants.jl`, `src/mergemodules.jl` and
`src/branchsplit.jl`. What later phases need:

- **Simulators** take `rng`, a seed or an `RRNG`, and follow R's stream draw for draw:
  `rng=7` is `set.seed(7)`. Use them for module-structured oracle inputs. Without `rng`
  each call differs.
- **`multiSetMEs`** returns a `Vector{ModuleEigengenes}`, the form `consensusOrderMEs`,
  `mergeCloseModules` and `addTraitToMEs` take. Column names are `"ME" .* m.levels`.
- **`mergeCloseModules`** caches eigengenes by module membership (`_cache` in
  `moduleEigengenes`), so a round only computes modules that changed. The cache is valid
  for one data set and one set of options.
- **`TOMsimilarityFromExpr`** and `TOMsimilarity` share `_tom_from_adjacency!`, which
  overwrites the diagonal of its input.
- **`branchSplit_dissim`** compares data with their own quantiles, so the last bit counts:
  `matrixStats` and `stats::quantile` round differently among ties. `_quantile_edge` has both.
- **Labels.** Use `_label_levels` and `_r_string` for module labels: numbers sort by value.
- `corOptions` is a `NamedTuple` throughout, where R takes a string or a list.

### Phase 3 — blockwise construction, one data set (done 2026-12-24)

16 functions, in `src/blockwise.jl`, `src/projectivekmeans.jl` and `src/blockdata.jl`.
`consensusProjectiveKMeans` was brought forward from Phase 4 because
`blockwiseIndividualTOMs` needs it. What later phases need:

- **`_detect_modules`** is the module detection shared by `blockwiseModules` and
  `recutBlockwiseTrees`. Its options are a struct with fixed types, so that a new
  combination of options does not recompile it.
- **`_tom_from_expr`** computes one block's overlap from options checked once by
  `_tom_options`; it does not limit `power`.
- **Files.** Overlaps and `BlockwiseData` use our own format (`readBlockFile`), not .RData.
  `_save_tom` and `_load_tom` stream a triangle without a second matrix.
- **Removed genes** have block or cluster 0, where R has `NA`.
- **Errors.** R wraps steps in `try` and carries on. Trap only what `_is_data_error` accepts:
  trapping everything once hid a coding mistake as "no modules found".
- **Corpus.** Trimming and reassignment rules are only reached with few samples (14 or so).
  The randomized grids in `generate_blockwise.R` and `generate_kmeans.R` do that.
- **Precompilation.** `src/WGCNA.jl` runs a small `blockwiseModules` when the package is
  compiled, which cuts the first call in a session from 13.4 s to 0.33 s.

### Phase 4 — consensus (done 2026-12-24)

30 functions, in `src/consensus.jl` (options, calculations, overlaps),
`src/consensusmodules.jl` (module detection) and `src/consensuskme.jl` (kME, representatives).
`rankPvalue` and `qvalue.restricted` were brought forward from Phase 6 because `consensusKME`
needs them. What later phases need:

- **`_combine_block`** calibrates and combines one block of any number of sets. Every consensus
  goes through it or, without calibration, through `_combine`. Inputs in files are memory
  mapped, so R's chunks on disk have no counterpart.
- **`_detect_modules`** now takes one matrix per set. `_single_set` and `_several_sets` supply
  what differs: kME, reassignment and merging. `_merge_close` likewise takes callbacks.
- **`_split_into_blocks`** checks several sets and splits their genes; new functions that work
  by block should call it.
- **Random streams.** Pass an `RRNG` on to continue a stream as R's nested calls do. Clustering
  works on a copy, because R restores its stream afterwards.
- **Wide tables** (kME) come back as `(ID, names, data)` with R's column names, not as a data
  frame.
- **Corpus.** `consensusdata.R` and `consensusdata.jl` hold the three data sets the
  `consensus*` families share. Calibration samples only matter for blocks over 200 genes, and
  reassignment only for thresholds above 1. R's hierarchical functions do not split genes into
  blocks repeatably, so the generator gives them blocks.

### Phase 5 — preservation and comparison (done 2026-12-25)

8 functions, in `src/preservation.jl` (`modulePreservation`) and `src/clustercomparison.jl`
(the rest). `signedKME` now applies `exprWeights` and `MEWeights`, which it used to accept and ignore.
Its `corOptions` is a NamedTuple, as elsewhere. What later phases need:

- **Random draws come first.** `_draw` takes all random numbers of a permutation in R's order,
  and the calculations then run in parallel. This suits any permutation test ported later.
- **R's rounding.** R adds the unit diagonal to connectivities and subtracts it again, which
  leaves few correct digits in small modules. Julia does not, and the generator patches the
  same formulas in R so that the comparison can be strict. Correlations over one or two
  genes are rounding noise in R; tests mask them.
- **Patched R.** Adjacency input and interpolation always fail in R 1.74. The generator repairs
  the failing lines; call the patched functions through the namespace, not the attached package.
- **Tables** come back as `(modules, names, data)` with R's column names.
- The interpolation plots came with Phase 7 (`interpolationPlots`).

### Phase 6 — screening and numeric tail (done 2026-12-25)

29 functions, in `src/screening.jl`, `src/coxph.jl`, `src/networkconcepts.jl`,
`src/regressionadjacency.jl`, `src/admixture.jl`, `src/categorical.jl` and `src/genesets.jl`.
`mutualInfoAdjacency` and `AFcorMI` followed in Phase 8. What later phases need:

- **Cox regression** (`_coxfit`, Efron ties) and concordance are written here, following `survival`
  and `Hmisc`; there is no new dependency.
- **`Factor`** (exported) stands for R's factor where the order of levels matters. `_table_columns`
  reads any table given as columns.
- **Gene lists.** `data/genelists/*.tsv` (1.6 MB) are the lists shipped with R's WGCNA, which is
  licensed GPL (>= 2).
- **License.** `GPL-2.0-only`, because `impute` is GPL-2 without "or later"; `NOTICE.md` credits the original works. Code
  from GPL-3 packages such as `infotheo` and `entropy` must not be copied: write from the published formulas.
- **`GOenrichmentAnalysis`** only raises upstream's error, as in R.
- **Rounding.** R's results for two samples or constant genes are rounding noise; tests mask them.

### Phase 7 — plotting (done 2026-12-25)

34 functions, in `src/colors.jl` and `src/plots.jl`, on top of `src/graphics.jl`.

- **Design.** The package computes the drawing itself: a `WGCNAPlot` holds pages of lines, rectangles, text and so on,
  in points, placed by the rules of R's base graphics. `ext/WGCNAMakieExt.jl` only paints it, once a Makie backend is
  loaded: `savePlot(file, p)`, `plotFigure(p; page)`, or display as PNG or SVG. The core does not depend on Makie.
- **Use.** Every function takes `canvas` (a new one by default) and returns it, with R's return value in `.value`.
  `WGCNAPlot(width, height; mfrow, mar, cex)` replaces `pdf()` and `par()`.
- **Oracle.** `generate_plots.R` lets R draw into an uncompressed PDF and reads back each item. `compare_plots.jl`
  wants the same items at the same place, within 0.015 points, with the same colors, line styles, text and clipping. Not
  compared: the order of drawing, and shapes drawn twice or without length.
- **Rendering** is checked by `test/render.jl`, which needs CairoMakie and so is not part of `Pkg.test()`.
- **Limits.** Text metrics are Helvetica's, for Latin-1 characters. Not all graphical parameters of R's `...` are
  taken; the docstrings list those that are.
- **Data.** `data/rcolors.tsv` (R's color names) and `data/helvetica.tsv` (character sizes) were written from R.
- `interpolationPlots` draws the fit behind `modulePreservation(...; useInterpolation=true)`. R never reaches its version.
- A fix outside plotting: `R_pretty` counted one interval too many for odd counts, and `rgcolors_func` rounded halves
  to even.

### Phase 8 — mutual information (done 2026-12-25)

`mutualInfoAdjacency` and `AFcorMI`, in `src/mutualinfo.jl`. The entropies of packages `infotheo` and `entropy` are written here from published formulas.

- **R packages.** `infotheo` 1.2.0.1, `minet` 3.60.0 and `entropy` 1.3.2 are in `../R_library`, next to the repository, so that
  the R library of the user stays as it is. `generate_mutualinfo.R` looks there, or in `WGCNA_R_LIBRARY`.
- **Missing values** are left out, unlike in R (upstream bug 148).
- **Harness.** `matches` used to accept any number where R has an infinite value. It no longer does.

### Review of the whole port (2026-12-25)

Three independent reviewers (Gemini Hydrogen, DeepSeek V4.1 Flash, Opus 5.6) read a frozen copy. Mostly functions written
before Phase 0 were at fault, whose few references had only default options. Fixed, and gated by `compare_connectivity.jl`:

| Function | Was | Now |
|---|---|---|
| `pickSoftThreshold`, `softConnectivity`, `intramodularConnectivity_fromExpr` | `weights` and `corOptions` accepted and ignored; any `networkType` accepted by the first | used; checked. `corOptions` is a `NamedTuple` |
| `corAndPvalue`, `bicorAndPvalue` | p = 2 for a correlation of -1 (two-sided); t infinite for two samples | as in R |
| `cor`, `bicor` | `use` defaulted to pairwise-complete | `"all.obs"`, which refuses missing values, as in R; `"p"` is accepted for short. Functions that call them still use pairwise-complete data |
| `dist`, `adjacency(type="distance")` | wrong with missing data; `canberra` and `binary` wrong at 0-0 positions | as in R |
| `TOMsimilarity`, `adjacency_fromSimilarity` | input unchecked; `"distance"` missing in the latter | as in R |
| `matchLabels` | failed on vectors and on colors; wrong labels if the reference has missing ones | works |
| `moduleEigengenes`, `mergeCloseModules` | genes without a label formed a module, which could merge into a real one | left out |
| `overlapTable` | 12 times slower than R | one pass over the genes |
| `matrixToNetwork` | failed for `symmetrizeMethod` `"min"` and `"max"`; one `NaN` spread everywhere | works |
| `moduleEigengenes(scale=false)` | a constant gene made `averageExpr` and `varExplained` `NaN` and could turn the eigengene | as in R |
| `branchEigengeneDissim`, `branchEigengeneSimilarity` | only `use` was taken from `corOptions`; `cor` and `bicor` did not work as `corFnc` | all; work |
| `signedKME` | accepted and ignored `outputColumnName` | argument removed: the result has no names |

`test/structure.jl` now fails if a function accepts a keyword that its body never mentions. Matrices of any real type are accepted.

### Open questions for the user

The default is what happens without an answer.

1. How to carry gene and sample names. Default, followed in Phase 0: optional
   keyword arguments on plain matrices (`geneNames`, `nodeNames`, `rowNames`), and
   names stored in `DataSet`.

### Loose ends

- `centroid`/`median` tie-breaking needs a port of fastcluster's
  `generic_linkage`. WGCNA itself uses `average`, so nothing waits on it.
- `git worktree list` shows `m7` as prunable (its directory is gone) and `m8` as
  still present. Both branches are kept; `m8` is merged.
- `test/benchmark/data/` holds eight untracked generated files. Ignore or
  delete them, but do not commit them by accident.
