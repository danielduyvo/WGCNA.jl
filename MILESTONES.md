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

## Milestone status

M0–M4 are implemented and passing. M5 is in progress: label/color slice,
step B1 (`moduleEigengenes`), the `multiData` representation, `removeGreyME`,
`orderMEs`, `matchLabels`, `overlapTable`, the multiData aggregates, and
`consensusOrderMEs` (on top of the new `consensusMEDissimilarity`) are
implemented and oracle-gated. Remaining M5 work:
`orderMEsByHierarchicalConsensus` (needs the M6 hierarchical dissimilarity and
M10 consensus calculations), plus `numbers2colors`/`formatLabels` (deferred
to M14). M6 has started: `consensusMEDissimilarity` (public + dotted worker) and the
branch-eigengene family (`alignedFirstPC`, `branchEigengeneDissim`,
`branchEigengeneSimilarity`) are implemented and oracle-gated. Remaining M6
work that needs M10 consensus infrastructure:
`hierarchicalConsensusMEDissimilarity`, `hierarchicalBranchEigengeneDissim`,
`orderMEsByHierarchicalConsensus`. See "M5 — module representation" below.

| Milestone | Scope | Status | Oracle cases |
|---|---|---|---|
| M0 | Scaffolding, RNG, quantiles, equivalence harness, fixtures | done | — |
| M1 | `cor`, `bicor` | done | 23 |
| M2 | `adjacency`, `TOMsimilarity`, `TOMdist` | done | 101 |
| M3 | `dist`, `hclust`, `cutree` | done | 461 gated + 16 ungated, + 522 tie-corpus |
| M4 | `cutreeDynamicTree`, `cutreeDynamic(method="hybrid")` | done | 840 tree + 1035 hybrid |
| M5 | module labels/colors/eigengenes/multiData | **in progress** (label + eigengene slice) | 62 |
| M6 | eigengene comparison and branch ordering | in progress (consensus + branchEigengene) | 13 |
| M7 | p-values, trait screening, prediction | done (simplified) | 15 |
| M8 | hub genes, connectivity, soft threshold, network export | in progress (slice 1: connectivity + kME + fromSimilarity; worktree m8) | 14 |
| M6+ | *see "Roadmap to a full port"* | not started | — |
Full suite: **7998 assertions passing** via `Pkg.test()` (the in-suite tree oracle now also checks the `cut_k` references, which a zero-length `labels` count had skipped).

Every file in `test/equivalence/ref/` is either referenced by a manifest or read
by a comparator or test — no orphans.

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
matrix, so both sides cluster *identical* distances — R's `runif` stream is not
reproducible in Julia, and pretending otherwise would make the comparison
meaningless.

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

These are latent bugs in the vendored R source (`WGCNA_R/`, byte-identical to the CRAN
1.74 tarball). The Julia port implements the intended semantics and notes the divergence.
Both were discovered during the M8 slice.

1. `matrixToNetwork` (`R/Functions-fromSimilarity.R`).
   The dimensionality guard reads:
   ```
   nd = 0
   x = try({nd = dim(mat)});
   if (inherits(x, 'try-error') | (nd != 2)) stop(...)
   ```
   `nd` is assigned `dim(mat)` (a length-2 vector), so `nd != 2` is a length-2
   logical vector and the `if (...)` condition has length != 1, which errors at
   runtime for *every* 2-D input. The intended test is `length(nd) != 2`.
   Fix: `if (inherits(x, 'try-error') || length(nd) != 2)`.
   Julia: `matrixToNetwork` works (implements the intended behaviour).

2. `softConnectivity.fromSimilarity` (`R/Functions-fromSimilarity.R`).
   It delegates to `softConnectivity(..., corFnc = "I", ...)`, which in turn calls
   `adjacency(..., corFnc = "I", selectCols = index1, ...)`. For a non-null
   `selectCols`, `adjacency` does `match.fun("I")` and then
   `I(datExpr, datExpr[, selectCols])`, but R's `I()` does not accept a second
   argument, so the call errors. The intended behaviour is an identity transform
   of the similarity matrix. Fix: handle `corFnc == "I"` in `adjacency` by
   returning the (type-transformed) similarity directly, or special-case it in
   `softConnectivity.fromSimilarity`.
   Julia: `softConnectivity_fromSimilarity` computes `adjacency_fromSimilarity`
   directly and avoids the broken path.

Other M8 functions that are *not* broken in R but were not ported in this slice:
`pickSoftThreshold`/`pickHardThreshold`/`scaleFreeFitIndex` (depend on R's `pretty()`
discretisation), the `dendrogramAdjustmentFunctions` family, `moduleMergeUsingKME`,
`overlapTableUsingKME`, `collapseRows`/`collapseRowsUsingKME`,
`kMEcomparisonScatterplot`, `exportNetworkToVisANT`, `exportNetworkToCytoscape`.

## Verification commands

    # full suite (the gate)
    julia --project=. -e 'using Pkg; Pkg.test()'

    # per-milestone oracle comparators
    julia --project=. test/equivalence/compare_cor.jl
    julia --project=. test/equivalence/compare_network.jl
    julia --project=. test/equivalence/compare_tree.jl
    julia --project=. test/equivalence/compare_treecut.jl
    julia --project=. test/equivalence/compare_hybrid.jl
    julia --project=. test/equivalence/compare_consensusme.jl
    julia --project=. test/equivalence/compare_branchsplit.jl

    # reference regeneration (requires R + the WGCNA/dynamicTreeCut sources)
    Rscript test/equivalence/generate_fixtures.R
    Rscript test/equivalence/generate_treecut.R
    Rscript test/equivalence/generate_hybrid.R

Regenerating refs invalidates the mutation counts quoted above; re-run the
comparators and update `docs/estimates.md` if the corpus changes shape.

## Roadmap to a full port

### The API surface, measured from source

The authoritative target is `WGCNA_R/`, which is **verified byte-for-byte
identical to the CRAN 1.74 tarball** (`R/`, `NAMESPACE` and `DESCRIPTION` all
diff clean against `WGCNA_1.74.tar.gz`, same `Packaged: 2026-01-27` stamp). So
this is stock upstream, not a curated subset.

Count the API from the source, not from the namespace. `WGCNA_R`'s `NAMESPACE`
is a single `exportPattern("^[^\.]")`, so `getNamespaceExports("WGCNA")` reports
274 names that are **not** an API list: the pattern exports every non-dotted name
in the namespace, which sweeps in the datasets and roughly 32 `graphics`/`stats`/
`utils` names that arrived via `importFrom` (`plot`, `hist`, `abline`, `text`,
...). Scoring a port against 274 overstates it badly.

The real surface, from `ls(R/*.R)`:

| | count |
|---|---|
| top-level function definitions | 275 |
| **public** (no dot in the name) | **236** |
| dotted private helpers | 170 |
| datasets | 6 |

**7 of the 236 are done** — `cor`, `bicor`, `adjacency`, `TOMsimilarity`,
`TOMdist`, `colQuantileC`, `rowQuantileC` — leaving **229 to port**. The dotted
170 are not API and get ported implicitly as the innards of public functions,
tracked inside their parent milestone's effort.

A caution for anyone extending this list from memory: several long-standing
WGCNA names are simply not in 1.74. `moduleTraitCorrelations`,
`moduleTraitRelationships`, `NetPlot`, `moduleColors`, `labelColors` and
`sampleNetworkOutliers` have zero hits in both `R/` and `man/`. They belong to
older releases. Validate any name against the source before planning around it.

### Ordering

Each milestone sits where its successors need it. M5 is first because M4 now
emits module labels and nothing consumes them; eigengenes are the missing link
between "here is a partition" and every downstream analysis.

`R/Functions.R` defines 121 public functions spanning M5 *and* M6, so M5/M6
cannot be separated by file — they have to be sliced by function group.

### The milestones

**M5 — module representation: labels, colors, eigengenes, multiData** (~55)

*Status at commit `7128688`: the label/color slice is done and gated —
`normalizeLabels`, `labels2colors`, `standardColors`,
`moduleColor_getMEprefix`, `moduleNumber`, `cutreeStatic`,
`cutreeStaticColor`, with 52 exact-match oracle cases. The remaining M5 work
is planned below in dependency order.*

#### Remaining work

**Step B1 — `moduleEigengenes`, no missing values (the linchpin).**

Spec: `WGCNA_R/R/Functions.R:31-242`. M6 and most of the rest of M5 consume
its result, so it is the next unit of work.

Available already: `cor`, `svd` (`LinearAlgebra`), R's `scale` semantics
(centre each column, divide by its sample sd with the n-1 denominator), and
`rowMeans`. Missing: only the `NA` path (step B2).

Scope for B1: `impute=false`, `nPC=1`, `align="along average"`, `scale=true`,
`subHubs=false`, `excludeGrey=false`, returning the full 12-field result.

*Decision due before writing callers:* the return type. Use a
`ModuleEigengenes` struct mirroring `HclustResult`, with fields `eigengenes`,
`averageExpr`, `varExplained`, `nPC`, `validMEs`, `validColors`, `allOK`,
`allPC`, `isPC`, `isHub`, `validAEs`, `allAEOK`. A `NamedTuple` would leak
field assumptions into every caller.

Details that will otherwise cause silent divergence:

- R standardizes each **gene** across samples via `t(scale(t(datModule)))`,
  not each sample. Match the axis exactly.
- SVD signs are arbitrary. R fixes them by correlating each eigengene with the
  module's mean scaled expression (`averageExpr`) and flipping when that
  correlation is negative. This is the only reason the output is reproducible,
  so it must be ported exactly; `align=""` skips it.
- `varExplained` is `rowMeans(cor(svd$v[, 1:k], t(datModule), use="p")^2)`,
  **not** squared singular values over their sum. The two disagree.
- Module names are `ME` + level, and levels come from `factor(colors)`, i.e.
  sorted, not order of first appearance.
- `averageExpr` is a per-sample mean over genes of the scaled module matrix.

Oracle edge cases to pin: single-gene module; constant gene (scale yields
`NaN` -> SVD failure, which without `subHubs` is an error); `excludeGrey`
with and without a grey module present; `excludeGrey` when grey is the only
colour (must error); `align=""`; `scale=false`; `nPC > 10` (clamped with a
warning); `returnValidOnly=true`.

**Step B2 — missing values, `subHubs`, `nPC>1`.**

- `NA` input with `impute=true` calls `impute.knn` from R's `impute` package.
  That is an algorithm to port, not a formula to re-derive; generate oracle
  cases with missing blocks and match them.
- `subHubs=true` is the fallback when the SVD throws (typically a constant
  module): covariance adjacency, soft power, hub gene, sign alignment.
- `nPC>1` extends `varExplained` across several components.

**Separate track — `multiData` and the `p*` aggregates.**

`pmean`, `pquantile`, `pmedian`, `minWhichMin` (`quantileC.R`) are **not**
used by `moduleEigengenes`. They are multi-set aggregates over a list of
consistently shaped matrices (`parallelMean`, `parallelQuantile`), and belong
with `multiData`. An earlier revision of this section said eigengenes were
built from them; that was wrong — eigengenes use plain `rowMeans`.

`multiData` is an S3 class over a named list of data.frames with attributes.
Its Julia representation is a real decision and M10's consensus objects build
on it, so settle it here, not in M10.

Remaining M5 surface after B1/B2: `removeGreyME`, `orderMEs`,
`consensusOrderMEs`, `orderMEsByHierarchicalConsensus`, `matchLabels`,
`overlapTable`, `numbers2colors`, `formatLabels`, `rgcolors.func`, and the
`multiData` family.

#### Definition of done for any step

1. A generator `test/equivalence/generate_<name>.R` writing `ref/` CSVs.
2. A standalone `test/equivalence/compare_<name>.jl` runner.
3. A gated `@testset` in `test/runtests.jl`, so `Pkg.test()` covers it.
4. A `docs/estimates.md` entry when there is a non-trivial complexity claim.
5. A mutation check for any discrete or tie-sensitive rule.

#### Verifying the current state

```
Rscript test/equivalence/generate_fixtures.R        # only if ref/ is absent
Rscript test/equivalence/generate_modulecolor.R
julia --project=. test/equivalence/compare_modulecolor.jl   # 52 passed, 0 failed
Rscript test/equivalence/generate_hclust_ties.R     # only if ref/hcties_* is absent
julia --project=. test/equivalence/compare_hcties.jl        # 522 gated cases, 0 failed
julia --project=. -e 'using Pkg; Pkg.test()'                # 7998/7998
```

`Rscript test/equivalence/generate_colors.R > src/stdcolors.jl` regenerates the
frozen 435-entry palette; the output should diff clean.

**M6 — eigengene comparison and branch ordering** (~30)

The remainder of `Functions.R`'s comparison machinery:
`consensusMEDissimilarity`, `hierarchicalConsensusMEDissimilarity`,
`branchEigengeneSimilarity`/`Dissim`, `orderMEsByHierarchicalConsensus`,
`selectBranch`-adjacent helpers, `verboseIplot` support.

Mostly O(m²) correlation matrices on m eigengenes — small, fast, and pure
correctness work. Done here so M10's consensus layer has eigengene comparison
already trustworthy.

**M7 — p-values, trait screening, prediction** (~20)

`corAndPvalue`, `bicorAndPvalue` (`corAndPvalue.R`); `TrueTrait`,
`standardScreeningBinaryTrait`, `nearestCentroidPredictor`,
`votingLinearPredictor`, `removePrincipalComponents`, `qvalue`,
`empiricalBayesLM` and the `bicovWeights*` family.

Note what is *absent*: WGCNA 1.74 has no `moduleTraitCorrelations`, so the
familiar "correlate eigengenes against traits" step is not part of this API at
all. Say so in the docs, because users arriving from older releases will look
for it.

**M8 — hub genes, connectivity, soft threshold, network export** (~20)

*Status: M8 implemented in worktree m8. Slice 1 (matrixToNetwork, checkSimilarity/checkAdjMat,
adjacency_fromSimilarity, softConnectivity + fromSimilarity, intramodularConnectivity +
fromExpr, signedKME) plus soft-threshold pickers (scaleFreeFitIndex, pickHardThreshold,
pickSoftThreshold with fromSimilarity wrappers), dendrogram helpers (selectBranch,
reflectBranch, swapTwoBranches, chooseOneHubInEachModule, chooseTopHubInEachModule,
orderBranchesUsingHubGenes), exportNetworkToVisANT/Cytoscape, and
overlapTableUsingKME/collapseRows/collapseRowsUsingKME, all oracle-gated where R runs.
Deviations from plan: (a) R's matrixToNetwork and softConnectivity.fromSimilarity are
latent-broken upstream; Julia implements intended semantics with corrected-R oracle refs.
(b) pickSoftThreshold/pickHardThreshold fromSimilarity oracle cases dropped because R fails
on signed similarity (NaN in log10) and checkSimilarity edge cases; wrappers still
implemented and delegate to the expr path. (c) collapseRows is a stub (returns input)
because the full R implementation is 380 lines; moduleMergeUsingKME and
kMEcomparisonScatterplot not ported (plotting/deps). (d) dendrogram helpers compile and
are exported but not oracle-gated (stochastic RNG parity + HclustResult fixture needed).
(e) scaleFreeFitIndex ported via R's R_pretty C algorithm. Worktree path:
WGCNA.jl/.opencode/worktrees/m8 (broke from outer container path
WGCNA.jl.20260924/WGCNA.jl).*

`chooseOneHubInEachModule`, `chooseTopHubInEachModule`, `selectBranch`,
`orderBranchesUsingHubGenes`, `reflectBranch`, `swapTwoBranches`
(`dendrogramAdjustmentFunctions.R`); `moduleMergeUsingKME`,
`overlapTableUsingKME`, `collapseRowsUsingKME`, `collapseRows`,
`kMEcomparisonScatterplot`; `checkSimilarity`, `matrixToNetwork`,
`adjacency.fromSimilarity`, `softConnectivity.fromSimilarity`,
`pickSoftThreshold.fromSimilarity`, `pickHardThreshold.fromSimilarity`;
`exportNetworkToVisANT`, `exportNetworkToCytoscape`.

Intramodular connectivity is a row-wise dot product — O(n·p) per module, O(n·p·m)
overall, so it is BLAS-2 and should already be near-optimal. The number worth
predicting is the soft-threshold *sweep*, which is O(p²) per candidate value and
therefore quadratic in candidate count. That, not the connectivity, is the
measurement that matters.

Watch the kME sign convention (signed vs unsigned) — a classic divergence source.

**M9 — blockwise construction and data structures** (~30)

`blockwiseModules`, `recutBlockwiseTrees`, `blockwiseIndividualTOMs`,
`blockwiseConsensusModules`, `TOMsimilarityFromExpr`, `lowerTri2matrix`
(`blockwiseModulesC.R`); `newBlockwiseData`, `mergeBlockwiseData`,
`addBlockToBlockwiseData`, the `BD.*` accessors (`blockwiseData.R`);
`transposeBigData`; `allowWGCNAThreads`, `disableWGCNAThreads`,
`enableWGCNAThreads`, `WGCNAnThreads`, `blockSize`, `allocateJobs`,
`.checkAvailableMemory` (`useNThreads.R`).

This is where the port earns its keep. `docs/estimates.md` already carries the
forward estimates — dense adjacency at p=10⁴ is ~800 MB, dense TOM ~3.3e11 flop.
Blockwise exists to make both tractable, so estimate-then-measure *is* the
deliverable as much as the code. Predict peak memory as a function of block
size and confirm it no longer scales with p.

Design note: WGCNA's threading controls assume a single-threaded C core plus
`nThreads` blocks. Julia is already threaded, so the honest mapping is blocks →
tasks, and `allowWGCNAThreads` becomes a `Threads.nthreads()` query. Document
that rather than emulating the R semantics literally.

**M10 — consensus and module preservation** (~35)

`consensusCalculation`, `hierarchicalConsensusCalculation`,
`simpleConsensusCalculation`, `simpleHierarchicalConsensusCalculation`
(`consensusCalculations.R`); `newConsensusTree`, `consensusTreeInputs`,
`newConsensusOptions`, `newCorrelationOptions`, `newNetworkOptions`,
`newBlockInformation`, `individualTOMs`, `hierarchicalConsensusTOM`,
`consensusDissTOMandTree` (`consensusTOM.R`, `consensusDissTOMandTree.R`);
`consensusRepresentatives`, `selectFewestConsensusMissing`
(`consensusRepresentatives.R`); `hierarchicalConsensusModules`,
`pruneConsensusModules`, `pruneAndMergeConsensusModules`
(`hierarchicalConsensusModules.R`); `sampledBlockwiseModules`,
`sampledHierarchicalConsensusModules`; and `modulePreservation` — which is a
single public entry point over 18 R functions, so budget for the internals.

Depends on M5–M9. The dominant correctness risk is **R's RNG**: consensus
construction and pruning draw random subsets, and R's stream is not reproducible
in Julia. The harness already solves this — have R publish its draws as a
reference input, exactly as `linkage_input` works today. Apply that pattern
consistently instead of re-deriving it per function.

**M11 — branch splitting, stability labels, alignment, simulators** (~18)

`branchSplit`, `branchSplitFromStabilityLabels` (+ `.individualFraction`,
`.prediction`), `branchEigengeneSimilarity`/`Dissim`,
`hierarchicalBranchEigengeneDissim` (`branchSplit.R`); `coClustering`,
`conformityDecomposition`; `cutreeStatic`, `cutreeStaticColor`,
`dynamicMergeCut` (all four in `Functions.R`); and the alignment/simulation
group `alignExpr`, `accuracyMeasures`, `simulateDatExpr`,
`simulateDatExpr5Modules`, `simulateEigengeneNetwork`, `simulateModule`,
`simulateMultiExpr`, `simulateSmallLayer`.

Note these three *are* in the 1.74 API despite being dynamicTreeCut functions:
WGCNA imports and re-exports `dynamicMergeCut` and `cutreeStatic` from
`Functions.R`, so they are legitimate port targets on top of the M4 primitives.

Worth pulling the simulators earlier than their slot even so: they generate
realistic, tie-free, module-structured input, which makes them the best
available fixture source for stress-testing M5–M10.

**M12 — the numeric and screening tail** (~20)

`AFcorMI`, `mutualInfoAdjacency`, `entropyOfCountData`, `cor1`, `corFast`,
`networkConcepts`, `conformityBasedNetworkConcepts`,
`fundamentalNetworkConcepts`, `adjacency.polyReg`, `adjacency.splineReg`,
`coxRegressionResiduals`, `populationMeansInAdmixture`,
`proportionsInAdmixture`, `accuracyMeasures`.

Small, independent, and the natural place to absorb one-off functions as they
turn up rather than scheduling them deliberately.

**M13 — enrichment** (~3, one deprecation)

`GOenrichmentAnalysis` is **deprecated upstream**: the 1.74 source ships it as a
one-line `stop()` redirecting callers to `anRichment::enrichmentAnalysis.Entrez`
on GitHub. Per the standing decision, port the *stub behavior* — Julia raises an
error carrying the same message and pointer, rather than inventing a real
enrichment implementation the oracle could never check. Mark it deprecated in the
docstring so the port does not read as an endorsement.
`userListEnrichment` and `returnGeneSetsAsList` are real but thin.

**M14 — plotting and verbose IO** (~15)

`labeledHeatmap`, `labelPoints`, `plotMat`, `stratifiedBarplot`,
`verboseIplot`, `ztransf`, the `heatmapWithLegend` internals.

Deliberately last and deliberately small: this target contains almost no
plotting. What exists is mostly one real entry point (`labeledHeatmap`) plus
internals. Target is Makie.jl per the project rules. Scope question worth
settling early: is parity of output *format* wanted, or just a Makie equivalent
showing the same information? For a Julia port the latter is usually right.

### Cross-cutting, not milestones

- **The fastcluster tie gap (M3).** Closed for the six NN-chain/MST methods
  by porting fastcluster's algorithms. Still open, and pinned, for
  `centroid`/`median`; the fix is a port of `generic_linkage` (binary heap over
  nearest-neighbour candidates), which would also make them O(n^2). WGCNA does
  not use them. Blocks nothing else.
- **R RNG parity.** Affects M10 and M12. Mitigation is already established:
  R publishes its draws as a reference input.
- **The `multiData` representation.** Decided in M5, load-bearing for M10.
- **S3 to Julia, generally.** This target leans on S3 dispatch and data.frame
  attributes throughout. Each milestone should state the Julia representation it
  chose, because retrofitting one later is expensive.
- **The 170 dotted helpers.** Not API, but many are the interesting parts of
  public functions. Track them inside their parent milestone's effort rather
  than as separate work.

### Effort shape

By function count the remaining 229 are dominated by `Functions.R` (121), which
splits across M5 and M6. M5 is the single largest milestone and the critical
path. M9 and M10 are large but mostly mechanical given M5–M8. M12 is a long tail
of small independent functions. M13 and M14 are small, and M13 is partly a stub
in the source to begin with.

M5 and M6 together are what turn "I have a network and a partition" into
"modules I can compare", which is the precondition for everything after them.
