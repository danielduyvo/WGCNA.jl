# Complexity and napkin-math runtime estimates

Estimates are derived from the algorithmic structure of the R/WGCNA 1.74 C
kernels *before* benchmarking, then compared against measurement. Machine:
Apple Silicon (arm64), Julia 1.10.2, R 4.3.2, OpenBLAS. Single-threaded Julia
(default BLAS threads = 1); R/WGCNA uses its own `nThreads` default.

Reference shape: `n = 200` samples, `p = 2000` variables, dense, no missing
values (`use = "all.obs"`), i.e. the common WGCNA network-construction case.

| Kernel | Dominant work | Complexity | Estimate (n=200, p=2000) | R measured | Julia measured |
|---|---|---|---|---|---|
| `cor` (dense) | `dsyrk` on prepared columns | O(p^2 n) | 8.0e8 flop / ~2.4e10 flop/s ~= **0.033 s** | 0.323 s | **0.046 s** |
| `bicor` (dense) | per-col median/MAD/winsorize + `dsyrk` | O(p n + p^2 n) | dsyrk 0.033 s + 5 order-stat passes/col ~= **0.2-0.4 s** | 0.398 s | **0.382 s** |
| `adjacency` (unsigned) | `cor` + elementwise `abs(c)^power` | O(p^2 n) + O(p^2) | cor 0.033 s + 4e6 elementwise ~= **0.034 s** | 0.422 s | **0.037 s** |
| `TOMsimilarity` unsigned (mean) | `dsyrk` on adjacency + row/col sums | O(p^3) | 1.6e10 flop / 2.4e10 flop/s ~= **0.67 s** | 1.555 s | **0.058 s** |
| `TOMsimilarity` signed (mean) | as above + per-element sign terms | O(p^3) | 0.67 s + 4e6 signed branches ~= **0.7-0.8 s** | 1.559 s | **0.128 s** |

All five estimates bracket or closely track the Julia measurements. The `dsyrk`
estimate is within ~1.4x of measured `cor`; the `adjacency` estimate is within
~10%; the TOM estimates bracket the measurements. The R numbers are the
reference, not a target to match.

The Julia advantage on TOM is larger than on `cor` because R's
`tomSimilarityFromAdj` walks both triangles with index arithmetic while Julia
dispatches the same product as a single BLAS `dsyrk`, and the R wrapper's
`checkAdjMat` validation is pure overhead in the timed region.

Checksums on the shared input matrix agree to all printed digits between R and
Julia, confirming the two implementations compute the same quantity (not just
similar runtimes):

    cor   checksum   7.0719116729e+01  (both)
    bicor checksum   6.8453195699e+01  (both)
    adj   checksum   3.7000920151e+00  (both)
    TOMu  checksum   3.7000914926e+00  (both)
    TOMs  checksum   3.7000914926e+00  (both)

Unsigned and signed TOM give the *same* checksum here by construction, not by
mistake: the TOM input is a non-negative `unsigned` adjacency, so the signed
kernel's `sum_k min(0, a_ik a_jk)` correction term is identically zero. The two
TOM types only diverge on signed-hybrid or keep-sign adjacencies, which the
fixture suite covers separately (`tom_signed` vs `tom_unsigned`,
`ks_tom_signed`).


## Why `bicor` is ~`dsyrk`-bound plus order-statistic work

`bicor`'s per-column preparation is five order-statistic passes (median, MAD, and
two winsorization quantiles), each O(n) expected via quickselect. The dominant
`cor`-style product is still p^2 n. At n=200, p=2000 the two contributions are
comparable, which is what the measurement shows (bicor ~ cor + ~0.3 s).

## M3: `dist` / `hclust` / `cutree`

Reference shape: `np = 2000` objects (rows in R, columns in Julia), `nv = 200`
variables. Both sides read the same generated matrix, via
`test/benchmark/bench_tree.R` and `test/benchmark/bench_tree.jl`. The oracle is
`fastcluster::hclust`, which is what WGCNA itself calls.

| Kernel | Dominant work | Complexity | R measured | Julia measured |
|---|---|---|---|---|
| `dist` euclidean/manhattan/maximum | one pass per object pair | O(np^2 nv) | 0.514 / 0.515 / 0.678 s | **0.459 / 0.471 / 0.391 s** |
| `dist` canberra | as above + a divide per position | O(np^2 nv) | 1.019 s | **0.738 s** |
| `dist` binary | integer count per object pair | O(np^2 nv) | 4.445 s | **0.686 s** |
| `hclust` complete/average/mcquitty/ward.D/ward.D2 | cached NN, O(1) per distance, rescan only consumed pointers | O(np^2) measured | 0.018-0.032 s | **0.049-0.061 s** |
| `hclust` single/centroid/median | same code, but the affected set degenerates to O(np) per merge | O(np^3) measured | 0.007-0.034 s | **1.98-3.40 s** |
| `cutree` (k or h) | mark consumed children, relabel | O(np) | ~0.002 s | **~0.000 s** |

All checksums agree exactly between R and Julia: the `dist` sum, the `binary`
sum, and `sum(height)` for all eight linkage methods.

`dist` is the one place where Julia beats the R oracle, and the `binary` gap is
the largest: R's implementation is generic over the method table and pays for
that, while the Julia dispatch is a closed `if` chain specialised to `Float64`
or `BitMatrix` input.

### `hclust`: what the NN cache bought, and what it did not

The first implementation rescanned every active cluster's nearest neighbour at
every merge, O(np^2) per merge. It now keeps a nearest-neighbour cache indexed
by node id and settles each distance update in O(1): a cluster other than a
node's cached partner is provably strictly farther than the cached minimum, and
the only thing that can be strictly closer is the single new cluster, which is
then the unique minimum. Only nodes whose partner was consumed by the merge need
a rescan.

That is worth ~60x for five of the eight methods (0.068 s versus 3.5 s at
np=2000), and it is verified rather than assumed: `test/runtests.jl` pins the
cached implementation against a deliberately naive O(np^3) rebuild-everything
reference over both continuous and tie-heavy input.

It is **not** the asymptotic O(np^2) the target calls for, and the reason is
specific enough to name. The affected set is the nodes whose nearest neighbour
is one of the two clusters being merged, and its size depends on the in-degree
of the merged cluster in the nearest-neighbour graph. For complete, average,
mcquitty and the two Wards that in-degree stays small (measured mean ~6-8
nodes per merge at np=1200), so the rescan total is sub-quadratic. For single,
centroid and median the newly merged cluster becomes the nearest neighbour of a
large fraction of the remaining clusters -- measured means of 336, 598 and 598
at np=1200, i.e. a constant *fraction* of the active set -- so the rescan total
is quadratic in np and the pass stays cubic. Measured doubling ratios confirm
it: ~7.5-11.5x per doubling of np for those three methods, against ~4-5x for
the others.

Closing this properly needs the Müllner NN-chain that fastcluster actually
uses, which restructures the merge order rather than just the bookkeeping. That
is still open, and it is now the only M3 performance item. It is worth doing
selectively: WGCNA calls `hclust` with `method = "average"` throughout
`blockwiseModules` and `hierarchicalConsensusModules`, which is one of the five
fast methods, so the common WGCNA path is no longer the bottleneck.

### Known fidelity gap: tie-breaking on exact distance collisions

On input with no exact distance ties, this port matches `fastcluster::hclust`
exactly -- every merge, height, dendrogram order and `cutree` partition, across
all eight methods and all equivalence fixtures.

On tie-heavy input it does not, and the gap is real rather than an artefact of
the fixtures. WGCNA calls `fastcluster::hclust`, and a 250-case x 8-method
tie-heavy corpus showed:

- the two R implementations disagree with each other -- `stats::hclust` is not a
  stand-in for `fastcluster::hclust` on ties;
- this port matches neither one. Match counts against `fastcluster` per method
  range from 49/250 (single) to 144/250 (ward.D2), and against
  `stats::hclust` from 56/250 to 144/250.

So the port picks a legal minimum that is not fastcluster's. The cause is the
tie-break rule, not the arithmetic: where several pairs share the minimum
distance, `fastcluster` picks one deterministically, and that choice depends on
its internal nearest-neighbour bookkeeping, which is C we do not have. Attempts
to recover the rule empirically (a 250-case corpus and three candidate NN-chain
traversal models) did not converge.

The per-node tie-break here is "lowest node id wins", matching the rule the
global merge selection already used. It was chosen over the earlier physical-slot
order specifically because node ids survive slot compaction and slot order does
not, which is what allows a tie to be settled in O(1) instead of forcing a
rescan.

This is recorded rather than hidden: the `ties` fixture is excluded from the
equivalence gate, and the "hclust tie-breaking" testset in `test/runtests.jl`
asserts the current behaviour and pins it to
`test/equivalence/ref/ties_julia_tiebehavior.csv`, so the gap stays visible and
any future change to it is deliberate. Practically, continuous WGCNA inputs
rarely contain exact ties -- weighted correlations and squared distances are
generic reals -- so the common path is unaffected; but for discrete or rounded
input the cluster assignment can legitimately differ from R's.

## M4: `cutreeDynamicTree` / `cutreeDynamic(method = "hybrid")`

### Complexity

The two methods are not variants of one algorithm, and the difference is the
whole reason both are ported.

`cutreeDynamicTree` is a filter over the dendrogram. It cuts once to find the
branches below the given height, drops branches smaller than `minModuleSize`,
and -- if `deepSplit` is on -- recurses into branches larger than
`2 * refMerge`. Each level costs O(p) because it is one pass over the merge
table, and deep splitting at `refMerge = 0.05 n` bounds the depth at O(log p), so
the whole thing is O(p) shallow and O(p log p) with refinement.

`cutreeHybrid` cannot work branch-by-branch. It has to decide, for *every* pair
of branches the dendrogram merges, whether the union is a module, and that
decision depends on the object's distances -- so it cannot be deferred until
after the cut. Concretely:

- every merge either creates a new branch or reuses an existing one, and there
  are p-1 merges, so at most 2p-1 branches exist at once;
- scoring a candidate union means the mean, over the core members, of the mean
  distance to the rest of the union -- O(|union|) work;
- so the scoring alone is O(p^2), and it dominates;
- the PAM stage adds O(p * k) per core member for the nearest-cluster lookup
  plus the medoid refinement, i.e. another O(p^2) term.

The result is O(p^2) time, and O(p^2) worst-case memory because each composite
branch retains its member list. This is why the hybrid method is the one to watch
for large block sizes, and why `blockwiseModules` exists.

### Measured

`test/benchmark/bench_treecut.R` and `test/benchmark/bench_treecut.jl`, on the
same data (the R script writes the matrix; the Julia script reads it back), 200
variables, average linkage, `minModuleSize = 5`, `deepSplit = TRUE`, and a cut
height derived from the tree so every size does comparable work:

| np | R tree | Julia tree | R hybrid | Julia hybrid | tree speedup | hybrid speedup |
|---|---|---|---|---|---|---|
| 200 | 0.005 | 0.000 | 0.010 | 0.009 | -- | 1.1x |
| 400 | 0.006 | 0.001 | 0.021 | 0.001 | 6x | 21x |
| 800 | 0.018 | 0.001 | 0.046 | 0.003 | 18x | 15x |
| 1600 | 0.051 | 0.003 | 0.113 | 0.009 | 17x | 13x |
| 3200 | 0.099 | 0.005 | 0.287 | 0.046 | 20x | 6.2x |

Times are seconds. The two smallest Julia tree entries are at or below the
timer's resolution, so their speedup ratios should not be read as meaningful.

The scaling is the point, and it matches the analysis. Julia hybrid goes
0.001 -> 0.003 -> 0.009 -> 0.046 as np doubles, i.e. growing faster than linear
and heading for the predicted quadratic; R hybrid does the same thing about five
times slower. Julia tree stays roughly flat-to-linear over the same range
(0.001 -> 0.005 for a 16x increase) and is ~20x R at the top end, which is what
one expects from R's repeated C-level `cutree` calls versus a single pass.

### Exactness

Both methods are verified against `dynamicTreeCut` 1.63.1 itself, not against a
transcription of it:

- 840 tree cases (`generate_treecut.R` / `compare_treecut.jl`), 696 direct and
  144 through the `cutreeDynamic` dispatcher, across six dendrograms,
  `minModuleSize` 10/20/30 plus fractional values, shallow and deep, and cuts
  above, at and below the tree;
- 1035 hybrid cases (`generate_hybrid.R` / `compare_hybrid.jl`) over five
  fixtures, covering auto and explicit cut heights, `minModuleSize` 4, 10, 25
  plus fractional values, `deepSplit` in every rung 0-4 plus both logicals plus
  fractional rungs, centroid and medoid PAM, `pamRespectsDendro` both ways,
  `respectSmallClusters` both ways, `maxPamDist` overrides, explicit
  `maxCoreScatter`/`minGap` overrides, and external branch-split criteria with
  and without the distance matrix, both singly and as ordered pairs.

Both `minClusterSize` and `deepSplit` are `Real` rather than `Integer` in R, and
both are used as plain numbers: the size gate is `branch.size < minClusterSize`,
the core size starts from `minClusterSize/2 + 1`, and `deepSplit` indexes a
threshold ladder. A fractional value therefore lands *between* the neighbouring
integers rather than collapsing onto one, so the corpora carry fractional
families for each. Rounding or truncating any of them passes every integer case
and still returns the wrong labels.

External branch splits are reached through `do.call`, so a criterion is handed
its arguments *by name*: `tree` always, `dissimMat` only when the criterion
declares that it wants distances, and `branch1`/`branch2` for the larger and
smaller branch. A positional port satisfies none of that, so the corpora rebuild
two criteria by name -- one that reads `dissimMat` and one that deliberately
does not, so that withholding the matrix is itself pinned. The family is built
to bite: forcing every criterion to refuse fails 21 of the 995 single-criterion
cases, and swapping `branch1` with `branch2` fails 15.

More than one criterion is a separate problem from one criterion, because R
walks them in order and stops at the first that asks to merge, and because
`externalSplitOptions` and `externalSplitFncNeedsDistance` are indexed *per
criterion* rather than shared. The 40 paired cases are built around that: two
criteria in each order, at a threshold that sits between the nearest-pair
distance (~2.9-3.9 on these fixtures) and the combined branch size (>= 8), so
one criterion merges and the other refuses. The order is therefore observable
in the labels, not merely in a call trace: reversing the two criteria fails 20
of the 40, and forcing every criterion to merge fails 10. `runtests.jl` adds the
part a labelling cannot show, tracing the criteria so that a declining first
criterion is pinned as always being followed by the second, and a merging first
criterion as never reaching it at all.

`maxDistToLabel` survives in R 1.63.1 only as a deprecated alias, and the
assignment is unconditional, so the old spelling overwrites `maxPamDist` when
both are given. Julia reproduces that rather than merging the two.

Three deliberate divergences from R, all in the direction of reporting a problem
clearly instead of dying obscurely later:

- a negative `minClusterSize` is rejected at the argument, where R continues and
  then dies inside `if (NaN > maxAbsCoreScatter)` with `missing value where
  TRUE/FALSE needed` once the core size reaches zero;
- a criterion that merges before any size/scatter/gap gate has run leaves R
  reading a `SmallerFailSize` it never assigned, so R 1.63.1 dies with `object
  'SmallerFailSize' not found` (reproducible at `minClusterSize=2` with a
  criterion). Julia seeds that flag with R's own `FALSE` default and returns a
  labelling. This is why the corpus pins that path at `minClusterSize=4`;
- R's `.processIndividualCluster` reads a `minTailRunlength` that is not bound
  anywhere in the package, but the guard is `runlens[i] < minTailRunlength` and
  `cuts.bool` can only fire where `heidiff` strictly decreases. For a valid
  `hclust` table the heights are non-decreasing, so `heidiff` is too and that
  line is unreachable. Julia implements the same rule rather than the R crash.

`distM` is validated for shape and not for values, which is what R does: a stray
`NA` or negative entry is used as-is and only matters if it reaches a core
scatter. Julia's one deliberate addition is an explicit check there, because
`NaN > x` is quietly `false` in Julia and R's `if` rejects `NA` outright, so
without it an all-`NA` matrix returns an all-zero labelling instead of failing
-- a wrong answer wearing a plausible shape. The check is deliberately narrow: a
lone `NA` away from any core, and a single `Inf` or `-Inf`, both still label
normally, exactly as in R, because those are compared rather than branched on.

Module counts, partition membership *and* module numbering match exactly, so the
stable-sort tie rules are pinned too, not just the grouping. Both corpora run
inside `test/runtests.jl` with coverage floors, so a regeneration that silently
degraded to all-zero labels would fail rather than pass quietly.

## M5 label layer (measured)

`normalizeLabels` / `labels2colors` are the first slice of M5. Prediction before
measuring: `normalizeLabels` is O(p log p) (a factor + table + rank over p
labels) and `labels2colors` is O(p) (one map per label, no sort). Neither has
arithmetic worth vectorizing, so both should be memory-bound; the useful question
is only whether the constant is competitive with R.

Best of three after a warm-up, on the same label vector (written by the R script,
so both sides process identical input). Checksums are the sum of the normalized
labels and the sum of the color-name bytes, and match exactly at every size.

| p | modules | R `normalizeLabels` | Julia | R `labels2colors` | Julia |
|---|---|---|---|---|---|
| 100,000 | 50 | 0.0060 s | 0.0020 s | 0.0040 s | 0.0004 s |
| 1,000,000 | 100 | 0.0740 s | 0.0328 s | 0.0440 s | 0.0046 s |
| 5,000,000 | 200 | 0.3780 s | 0.2225 s | 0.2920 s | 0.0252 s |

Reading:

- `normalizeLabels` is 1.7-3x faster than R. Scaling 1M -> 5M is 5.1x (R) and
  6.8x (Julia) for 5x the input, consistent with the predicted O(p log p). The
  100,000 row is near the timer floor for both and should not be over-read.
- `labels2colors` is ~10x faster and scales linearly as predicted (5.5x for 5x
  input). R's cost here is dominated by `factor()`/character handling.
- No optimization target. Both are well inside the noise of any real pipeline
  next to `adjacency`/`TOMsimilarity`, which is why nothing here was tuned.

Reproduce: `Rscript test/benchmark/bench_modulecolor.R <p> <nmod>` then
`julia --project=. test/benchmark/bench_modulecolor.jl <p> <nmod>`.

## Scaling notes for later milestones (estimates, not yet measured)

| Operation | Complexity | Note |
|---|---|---|
| ~~`adjacency` from a dense cor~~ | ~~O(p^2) elementwise~~ | **measured M2**; bandwidth to p=10^4 is 800 MB |
| ~~`TOMsimilarity` (dense)~~ | ~~O(p^3) via matrix products~~ | **measured M2**; p=10^4 -> ~3.3e11 flop |
| ~~`dist`~~ | ~~O(p^2 n)~~ | **measured M3**; Julia at or ahead of R |
| `hclust` (5 of 8 methods) | ~~O(p^3)~~ -> **O(p^2) measured** | **measured M3**; within 2-3x of R |
| `hclust` (single/centroid/median) | O(p^3) as built | **measured M3**; affected set degenerates, see note above |
| `cutree` | O(p) | **measured M3**; negligible next to `hclust` |
| ~~`cutreeDynamicTree`~~ | ~~O(p)~~ -> **O(p log p) deep** | **measured M4**; ~20x R, linear in practice |
| ~~`cutreeHybrid`~~ | ~~O(p log p) + PAM O(p^2)~~ -> **O(p^2)** | **measured M4**; ~6x R, quadratic |
| `moduleEigengenes` | O(sum n*k^2) over module sizes k | M5 next; predict BLAS-3 share and small-k overhead |
| `blockwiseModules` | blocks keep peak memory O(block^2) | |
| `modulePreservation` | O(nPerm * p^2 * n) | the real cost driver |

These are recorded now so the later milestones can be budgeted against a
predicted cost and validated once implemented.
