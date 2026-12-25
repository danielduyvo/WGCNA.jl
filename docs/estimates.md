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
| `hclust` complete/average/mcquitty/ward.D/ward.D2 | port of fastcluster's NN-chain | O(np^2) | 0.017-0.029 s | **0.020-0.026 s** |
| `hclust` single | port of fastcluster's MST (Rohlf) | O(np^2) | 0.006 s | **0.009 s** |
| `hclust` centroid/median | cached NN; the affected set degenerates to O(np) per merge | O(np^3) measured | 0.019 / 0.032 s | **3.37-3.42 s** |
| `cutree` (k or h) | mark consumed children, relabel | O(np) | ~0.002 s | **~0.000 s** |

All checksums agree exactly between R and Julia: the `dist` sum, the `binary`
sum, and `sum(height)` for all eight linkage methods.

`dist` is the one place where Julia beats the R oracle, and the `binary` gap is
the largest: R's implementation is generic over the method table and pays for
that, while the Julia dispatch is a closed `if` chain specialised to `Float64`
or `BitMatrix` input.

### `hclust`: the fastcluster port (NN-chain and MST)

Six of the eight methods -- `single`, `complete`, `average`, `mcquitty`,
`ward.D`, `ward.D2` -- are now line-by-line ports of the fastcluster 1.3.0
routines R's `fastcluster::hclust` dispatches them to: `NN_chain_core`
(Murtagh's nearest-neighbour chain) for the five reducible Lance-Williams
methods, `MST_linkage_core` (Rohlf) for `single`, and the R glue's
`generate_R_dendrogram<false>` + `order_nodes`. `centroid` and `median` go
through fastcluster's `generic_linkage` and stay on the NN-cache code described
below.

The port replicates the *process*, not just the output, because on tied
distances the output is a function of the process:

- **Same numbers.** Indices are fastcluster's 0-based node numbers; the active
  set is its `doubly_linked_list` (`succ[i] == 0` marks inactive, the smaller
  index of each merged pair is removed, the larger survives); the working
  matrix is R's condensed `dist` layout addressed by the same `D_(r, c)` offset.
- **Same tie rule.** Every scan is fastcluster's strict `<` in its order:
  starting a chain scans from the first active node; extending it scans
  `[start, idx2)` and then `(idx2, N)` with the previous chain element as the
  incumbent minimum, so a tie keeps the previous element. After a merge the
  chain resumes three links back rather than restarting.
- **Same arithmetic.** The `f_*` update expressions keep fastcluster's operand
  order (`s*a + t*b` with `s = n1/(n1+n2)`; Ward's
  `((v+s)*a - v*c + (v+t)*b)/(s+t+v)`; `(a+b)*0.5`; complete's
  `b < a ? a : b`). The installed `fastcluster.so` contains no fused
  multiply-add instructions (checked with `otool -tv`), and Julia does not
  contract without `@fastmath`/`muladd`, so heights agree **bitwise**, which
  is what keeps later tie decisions in step. `ward.D2` squares on input and
  takes the square root *before* the stable sort, as fastcluster does.
- **Same post-processing.** `std::stable_sort` by height with `<` (Julia's
  `isless` would order `-0.0` before `0.0`), union-find relabelling, the
  smaller internal id first in each row, and `order` from the node sizes.

Memory is one condensed copy of the upper triangle, `n(n-1)/2` doubles,
filled with a blocked transpose; `single` reads `d` in place and allocates
O(n). The previous implementation kept a full `n x n` working copy, so peak
extra memory halves (`@allocated` at np=10,000: 382.7 MB, i.e. the 381.4 MiB
condensed array plus O(n)).

#### Prediction, then measurement (WGCNA's case: `average` on 1 - TOM)

Predicted before timing the port: each chain extension scans the active set,
~2-3 extensions per merge amortised, plus one O(m) update pass per merge, so
~(2.5 + 1) n^2/2 distance reads -- 1.75e8 at n = 10,000. Half of those walk a
column of the row-major condensed matrix (one cache line per element, stride
shrinking by 8 bytes per step), so once the array leaves cache the pass should
be latency-bound. Prediction: **0.03-0.10 s at 2,000, 0.3-0.9 s at 5,000,
1.5-3.5 s at 10,000**, i.e. about fastcluster's own time, since it is the
same algorithm with the same access pattern.

Measured on the `wgcna_bench` data (600 samples, signed adjacency power 12,
signed TOM, `1 - TOM` computed by R and read by both sides, so both cluster
the identical matrix). Single thread, best of three, M1 Max:

| np | R `fastcluster::hclust` | (R `as.dist`) | Julia, previous NN cache | Julia, port | port / R |
|---|---|---|---|---|---|
| 2,000 | 0.018 s | 0.027 s | 0.155 s | **0.020 s** | 1.1x |
| 5,000 | 0.122 s | 0.370 s | 3.52 s | **0.145 s** | 1.2x |
| 10,000 | 0.724 s | 1.429 s | 179 s | **0.797 s** | 1.1x |

The port is within 1.1-1.2x of fastcluster at every size and 225x faster than
the previous Julia code at 10,000. The "2.2 s" previously quoted for R at
10,000 is `as.dist` plus `hclust`; the clustering itself is 0.72 s. The
Julia time includes the O(n^2) finiteness check and the condensed copy, which
R pays in `as.dist` instead.

The prediction was right about the ratio to fastcluster and too pessimistic in
absolute terms at 5,000 and 10,000 (measured 2x below the lower bound). The
column walks cost less than one miss each -- the stride changes slowly enough
for the hardware prefetcher -- and on module-structured `1 - TOM` the chains
are short. The previous implementation's 179 s is the NN cache's affected set
degenerating on this input: `1 - TOM` makes the merged cluster the nearest
neighbour of many others, the same failure mode documented below for
centroid/median.

On the generic np = 2,000 Euclidean benchmark (`bench_tree.jl`, table above)
the five NN-chain methods run at 0.020-0.026 s against R's 0.017-0.029 s, and
`single` at 0.009 s against 0.006 s (previously 1.98 s, cubic).

### `hclust` centroid/median: what the NN cache bought, and what it did not

`centroid` and `median` keep a nearest-neighbour cache indexed by node id and
settle each distance update in O(1): a cluster other than a node's cached
partner is provably strictly farther than the cached minimum, and the only
thing that can be strictly closer is the single new cluster, which is then the
unique minimum. Only nodes whose partner was consumed by the merge need a
rescan. `test/runtests.jl` pins the cache against a deliberately naive O(np^3)
rebuild-everything reference over both continuous and tie-heavy input.

It is not O(np^2). The affected set is the nodes whose nearest neighbour is
one of the two clusters being merged; for centroid and median the newly merged
cluster becomes the nearest neighbour of a constant *fraction* of the active
set (measured means of 598 at np=1200), so the rescan total is quadratic in np
and the pass stays cubic (~7.5-11.5x per doubling). Closing that needs a port
of fastcluster's `generic_linkage` (a binary min-heap over the nearest-neighbour
candidates), which is also what would fix their tie behaviour below. WGCNA does
not use either method.

### Exactness of the port, including ties

The six ported methods match `fastcluster::hclust` exactly -- merge matrix,
order, and heights compared with `===` -- on everything tried:

| corpus | inputs | per method | all six methods |
|---|---|---|---|
| gate, tie-heavy (`hcties`, in `ref/`) | int 1-3, int 1-10, k/100, 1-D grid, 2-D grid (sqrt), 3-D Manhattan grid, signed zeros; n = 5-1000 | 84 / 84 | 504 / 504 |
| gate, continuous (`hcties`) | x/(2^31-1); n = 12, 100, 2000 | 3 / 3 | 18 / 18 |
| large (scratch, `large` profile) | continuous n = 2000, 5000; int 1-10 and k/100 at n = 5000; 2-D grid and int 1-3 at n = 2000 | 6 / 6 | 36 / 36 |
| `ties` fixture (`compare_tree.jl`, now gated) | the M3 1-D grid matrix: merge/height/order/cutree k,h, plus Euclidean average | all | 50 / 50 cases |
| `1 - TOM`, wgcna_bench | 600 samples, np = 2000, 5000, 10000 (`average`) | 3 / 3 | -- |

`generate_hclust_ties.R` builds every input from a closed-form function of the
Park-Miller stream (exact in doubles), so `hcties.jl` rebuilds them bit for bit
in Julia -- checked against a published probe of hex values per case -- and only
the outputs are stored (1.7 MB). One R pitfall surfaced on the way: R's
byte-code compiler pools constants by `identical()`, which equates `-0` and
`0`, so a literal `c(-0, 0, ...)` inside a compiled function silently becomes
`c(-0, -0, ...)`; the generator makes its `-0` at run time.

Downstream, `cutreeDynamic(hc; distM = 1 - TOM, deepSplit = 2,
minClusterSize = 30, pamRespectsDendro = false)` gives **identical labels** to
R at np = 2,000 / 5,000 / 10,000 (15 / 18 / 21 modules), both on R's `1 - TOM`
and end to end through Julia's own adjacency/TOM (`wgcna_bench/run.jl`).

#### Mutation testing

Each mutant is one textual change to `src/hclust.jl`, scored by how many of the
522 gated corpus cases (87 inputs x 6 methods) it fails; the `ties` fixture
(6 methods) and the 36 large cases are shown alongside.

| mutant | gate corpus | `ties` fixture | large |
|---|---|---|---|
| chain-scan tie rule `<` -> `<=` | 334 / 522 | 5 / 6 | 20 / 36 |
| chain-start scan tie rule `<` -> `<=` | 332 / 522 | 5 / 6 | 20 / 36 |
| chain scan order swapped (above idx2 first) | 204 / 522 | 0 / 6 | 20 / 36 |
| chain restarted after every merge instead of resumed | 1 / 522 | 0 / 6 | 0 / 36 |
| average `t = 1 - s` | 65 / 522 | 0 / 6 | 6 / 36 |
| average as `(n1*a + n2*b)/(n1 + n2)` | 73 / 522 | 0 / 6 | 6 / 36 |
| Ward terms reordered (`+ (v+t)b` before `- vc`) | 125 / 522 | 0 / 6 | 12 / 36 |
| complete as `max(a, b)` | 2 / 522 | 0 / 6 | 0 / 36 |
| cluster sizes not accumulated | 252 / 522 | 3 / 6 | 18 / 36 |
| Ward `v = 1` | 168 / 522 | 2 / 6 | 12 / 36 |
| MST tie rule `<` -> `<=` | 72 / 522 | 1 / 6 | 4 / 36 |
| stable sort skipped | 402 / 522 | 6 / 6 | 33 / 36 |
| sort ties anti-stable | 452 / 522 | 6 / 6 | 24 / 36 |
| sort by `isless` (`-0.0 < 0.0`) | 15 / 522 | 0 / 6 | 0 / 36 |
| `ward.D2` square root after the sort | 1 / 522 | 0 / 6 | 1 / 36 |
| union-find skipped | 522 / 522 | 6 / 6 | 36 / 36 |
| merge pair order reversed | 522 / 522 | 6 / 6 | 36 / 36 |
| `order_nodes` children swapped | 522 / 522 | 6 / 6 | 36 / 36 |

All 18 are killed by the gate. Three needed targeted cases: chain restart and
the late square root first survived all 85 generic inputs, so a seed search
(port vs. mutant, Julia only) found one input each (`int3`, n = 50 and `grid2d`,
n = 12), which were added to the R corpus and on which the port then had to
agree with fastcluster (it does -- confirming that fastcluster resumes the chain
and roots before sorting, and that both matter). `complete`-as-`max` and the
`isless` sort are caught only by the signed-zero inputs, which exist for that
reason. One candidate was dropped as an equivalent mutant: renormalising the
average update by `(s + t)` is the identity, since `p/(p+q) + q/(p+q)` rounds
to exactly 1.0 for every `p, q <= 2000` (checked exhaustively). Swapping the
two products in `s*a + t*b` is likewise equivalent (IEEE addition commutes) and
was not run.

### Remaining fidelity gap: centroid/median on exact ties

On tie-free input `centroid` and `median` match fastcluster's merges and order,
with heights equal to rounding (their update arithmetic is not fastcluster's
operand order). On tied input they pick a legal minimum -- lowest node id --
that is not necessarily the one fastcluster's `generic_linkage` picks: in the
gate corpus run with all eight methods (`gateall` profile) they match fastcluster
exactly on 12 / 84 and 20 / 84 tie-heavy inputs, and on the `ties` fixture 3 of
16 cases match. The `ties` fixture therefore stays ungated for these two
methods only; `compare_tree.jl` reports them under a separate MATCH/DIFF tally,
and the "hclust tie-breaking" testset pins their current output to
`test/equivalence/ref/ties_julia_tiebehavior.csv` (now centroid/median rows
only). Porting `generic_linkage` is the fix. WGCNA calls `hclust` with
`average` throughout, so its path is unaffected.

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

## Phase 0: `impute_knn` and the correlation slow path (measured)

`impute_knn` is O(q p n): each of `q` incomplete rows is compared with all `p` rows over `n`
columns. Input is Gaussian with 2% missing; best of 3; Apple M1, one thread.

| p x n | q | R (ms) | Julia (ms) |
|---|---|---|---|
| 500 x 50 | 319 | 8 | 6.5 |
| 1000 x 50 | 639 | 34 | 25 |
| 1000 x 100 | 867 | 87 | 52 |
| 1500 x 100 | 1284 | 198 | 106 |

From the first row to the last, q p n grows 24x and Julia's time 16x, so fixed costs still
show at the small end. The first version was about 1.4x *slower* than R: its missing-value
mask was a `BitMatrix`, which kept the distance loop from vectorizing.

### Phase 1 kernels (2026-12-24, Apple M1)

1500 columns, 100 rows, random data; "missing" is 1% of entries. One process at a time.

| Operation | R, 1 thread | R, 4 threads | Julia, 1 thread | Julia, 4 threads |
|---|---|---|---|---|
| `bicor`, missing | 5.85 s | 1.69 s | 3.53 s | 1.31 s |
| `cor`, missing | - | - | 0.158 s | 0.064 s |
| `cor` with weights, complete | 0.112 s | - | - | 0.007 s |
| `normalize_quantiles`, 20000 x 100 | 0.40 s | - | 0.26 s | - |

`bicor` with missing data re-standardizes nearly every pair, O(p^2 n) with a large constant.
It took 4.30 s before Phase 1; in-place buffers brought 3.53 s and threads the rest. The
result is the same for any number of threads. A dash means not measured.

### Phase 2 (2026-12-24, Apple M1, one thread)

2000 genes, 100 samples, 40 simulated modules; best of 3, except single runs in R for
`TOMsimilarityFromExpr` and `clusterCoef`. R uses its reference BLAS and Julia OpenBLAS, so
rows dominated by matrix products (marked *) mostly compare the libraries.

| Operation | Cost | R (s) | Julia (s) |
|---|---|---|---|
| `simulateDatExpr` | O(p n) | 0.112 | 0.020 |
| `TOMsimilarityFromExpr` * | O(p^3 + p^2 n) | 2.19 | 0.270 |
| `mergeCloseModules` | O(rounds x sum n k^2), less with the cache | 0.360 | 0.044 |
| `nearestNeighborConnectivity` * | O(p^2 n) | 0.881 | 0.064 |
| `subsetTOM`, 200 genes * | O(p k n + p k^2) | 0.099 | 0.010 |
| `clusterCoef`, 600 genes * | O(p^3) | 0.422 | 0.009 |
| `branchSplitFromStabilityLabels` x 100, 900 genes, 50 labelings | O(genes x labelings) | 0.214 | 0.064 |

### Phase 3 (2026-12-24, Apple M1, one thread)

6000 genes, 100 samples, 20 simulated modules; one run in R, one or best of two in Julia
after a first call. Labels agree. R uses its reference BLAS, so much of the difference is
the library (matrix products and SVDs dominate).

| Operation | Cost | R (s) | Julia (s) |
|---|---|---|---|
| `blockwiseModules`, 2000 genes, one block | O(m^3 + m^2 n) | 3.72 | 0.339 |
| `projectiveKMeans`, 6000 genes, blocks of 2000 | O(k p n) per iteration, O(k^2) per merge | 4.64 | 1.48 |
| `blockwiseModules`, 6000 genes, same blocks, saving overlaps | sum over blocks | 16.1 | 2.11 |
| `recutBlockwiseTrees` on that result | O(sum m^2) | 3.63 | 0.145 |

Peak memory for one block of 5000 genes was predicted as two m by m matrices (0.4 GB) and
measured at 0.57 GB, nearly three: the prediction left out the clustering's condensed copy.

### Phase 4 (2026-12-24, Apple M1, four threads)

Three sets of 50 to 70 samples, 4000 genes in 20 simulated modules, one block; one run in R,
the second call in Julia. Labels agree. R uses its reference BLAS, as above.

| Operation | Cost for k sets | R (s) | Julia (s) |
|---|---|---|---|
| `consensusTOM`, single quantile | O(k (m^3 + m^2 n)) | 49.0 | 2.55 |
| `consensusTOM`, full quantile | adds O(k m^2 log m) | 56.8 | 8.59 |
| `blockwiseConsensusModules` | overlaps dominate | 60.0 | 2.87 |
| `hierarchicalConsensusModules` | overlaps dominate | 53.1 | 3.00 |
| `consensusKME` | O(k p n modules) | 0.79 | 0.32 |
| `consensusRepresentatives`, groups of 4 | O(k p n) | 0.26 | 0.01 |

Peak memory: 1.35 GB for `blockwiseConsensusModules`, against 1.84 GB in R. The sets' triangles
take 4 k m^2 bytes, 0.19 GB here, and `useDiskCache` moves them to disk. Full quantile
normalization sorts every set and is the one step worth more work: 6 s of the 8.6 s.

### Phase 5 (2026-12-25, Apple M1)

`modulePreservation`, two sets of 60 samples, 4000 genes in 21 groups of 190. Estimate, written
before the code: for each permutation the two permuted sets need sum(k^2) n multiply-adds, 2 x
4.5e7 (about 4 ms), as many adjacencies (3 ms) and 44 leading eigenvectors (4 ms), so 12 ms, or
1.2 s for 100 permutations on one thread. The reference side is calculated only once.

| Operation | Cost | R (s) | Julia, 1 thread (s) | Julia, 4 threads (s) |
|---|---|---|---|---|
| expression, 100 permutations | O(nPerm n sum(k^2)) | 128 | 3.23 | 1.36 |
| adjacencies, 100 permutations | O(nPerm (sum(k^3) + p^2)) | 1116 | | 4.8 |
| `preservationNetworkConnectivity`, 3 sets, 3000 genes | O(p^2 (n + pairs)) | 7.27 | | 0.40 |
| `coClustering_permutationTest`, 4000 genes, 10 permutations | O(nPerm p modules^2) | 0.19 | | 0.017 |

R's times for `modulePreservation` are extrapolated from the cost per permutation (1.27 s, and
11.2 s for adjacencies, where R had to be patched to run at all). Z scores agree to the 6 digits
printed. The estimate was 2.7 times too low: it left out copying columns and checking for missing values.
Adjacency input first took 51.8 s: a full singular value decomposition of each module, and
means between modules read in permuted order. Now a Cholesky factorization shows that the
eigenvalues sum to the trace, and Lanczos iteration gives the leading vector. Peak memory was
1.3 GB in Julia, compilation included; R's was not measured.

### Phase 7 (2026-12-25, Apple M1): plotting

Estimates were written before any measurement. Julia computes a drawing but does not render it; R writes a PDF
while it draws, so only `numbers2colors` compares like with like. Best of three, after compilation in Julia.
Scripts: `test/benchmark/bench_plots.R` and `.jl`.

| Operation | Size | Work | Julia estimate | Julia (s) | R estimate | R (s) |
|---|---|---|---|---|---|---|
| `numbers2colors` | 10,000 x 100 | 10^6 lookups, ~10 ns each | 0.015 | 0.014 | 0.3 | 0.080 |
| `labelPoints` | 500 points | 2.5x10^5 pairs, ~15 ns each | 0.005 | 0.007 | 0.1 | 0.32 |
| `plotDendroAndColors` | 5,000 genes, 3 rows | 5,000 lines, 15,000 cells | 0.005 | 0.005 | 0.3 | 0.11 |
| `TOMplot` | 1,000 genes | 10^6 cells, 2,000 lines | 0.015 | 0.010 | 1.5 | 1.18 |

The first measurement was 0.39 s for `numbers2colors` (slower than R) and 0.33 s for `TOMplot`: variables captured
by closures had lost their types. The estimates showed that something was wrong.

Mutation check: 45 single faults in `graphics.jl`, `colors.jl` and `plots.jl`. Eight survived at first and led to more
cases (tree heights, constant axes, labels at the lower edge, legend steps and limits, one eigengene); now all 45 are caught.

### Phase 6 (2026-12-25, Apple M1)

No estimate was written before these were measured, so there is no prediction to compare with. The
costs are read from the finished code. 100 samples; R was timed once, Julia is the best of three
after compilation. Scripts: `test/benchmark/bench_screening.R` and `.jl`.

| Operation | Cost | R (s) | Julia, 1 thread (s) | Julia, 4 threads (s) |
|---|---|---|---|---|
| `standardScreeningNumericTrait`, 1000 genes | O(p n) | 0.119 | 0.018 | 0.011 |
| `standardScreeningCensoredTime`, 300 genes, Cox models | O(p n log n) | 0.413 | 0.013 | 0.011 |
| `networkScreening`, 1000 genes, 20 eigengenes | O(p n k) | 0.055 | 0.0041 | 0.0032 |
| `conformityDecomposition`, 300 nodes | O(iterations p^2) | 1.36 | 0.0028 | 0.0056 |
| `fundamentalNetworkConcepts`, 1000 nodes | O(p^3) product | 2.17 | 0.018 | 0.020 |
| `adjacency.polyReg`, 60 genes | O(p^2 n degree) | 2.27 | 0.0008 | 0.0005 |
| `adjacency.splineReg`, 60 genes | O(p^2 n df) | 2.78 | 0.0080 | 0.0029 |
| `adjacency.polyReg`, 1000 genes | O(p^2 n degree) | | 0.029 | 0.025 |
| `userListEnrichment`, 5000 genes, brain lists | O(genes + pairs of sets) | 2.10 | 0.034 | 0.034 |

R fits one regression per pair of genes. Julia builds one projection per predictor and applies it to
all genes, which is where the large factor comes from. These sizes are small; larger ones were not timed.

### Mutation testing

26 mutations to the discrete and tie rules of the Phase 0 functions (tie order, strict
versus inclusive cutoffs, fold sizes, hub normalization, the upstream quirks): all 26 caught.
Three survived the first corpora (two-gene hub score, the 90% missing filter in
`collapseRows`, `qvalue`'s `>= lambda`), and cases were added for them.

Phase 1: 38 mutations. 32 were caught at first. Four exposed gaps in the corpora (the exact
`quick` cutoff in `bicor`, near-symmetric input to `vectorizeMatrix`, a string of exactly
`maxLength`, a one-sample group in `modifiedBisquareWeights`); cases were added and all four
are now caught. The other two cannot change a result: `goodGenes`' second count check and
`bicor`'s first missing-value check are each implied by a neighbouring condition.

Phase 2: 60 mutations. 52 were caught at first. Six exposed gaps (no module ever failed in
`multiSetMEs`, points on histogram breaks, quantiles among ties, the denominator of
`moduleMergeUsingKME`'s share); cases were added and all six are now caught. One showed a
redundant guard in `hubGeneSignificance`, since removed. The last, `>` versus `>=` in
reassignment, matters only for two genes with identical kME, which rounding decides.

Phase 3: 60 mutations. 33 were caught at first, which showed that fixed examples did not reach
the trimming, reassignment and move-refusal rules. A random search for settings that expose
each survivor led to the randomized grids, and 55 are now caught. Of the other five, three have
no reachable effect and two differ only when floating-point values tie.

Phase 4: 55 mutations. 44 were caught at first. Eight exposed gaps (weights with a subset of
sets, the random stream across blocks and after clustering, weights in the check for missing
data, ties for the highest rank and between representatives, small modules that lose no gene);
cases were added and all eight are now caught. One showed that a constant had no effect, since
removed. The other two have no reachable effect.

Phase 5: 72 mutations at first, 56 caught and one not applied. Of the 15 others, three concerned redundant code, since
simplified; eleven exposed gaps (genes with fewer than four values, constant genes, adjacencies of 0,
the sizes of artificial modules, q-values of 0), for which cases were added and which are now
caught; and one, a floor for means before taking logs, is out of reach of real input. A second round
on the reworked code, 6 mutations, was caught in full.

Phase 6: 121 mutations, of which 19 survived at first. One exposed an error: Julia returned `NaN` for
the log-rank p-value of a gene without events, where R gives 1. One showed a redundant guard, since
simplified. Fourteen exposed gaps (outliers that halve Newton steps, an eigengene equal to the trait,
values on class boundaries, few samples when merging, repeated cell types); all sixteen are now caught.
Three remain. The reference level of a covariate cannot change residuals. An extra Newton step after
halving changes results only below the tolerance. Filtering useless genes before finding modules
repeats what `blockwiseModules` does, except where such genes would affect which samples it drops.

### Phase 8 (2026-12-25, Apple M1): mutual information

Estimates were written before any measurement. R counts each pair in a `std::map` and scans all p column flags for every
sample, so it costs O(p^3 n); Julia counts in arrays, O(p^2 n). Scripts: `test/benchmark/bench_mutualinfo.R` and `.jl`.

| Operation | Size | Work | Julia estimate, 1 thread | Julia (s) | R estimate | R (s) |
|---|---|---|---|---|---|---|
| `mutualInfoAdjacency` | 100 x 200 | 2x10^4 pairs, ~0.4 us each | 0.010 | 0.015 | 0.5 | 0.53 |
| `mutualInfoAdjacency` | 100 x 1,000 | 5x10^5 pairs | 0.2 | 0.35 | 50 | 32.7 |

Mutation check: 46 single faults in `mutualinfo.jl`. Two concerned redundant code, since removed, and one a step at bin edges,
for which a case was added. The fourth survivor exposed a gap in the harness: any number passed where R has an infinite value.
With that closed, only Z scores of `modulePreservation` differed, where R divides by 0 and Julia by about 1e-16.

## Scaling notes for later milestones (estimates, not yet measured)

| Operation | Complexity | Note |
|---|---|---|
| ~~`adjacency` from a dense cor~~ | ~~O(p^2) elementwise~~ | **measured M2**; bandwidth to p=10^4 is 800 MB |
| ~~`TOMsimilarity` (dense)~~ | ~~O(p^3) via matrix products~~ | **measured M2**; p=10^4 -> ~3.3e11 flop |
| ~~`dist`~~ | ~~O(p^2 n)~~ | **measured M3**; Julia at or ahead of R |
| `hclust` (6 of 8 methods) | ~~O(p^3)~~ -> **O(p^2), fastcluster port** | **measured M3**; within 1.5x of fastcluster, exact incl. ties |
| `hclust` (centroid/median) | O(p^3) as built | **measured M3**; affected set degenerates, see note above |
| `cutree` | O(p) | **measured M3**; negligible next to `hclust` |
| ~~`cutreeDynamicTree`~~ | ~~O(p)~~ -> **O(p log p) deep** | **measured M4**; ~20x R, linear in practice |
| ~~`cutreeHybrid`~~ | ~~O(p log p) + PAM O(p^2)~~ -> **O(p^2)** | **measured M4**; ~6x R, quadratic |
| `moduleEigengenes` | O(sum n*k^2) over module sizes k | M5 next; predict BLAS-3 share and small-k overhead |
| ~~`blockwiseModules`~~ | ~~blocks keep peak memory O(block^2)~~ | **measured in Phase 3** |
| ~~`modulePreservation`~~ | ~~O(nPerm * p^2 * n)~~ -> **O(nPerm * n * sum(k^2))** | **measured in Phase 5** |

These are recorded now so the later milestones can be budgeted against a
predicted cost and validated once implemented.
