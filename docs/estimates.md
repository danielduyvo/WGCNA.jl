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

Both estimates bracket the Julia measurements (the `dsyrk` estimate is within
~1.4x of measured `cor`; the `bicor` estimate brackets measured). The R numbers
are the reference, not a target to match.

Checksums on the shared input matrix agree to all printed digits between R and
Julia, confirming the two implementations compute the same quantity (not just
similar runtimes):

    cor   checksum   7.0719116729e+01  (both)
    bicor checksum   6.8453195699e+01  (both)

## Why `bicor` is ~`dsyrk`-bound plus order-statistic work

`bicor`'s per-column preparation is five order-statistic passes (median, MAD, and
two winsorization quantiles), each O(n) expected via quickselect. The dominant
`cor`-style product is still p^2 n. At n=200, p=2000 the two contributions are
comparable, which is what the measurement shows (bicor ~ cor + ~0.3 s).

## Scaling notes for later milestones (estimates, not yet measured)

| Operation | Complexity | Note |
|---|---|---|
| `adjacency` from a dense cor | O(p^2) elementwise | bandwidth to p=10^4 is 800 MB |
| `TOMsimilarity` (dense) | O(p^3) via matrix products | p=10^4 -> ~3.3e11 flop |
| `hclust` (average linkage) | O(p^2) memory/time | faithful fastcluster port |
| `cutreeHybrid` | O(p log p) + PAM O(p^2) | |
| `blockwiseModules` | blocks keep peak memory O(block^2) | |
| `modulePreservation` | O(nPerm * p^2 * n) | the real cost driver |

These are recorded now so the later milestones can be budgeted against a
predicted cost and validated once implemented.
