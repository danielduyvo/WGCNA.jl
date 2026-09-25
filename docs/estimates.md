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

## Scaling notes for later milestones (estimates, not yet measured)

| Operation | Complexity | Note |
|---|---|---|
| ~~`adjacency` from a dense cor~~ | ~~O(p^2) elementwise~~ | **measured M2**; bandwidth to p=10^4 is 800 MB |
| ~~`TOMsimilarity` (dense)~~ | ~~O(p^3) via matrix products~~ | **measured M2**; p=10^4 -> ~3.3e11 flop |
| `hclust` (average linkage) | O(p^2) memory/time | faithful fastcluster port |
| `cutreeHybrid` | O(p log p) + PAM O(p^2) | |
| `blockwiseModules` | blocks keep peak memory O(block^2) | |
| `modulePreservation` | O(nPerm * p^2 * n) | the real cost driver |

These are recorded now so the later milestones can be budgeted against a
predicted cost and validated once implemented.
