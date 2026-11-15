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

## Julia port handling

Julia implements the intended semantics for both (`matrixToNetwork`,
`softConnectivity_fromSimilarity`) and documents the divergence; oracle
references for M8 are generated with corrected R snippets.