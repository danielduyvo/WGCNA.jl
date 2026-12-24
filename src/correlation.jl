# Pearson (`cor`) and robust (`bicor`) correlation kernels.
#
# Faithful port of the WGCNA 1.74 C reference:
#   * `prepareColCor`              -> src/corFunctions-utils.c
#   * `prepareColBicor`            -> src/corFunctions-utils.c
#   * `basic2variableCorrelation`  -> src/corFunctions-utils.c
#   * `cor1Fast` / `bicor1Fast`    -> src/corFunctions.c
#
# The fast path is a normalized-column matrix product (BLAS `dsyrk` in C); the
# "slow" path recomputes any pair whose pairwise missing pattern differs from the
# per-column one. We reproduce both, single-threaded, choosing the same code path
# the C would with `quick = 0` (i.e. `maxDiffNA = 0`).
#
# Numerical contract: values agree with the C reference to full Float64 precision
# on the shared path and to ~1e-12 relative error where BLAS `dsyrk` and our
# `gemm` reduction order differ.

# ----------------------------------------------------------------------------
# Column preparation
# ----------------------------------------------------------------------------

"""
    _prepareColCor(x) -> (res, nNAentries, NAmean)

Port of WGCNA `prepareColCor` (`cosine = false`). Centers the column by its mean,
scales to unit L2 norm using the C expression `sqrtl(Sxx - n*mean^2)`, and writes
`0.0` at missing positions. Returns `NAmean = true` (with an all-zero `res`) when
the column has no observations or zero variance.
"""
function _prepareColCor(x::AbstractVector{Float64})
    nr = length(x)
    mean = 0.0
    sxx = 0.0
    count = 0
    @inbounds for k in 1:nr
        xk = x[k]
        if !isnan(xk)
            mean += xk
            sxx += xk * xk
            count += 1
        end
    end
    res = zeros(Float64, nr)
    if count == 0
        return res, nr, true
    end
    nNAentries = nr - count
    mean /= count
    sum = sqrt(sxx - count * mean * mean)
    if !(sum > 0)
        return res, nNAentries, true          # zero variance
    end
    @inbounds for k in 1:nr
        xk = x[k]
        res[k] = isnan(xk) ? 0.0 : (xk - mean) / sum
    end
    return res, nNAentries, false
end

"""
    _prepareColBicor(col, maxPOutliers, fallback) -> (res, nNAentries, NAmed, zeroMAD)

Port of WGCNA `prepareColBicor` (`cosine = false`). Steps, matching the C exactly:

1. `med = median(col)`; if `NaN`, zero the column and set `NAmed = true`.
2. `mad = median(|col - med|)`; if zero, apply the `fallback` policy.
3. `ux = (col - med) / (9*mad)`.
4. Winsorize `ux` so its `maxPOutliers` and `1 - maxPOutliers` quantiles land on
   `±0.5` (`RefUX`), separately for the lower and upper tails.
5. `res = (col - med) * (1 - ux^2)^2`, then divide by its L2 norm; missing
   positions become `0.0`.

`fallback`: 1 = none (zero the column, `NAmed = true`), 2 = individual (use
`prepareColCor` for this column, the default), 3 = all (keep zeros, flag
`zeroMAD`). Returns `zeroMAD = true` when the MAD was zero.
"""
function _prepareColBicor(col::AbstractVector{Float64}, maxPOutliers::Float64, fallback::Int)
    nr = length(col)
    res = zeros(Float64, nr)

    # 1. median
    med = median_type7(col)
    if isnan(med)
        return res, 0, true, false
    end

    nNAentries = 0
    aux = Vector{Float64}(undef, nr)
    @inbounds for k in 1:nr
        ck = col[k]
        if isnan(ck)
            nNAentries += 1
            res[k] = NaN                       # temporarily marks the position
            aux[k] = NaN
        else
            res[k] = ck - med
            aux[k] = abs(ck - med)
        end
    end

    # 2. MAD
    mad = median_type7(aux)
    if mad == 0
        if fallback == 1
            fill!(res, 0.0)
            return res, nNAentries, true, true
        elseif fallback == 2
            rc, nna, nmean = _prepareColCor(col)
            return rc, nna, nmean, true
        else
            fill!(res, 0.0)
            return res, nNAentries, false, true
        end
    end

    # 3. ux = (col - med) / (9 * mad)
    denom = 9.0 * mad
    @inbounds for k in 1:nr
        ck = col[k]
        aux[k] = isnan(ck) ? NaN : (ck - med) / denom
    end

    # 4. winsorize ux at ±0.5 using the maxPOutliers quantiles
    RefUX = 0.5
    lowQ = quantile_type7(aux, maxPOutliers)
    hiQ = quantile_type7(aux, 1 - maxPOutliers)
    if lowQ > -RefUX
        lowQ = -RefUX
    end
    if hiQ < RefUX
        hiQ = RefUX
    end
    lowQ = abs(lowQ)
    @inbounds for k in 1:nr
        a = aux[k]
        if !isnan(a)
            aux[k] = a < 0 ? a * RefUX / lowQ : a * RefUX / hiQ
        end
    end

    # 5. (1 - ux^2)^2 scaling and L2 normalization; missing -> 0
    s = 0.0
    @inbounds for k in 1:nr
        r = res[k]
        if !isnan(r)
            ux = aux[k]
            if abs(ux) > 1
                ux = 1.0
            end
            ux = 1 - ux * ux
            r *= ux * ux
            res[k] = r
            s += r * r
        else
            res[k] = 0.0
        end
    end
    s = sqrt(s)
    if s == 0
        fill!(res, 0.0)
        return res, nNAentries, true, false
    end
    @inbounds for k in 1:nr
        res[k] /= s
    end
    return res, nNAentries, false, false
end

# ----------------------------------------------------------------------------
# Pairwise Pearson for a single pair (the "slow" path)
# ----------------------------------------------------------------------------

"""
    _basic2varCor(x, y) -> (value, isNA)

Port of WGCNA `basic2variableCorrelation` (`cosineX = cosineY = false`): Pearson
correlation over the pairwise-complete observations, using the C two-pass-free
formulas `varx = Sxx - Sx^2/n` and `res = (Sxy - Sx*Sy/n) / sqrt(varx*vary)`.
"""
function _basic2varCor(x::AbstractVector{Float64}, y::AbstractVector{Float64})
    sxy = 0.0
    sx = 0.0
    sy = 0.0
    sxx = 0.0
    syy = 0.0
    n = 0
    @inbounds for k in eachindex(x, y)
        xv = x[k]
        yv = y[k]
        if !isnan(xv) && !isnan(yv)
            n += 1
            sxy += xv * yv
            sx += xv
            sy += yv
            sxx += xv * xv
            syy += yv * yv
        end
    end
    n == 0 && return NaN, true
    varx = sxx - sx * sx / n
    vary = syy - sy * sy / n
    (varx == 0 || vary == 0) && return NaN, true
    return (sxy - sx * sy / n) / sqrt(varx * vary), false
end

# ----------------------------------------------------------------------------
# Shared finalization: symmetrize, clamp, NA-out invalid columns
# ----------------------------------------------------------------------------

# Mirrors threadSymmetrize / threadNAing: for each column c, if invalid NA out
# its whole row and column, else clamp the upper-triangle entry to [-1, 1] and
# mirror it into the lower triangle.
function _finalize!(R::Matrix{Float64}, invalid::AbstractVector{Bool})
    nc = size(R, 1)
    @inbounds for c in 1:nc
        if invalid[c]
            for j in 1:nc
                R[c, j] = NaN
                R[j, c] = NaN
            end
        else
            for j in c:nc
                if !invalid[j]
                    v = R[c, j]
                    if !isnan(v)
                        v > 1.0 && (v = 1.0)
                        v < -1.0 && (v = -1.0)
                        R[c, j] = v
                    end
                    R[j, c] = v
                end
            end
        end
    end
    R
end

# ----------------------------------------------------------------------------
# cor: Pearson correlation matrix
# ----------------------------------------------------------------------------

"""
    cor(X::AbstractMatrix{Float64}; use="pairwise.complete.obs", quick=0, cosine=false) -> Matrix

Pearson correlation matrix matching WGCNA's `cor`. `use = "all.obs"` errors if
`X` contains missing values (as the R wrapper does); `"pairwise.complete.obs"`
computes each column pair on its common observations. Pairs touching a column
with missing values are recomputed pairwise; fully observed pairs come from the
normalized-column product (BLAS `dsyrk` in C).
"""
function cor(X::AbstractMatrix{Float64};
             use::AbstractString="pairwise.complete.obs",
             quick::Real=0,
             cosine::Bool=false)
    nr, nc = size(X)
    (nr == 0 || nc == 0) && throw(ArgumentError("'X' has a zero dimension."))
    quick < 0 && throw(ArgumentError("quick must be non-negative."))
    hasNA = any(isnan, X)
    if use == "all.obs" && hasNA
        throw(ArgumentError("Missing values present in input. Consider use = \"pairwise.complete.obs\"."))
    end
    use in ("all.obs", "pairwise.complete.obs") ||
        throw(ArgumentError("Unrecognized use=\"$use\"; expected \"all.obs\" or \"pairwise.complete.obs\"."))
    cosine && throw(ArgumentError("cosine is not yet supported in this port."))

    # Prepare columns.
    M = Matrix{Float64}(undef, nr, nc)
    invalid = falses(nc)
    nNA = zeros(Int, nc)
    @inbounds for j in 1:nc
        col = @view X[:, j]
        rc, nna, nmean = _prepareColCor(col)
        M[:, j] = rc
        nNA[j] = nna
        invalid[j] = nmean
    end

    # Fast path: symmetric product of normalized columns (transpose(M)*M is
    # nc x nc, matching C's dsyrk("L","T") on the nr x nc prepared matrix).
    R = Matrix{Float64}(undef, nc, nc)
    mul!(R, transpose(M), M)

    # Slow path: any pair where at least one column has NAs is recomputed
    # pairwise-complete (C: maxDiffNA = quick*nr = 0 at quick = 0).
    if hasNA
        maxDiffNA = trunc(Int, quick * nr)
        @inbounds for i in 1:nc
            invalid[i] && continue
            for j in (i + 1):nc
                invalid[j] && continue
                if nNA[i] > maxDiffNA || nNA[j] > maxDiffNA
                    v, _ = _basic2varCor(view(X, :, i), view(X, :, j))
                    R[i, j] = v
                end
            end
        end
    end

    _finalize!(R, invalid)
end

# ----------------------------------------------------------------------------
# bicor: robust (median/MAD) correlation matrix
# ----------------------------------------------------------------------------

"""
    bicor(X::AbstractMatrix{Float64}; use="pairwise.complete.obs", maxPOutliers=1,
          pearsonFallback="individual", quick=0) -> Matrix

Median/MAD ("bicor") correlation matrix matching WGCNA's `bicor`. `maxPOutliers`
caps the proportion of observations winsorized on either side of the median
(default 1 = no winsorization). Columns with zero MAD follow `pearsonFallback`
("none" | "individual" | "all"). Pairs whose missing pattern differs from the
per-column pattern are recomputed pairwise, matching the C slow path.
"""
function bicor(X::AbstractMatrix{Float64};
               use::AbstractString="pairwise.complete.obs",
               maxPOutliers::Real=1,
               pearsonFallback::AbstractString="individual",
               quick::Real=0,
               robustX::Bool=true)
    nr, nc = size(X)
    (nr == 0 || nc == 0) && throw(ArgumentError("'X' has a zero dimension."))
    fallback = _bicor_args(use, maxPOutliers, pearsonFallback, quick, any(isnan, X))
    robustX || return cor(X; use=use, quick=quick)      # as the R wrapper does
    mpo = Float64(maxPOutliers)
    PX = _bicor_prepare(X, mpo, fallback)
    R = Matrix{Float64}(undef, nc, nc)
    mul!(R, transpose(PX.M), PX.M)
    if any(>(0), PX.nNA)
        maxDiffNA = trunc(Int, quick * nr)
        w = _BicorPairBuffers(nr)
        for i in 1:nc, j in (i + 1):nc
            _bicor_pair!(R, i, j, X, X, PX, PX, mpo, maxDiffNA, w)
        end
    end
    _finalize!(R, PX.invalid)
end

function _bicor_args(use, maxPOutliers, pearsonFallback, quick, hasNA)
    use in ("all.obs", "pairwise.complete.obs") ||
        throw(ArgumentError("Unrecognized use=\"$use\"; expected \"all.obs\" or \"pairwise.complete.obs\"."))
    use == "all.obs" && hasNA &&
        throw(ArgumentError("Missing values present in input. Consider use = \"pairwise.complete.obs\"."))
    0 <= maxPOutliers <= 1 || throw(ArgumentError("maxPOutliers must be between 0 and 1."))
    quick < 0 && throw(ArgumentError("quick must be non-negative."))
    i = findfirst(==(pearsonFallback), ("none", "individual", "all"))
    i === nothing && throw(ArgumentError("Unrecognized pearsonFallback=\"$pearsonFallback\"."))
    i
end

# Column preparation for one side. `fallback` holds the C codes: 1 none, 2 individual,
# 3 all, 4 Pearson for every column. With 3, any zero MAD switches the whole side to 4;
# the pairwise recalculation cannot redo everything, so there an unused 3 becomes 2.
function _bicor_prepare(X::AbstractMatrix{Float64}, mpo::Float64, fallback::Int)
    nr, nc = size(X)
    M = Matrix{Float64}(undef, nr, nc)
    nNA = zeros(Int, nc)
    invalid = falses(nc)
    for j in 1:nc
        rc, nNA[j], invalid[j], zeroMAD = _prepare_column(view(X, :, j), mpo, fallback)
        fallback == 3 && zeroMAD && return _bicor_prepare(X, mpo, 4)
        M[:, j] = rc
    end
    (M=M, nNA=nNA, invalid=invalid, fallback=fallback == 3 ? 2 : fallback)
end

function _prepare_column(col, mpo::Float64, fallback::Int)
    fallback == 4 || return _prepareColBicor(col, mpo, fallback)
    rc, nna, bad = _prepareColCor(col)
    rc, nna, bad, false
end

struct _BicorPairBuffers
    x::Vector{Float64}
    y::Vector{Float64}
end
_BicorPairBuffers(n::Int) = _BicorPairBuffers(Vector{Float64}(undef, n), Vector{Float64}(undef, n))

# Recompute one entry when masking each column by the other's missing values removes more
# than `maxDiffNA` further observations. Undefined pairs become NaN.
function _bicor_pair!(R, i, j, X, Y, PX, PY, mpo::Float64, maxDiffNA::Int, w::_BicorPairBuffers)
    (PX.invalid[i] || PY.invalid[j]) && return
    PX.nNA[i] <= maxDiffNA && PY.nNA[j] <= maxDiffNA && return
    n = 0
    @inbounds for k in axes(X, 1)
        a, b = X[k, i], Y[k, j]
        gone = isnan(a) || isnan(b)
        n += gone
        w.x[k] = gone ? NaN : a
        w.y[k] = gone ? NaN : b
    end
    redox, redoy = n - PX.nNA[i] > maxDiffNA, n - PY.nNA[j] > maxDiffNA
    redox || redoy || return
    px, badx = view(PX.M, :, i), false
    py, bady = view(PY.M, :, j), false
    if redox
        rc, _, badx, _ = _prepare_column(w.x, mpo, PX.fallback)
        px = view(rc, :)
    end
    if redoy
        rc, _, bady, _ = _prepare_column(w.y, mpo, PY.fallback)
        py = view(rc, :)
    end
    R[i, j] = badx || bady ? NaN : dot(px, py)
    return
end
