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
# per-column one. We reproduce both; as in C, the slow path is threaded.
#
# Numerical contract: values agree with the C reference to full Float64 precision
# on the shared path and to ~1e-12 relative error where BLAS `dsyrk` and our
# `gemm` reduction order differ.

# ----------------------------------------------------------------------------
# Column preparation
# ----------------------------------------------------------------------------

"""
    _prepareColCor!(res, x, cosine) -> (nNAentries, NAmean)

Port of WGCNA `prepareColCor`. Centers the column by its mean (by 0 with `cosine`) and
scales it to unit L2 norm; missing positions become 0. `NAmean = true`, with an all-zero
`res`, when the column has no observations or no variance. The C takes the square root of
`Sxx - n*mean^2` directly; for a constant column that can round below zero, where C gets
NaN and Julia's `sqrt` would throw.
"""
function _prepareColCor!(res::AbstractVector{Float64}, x::AbstractVector{Float64}, cosine::Bool)
    mean = 0.0
    sxx = 0.0
    count = 0
    @inbounds for k in eachindex(x)
        xk = x[k]
        if !isnan(xk)
            mean += xk
            sxx += xk * xk
            count += 1
        end
    end
    nna = length(x) - count
    mean = cosine || count == 0 ? 0.0 : mean / count
    ss = sxx - count * mean * mean
    if !(ss > 0)
        fill!(res, 0.0)
        return nna, true
    end
    scale = sqrt(ss)
    @inbounds for k in eachindex(x)
        xk = x[k]
        res[k] = isnan(xk) ? 0.0 : (xk - mean) / scale
    end
    nna, false
end
function _prepareColCor(x::AbstractVector{Float64}, cosine::Bool=false)
    res = Vector{Float64}(undef, length(x))
    nna, bad = _prepareColCor!(res, x, cosine)
    res, nna, bad
end

# Port of `prepareColCor_weighted`: observations count as missing when either the value or
# its weight is. As in C, a missing weight on a present value leaves NaN in `res`.
function _prepareColCor_weighted!(res, x, w, cosine::Bool)
    mean = wsum = wsq = sxx = sxw = 0.0
    count = 0
    @inbounds for k in eachindex(x)
        xk, wk = x[k], w[k]
        if !isnan(xk) && !isnan(wk)
            wsum += wk
            mean += xk * wk
            sxx += xk * xk * wk * wk
            sxw += xk * wk * wk
            wsq += wk * wk
            count += 1
        end
    end
    nna = length(x) - count
    mean = cosine ? 0.0 : mean / wsum
    ss = sxx - 2 * mean * sxw + mean * mean * wsq
    if !(wsum > 0 && ss > 0)
        fill!(res, 0.0)
        return nna, true
    end
    scale = sqrt(ss)
    @inbounds for k in eachindex(x)
        res[k] = isnan(x[k]) ? 0.0 : w[k] * (x[k] - mean) / scale
    end
    nna, false
end

# Type-7 quantile of the non-NaN entries of `v`, using `buf` as workspace. Same arithmetic
# as `quantile_type7`, without allocating.
function _quantile7!(buf::Vector{Float64}, v::AbstractVector{Float64}, p::Float64)
    nf = 0
    @inbounds for i in eachindex(v)
        x = v[i]
        isnan(x) || (buf[nf += 1] = x)
    end
    nf == 0 && return NaN
    b = view(buf, 1:nf)
    h = (nf - 1) * p
    h <= 0 && return _minfinite(b)
    h >= nf - 1 && return _maxfinite(b)
    j = floor(Int, h)
    partialsort!(b, j + 1)
    xlo = b[j + 1]
    xlo + (h - j) * (_minfinite_suffix!(b, j + 2) - xlo)
end

"""
    _prepareColBicor!(res, col, maxPOutliers, fallback, cosine, aux, buf)
        -> (nNAentries, NAmed, zeroMAD)

Port of WGCNA `prepareColBicor`. Steps, matching the C exactly:

1. `med = median(col)`; if `NaN`, zero the column and set `NAmed = true`.
2. `mad = median(|col - med|)`; if zero, apply the `fallback` policy.
3. `ux = (col - med) / (9*mad)`.
4. Winsorize `ux` so its `maxPOutliers` and `1 - maxPOutliers` quantiles land on
   `±0.5` (`RefUX`), separately for the lower and upper tails.
5. `res = (col - med) * (1 - ux^2)^2` (`col * ...` with `cosine`), then divide by its L2
   norm; missing positions become `0.0`.

`fallback`: 1 = none (zero the column, `NAmed = true`), 2 = individual (use
`prepareColCor` for this column, the default), 3 = all (keep zeros, flag `zeroMAD`),
4 = Pearson regardless. `aux` and `buf` are workspace of the column's length.
"""
function _prepareColBicor!(res::AbstractVector{Float64}, col::AbstractVector{Float64},
                           maxPOutliers::Float64, fallback::Int, cosine::Bool,
                           aux::Vector{Float64}, buf::Vector{Float64})
    if fallback == 4
        nna, bad = _prepareColCor!(res, col, cosine)
        return nna, bad, false
    end
    med = _quantile7!(buf, col, 0.5)
    if isnan(med)
        fill!(res, 0.0)
        return 0, true, false
    end
    nna = 0
    @inbounds for k in eachindex(col)
        nna += isnan(col[k])
        aux[k] = abs(col[k] - med)
    end
    mad = _quantile7!(buf, aux, 0.5)
    if mad == 0
        if fallback == 2
            nna, bad = _prepareColCor!(res, col, cosine)
            return nna, bad, true
        end
        fill!(res, 0.0)
        return nna, fallback == 1, true
    end
    denom = 9.0 * mad
    @inbounds for k in eachindex(col)
        aux[k] = (col[k] - med) / denom
    end
    RefUX = 0.5
    lowQ = abs(min(_quantile7!(buf, aux, maxPOutliers), -RefUX))
    hiQ = max(_quantile7!(buf, aux, 1 - maxPOutliers), RefUX)
    center = cosine ? 0.0 : med
    s = 0.0
    @inbounds for k in eachindex(col)
        ck = col[k]
        if isnan(ck)
            res[k] = 0.0
        else
            a = aux[k]
            a = a < 0 ? a * RefUX / lowQ : a * RefUX / hiQ
            abs(a) > 1 && (a = 1.0)
            a = 1 - a * a
            r = (ck - center) * (a * a)
            res[k] = r
            s += r * r
        end
    end
    s = sqrt(s)
    if s == 0
        fill!(res, 0.0)
        return nna, true, false
    end
    @inbounds for k in eachindex(res)
        res[k] /= s
    end
    nna, false, false
end
function _prepareColBicor(col::AbstractVector{Float64}, maxPOutliers::Float64, fallback::Int,
                          cosine::Bool=false)
    n = length(col)
    res = Vector{Float64}(undef, n)
    nna, bad, zeroMAD = _prepareColBicor!(res, col, maxPOutliers, fallback, cosine,
                                          Vector{Float64}(undef, n), Vector{Float64}(undef, n))
    res, nna, bad, zeroMAD
end

# ----------------------------------------------------------------------------
# Pairwise Pearson for a single pair (the "slow" path)
# ----------------------------------------------------------------------------

"""
    _basic2varCor(x, y, cosineX=false, cosineY=false) -> (value, isNA)

Port of WGCNA `basic2variableCorrelation`: Pearson correlation over the
pairwise-complete observations, with the C formulas `varx = Sxx - Sx^2/n` and
`res = (Sxy - Sx*Sy/n) / sqrt(varx*vary)`.
"""
function _basic2varCor(x::AbstractVector{Float64}, y::AbstractVector{Float64},
                       cosineX::Bool=false, cosineY::Bool=false)
    sxy = sx = sy = sxx = syy = 0.0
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
    cosineX && (sx = 0.0)
    cosineY && (sy = 0.0)
    _pair_value(sxy - sx * sy / n, sxx - sx * sx / n, syy - sy * sy / n)
end

# Rounding can push a zero variance below zero, where C's sqrt gives NaN.
function _pair_value(cov::Float64, varx::Float64, vary::Float64)
    (varx == 0 || vary == 0 || !(varx * vary >= 0)) && return NaN, true
    cov / sqrt(varx * vary), false
end

# Port of `basic2variableCorrelation_weighted`.
function _basic2varCor_weighted(x, y, wx, wy, cosineX::Bool, cosineY::Bool)
    xw = xxww = xww = w1 = w1sq = 0.0
    yw = yyww = yww = w2 = w2sq = 0.0
    sxy = swy = swx = sw = 0.0
    n = 0
    @inbounds for k in eachindex(x, y, wx, wy)
        a, b, u, v = x[k], y[k], wx[k], wy[k]
        (isnan(a) || isnan(b) || isnan(u) || isnan(v)) && continue
        n += 1
        ww = u * v
        xw += a * u; xxww += a * a * u * u; xww += a * u * u; w1 += u; w1sq += u * u
        yw += b * v; yyww += b * b * v * v; yww += b * v * v; w2 += v; w2sq += v * v
        sxy += a * b * ww; swx += a * ww; swy += b * ww; sw += ww
    end
    n == 0 && return NaN, true
    mx = cosineX ? 0.0 : xw / w1
    my = cosineY ? 0.0 : yw / w2
    _pair_value(sxy - mx * swy - my * swx + sw * mx * my,
                xxww - 2 * mx * xww + mx * mx * w1sq,
                yyww - 2 * my * yww + my * my * w2sq)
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

# Mirrors threadNAing: NaN for undefined columns, everything else clamped to [-1, 1].
function _finalize_cross!(R::Matrix{Float64}, invalidX, invalidY)
    @inbounds for j in axes(R, 2), i in axes(R, 1)
        R[i, j] = invalidX[i] || invalidY[j] ? NaN : clamp(R[i, j], -1.0, 1.0)
    end
    R
end

function _check_use(use, quick, hasNA)
    if _all_obs(use) && hasNA
        throw(ArgumentError("Missing values present in input. Consider use = \"pairwise.complete.obs\"."))
    end
    quick < 0 && throw(ArgumentError("quick must be non-negative."))
end
# As in R, `use` may be shortened, down to "a" or "p".
_all_obs(use) = !isempty(use) && startswith("all.obs", use) ? true : !isempty(use) && startswith("pairwise.complete.obs", use) ? false :
    throw(ArgumentError("Unrecognized use=\"$use\"; expected \"all.obs\" or \"pairwise.complete.obs\"."))

# ----------------------------------------------------------------------------
# cor: Pearson correlation matrix
# ----------------------------------------------------------------------------

# Weights as a matrix shaped like `X`: a vector weighs samples, and non-finite weights
# mark the observation as missing.
_cor_weights(::Nothing, X, name) = nothing
function _cor_weights(w::AbstractVecOrMat{<:Real}, X, name)
    (w isa AbstractVector ? length(w) == size(X, 1) : size(w) == size(X)) || throw(ArgumentError(
        "$name must be a vector with one entry per row, or a matrix of the same dimensions as the data."))
    any(<(0), w) && throw(ArgumentError("All weights must be non-negative."))
    W = w isa AbstractVector ? repeat(Float64.(w), 1, size(X, 2)) : Matrix{Float64}(w)
    map!(v -> isfinite(v) ? v : NaN, W, W)
end

function _cor_prepare(X::AbstractMatrix{Float64}, W, cosine::Bool)
    nr, nc = size(X)
    M = Matrix{Float64}(undef, nr, nc)
    nNA = zeros(Int, nc)
    invalid = zeros(Bool, nc)
    for j in 1:nc
        res, x = view(M, :, j), view(X, :, j)
        nNA[j], invalid[j] = W === nothing ? _prepareColCor!(res, x, cosine) :
                             _prepareColCor_weighted!(res, x, view(W, :, j), cosine)
    end
    (M=M, nNA=nNA, invalid=invalid)
end

# Recompute pairwise-complete every entry touching a column with more than `quick * n`
# missing values: the upper triangle, or everything when `full`.
function _cor_slow!(R, X, Y, WX, WY, PX, PY, cosineX::Bool, cosineY::Bool, quick, full::Bool, nThreads)
    maxDiffNA = trunc(Int, quick * size(X, 1))
    any(>(maxDiffNA), PX.nNA) || any(>(maxDiffNA), PY.nNA) || return R
    _parallel(size(R, 2), nThreads) do next
        while (j = next()) != 0
            PY.invalid[j] && continue
            y = view(Y, :, j)
            for i in 1:(full ? size(R, 1) : j - 1)
                (PX.invalid[i] || (PX.nNA[i] <= maxDiffNA && PY.nNA[j] <= maxDiffNA)) && continue
                x = view(X, :, i)
                R[i, j] = (WX === nothing ? _basic2varCor(x, y, cosineX, cosineY) :
                    _basic2varCor_weighted(x, y, view(WX, :, i), view(WY, :, j), cosineX, cosineY))[1]
            end
        end
    end
    R
end

"""
    cor(X; use="all.obs", weights_x=nothing, quick=0, cosine=false, nThreads=0)
    cor(X, Y; use=..., weights_x=nothing, weights_y=nothing, quick=0,
        cosine=false, cosineX=cosine, cosineY=cosine, nThreads=0)

Pearson correlation of the columns of `X` (with those of `Y`), matching WGCNA's `cor`.
`use = "all.obs"`, the default as in R, errors if there are missing values;
`"pairwise.complete.obs"`, or `"p"` for short, computes each pair on its common observations.

`weights_x`, `weights_y` hold one non-negative weight per sample, or one per entry; a
non-finite weight drops the observation. When only one is given the other side has unit
weights. `cosine` skips centering. `quick` is the proportion of missing values a column
may have before its pairs are recomputed. `nThreads = 0` means [`WGCNAnThreads`](@ref).

Fully observed pairs come from one matrix product; the rest are recomputed singly,
O(p^2 n) either way but far slower per pair.
"""
function cor(X::AbstractMatrix{<:Real};
             use::AbstractString="all.obs",
             weights_x=nothing, quick::Real=0, cosine::Bool=false, nThreads::Integer=0)
    X = _float(X)
    isempty(X) && throw(ArgumentError("'X' has a zero dimension."))
    _check_use(use, quick, any(isnan, X))
    W = _cor_weights(weights_x, X, "weights_x")
    P = _cor_prepare(X, W, cosine)
    nc = size(X, 2)
    R = Matrix{Float64}(undef, nc, nc)
    mul!(R, transpose(P.M), P.M)
    _cor_slow!(R, X, X, W, W, P, P, cosine, cosine, quick, false, nThreads)
    _finalize!(R, P.invalid)
end

function cor(X::AbstractMatrix{<:Real}, Y::AbstractMatrix{<:Real};
             use::AbstractString="all.obs",
             weights_x=nothing, weights_y=nothing, quick::Real=0,
             cosine::Bool=false, cosineX::Bool=cosine, cosineY::Bool=cosine, nThreads::Integer=0)
    X = _float(X)
    Y = _float(Y)
    (isempty(X) || isempty(Y)) && throw(ArgumentError("an input has a zero dimension."))
    size(X, 1) == size(Y, 1) || throw(ArgumentError("X and Y must have the same number of rows."))
    _check_use(use, quick, any(isnan, X) || any(isnan, Y))
    WX = _cor_weights(weights_x, X, "weights_x")
    WY = _cor_weights(weights_y, Y, "weights_y")
    WX === nothing && WY !== nothing && (WX = ones(size(X)))
    WY === nothing && WX !== nothing && (WY = ones(size(Y)))
    PX, PY = _cor_prepare(X, WX, cosineX), _cor_prepare(Y, WY, cosineY)
    R = Matrix{Float64}(undef, size(X, 2), size(Y, 2))
    mul!(R, transpose(PX.M), PY.M)
    _cor_slow!(R, X, Y, WX, WY, PX, PY, cosineX, cosineY, quick, true, nThreads)
    _finalize_cross!(R, PX.invalid, PY.invalid)
end

"""
    cor1(X; use="all.obs")
    corFast(X, Y=nothing; use="all.obs", quick=0, nThreads=0)

Older names for [`cor`](@ref), kept for scripts. In WGCNA 1.74 `corFast` always errors,
because it passes `quick` in the position of `weights.x`; here it works.
"""
cor1(X::AbstractMatrix{<:Real}; use::AbstractString="all.obs") = cor(X; use=use)
corFast(X::AbstractMatrix{<:Real}, Y::Union{Nothing,AbstractMatrix{<:Real}}=nothing;
        use::AbstractString="all.obs", quick::Real=0, nThreads::Integer=0) =
    Y === nothing ? cor(X; use=use, quick=quick, nThreads=nThreads) :
                    cor(X, Y; use=use, quick=quick, nThreads=nThreads)

# ----------------------------------------------------------------------------
# bicor: robust (median/MAD) correlation matrix
# ----------------------------------------------------------------------------

"""
    bicor(X; use="all.obs", maxPOutliers=1, pearsonFallback="individual",
          quick=0, robustX=true, cosine=false, nThreads=0)
    bicor(X, Y; ..., robustX=true, robustY=true, cosineX=cosine, cosineY=cosine)

Median/MAD ("bicor") correlation matching WGCNA's `bicor`. `maxPOutliers` caps the
proportion of observations treated as outliers on either side of the median. Columns with
zero MAD follow `pearsonFallback` ("none" | "individual" | "all"); `robustX=false` or
`robustY=false` uses Pearson for that side. Pairs whose missing pattern differs from the
per-column pattern are standardized again, one pair at a time, on `nThreads` threads.

As in R, `bicor(X; robustX=false)` is plain `cor(X)`: `quick` and `cosine` are ignored.
"""
function bicor(X::AbstractMatrix{<:Real};
               use::AbstractString="all.obs", maxPOutliers::Real=1,
               pearsonFallback::AbstractString="individual", quick::Real=0,
               robustX::Bool=true, cosine::Bool=false, nThreads::Integer=0)
    X = _float(X)
    isempty(X) && throw(ArgumentError("'X' has a zero dimension."))
    fallback = _bicor_args(use, maxPOutliers, pearsonFallback, quick, any(isnan, X))
    robustX || return cor(X; use=use, nThreads=nThreads)
    mpo = Float64(maxPOutliers)
    P = _bicor_prepare(X, mpo, fallback, cosine, nThreads)
    nc = size(X, 2)
    R = Matrix{Float64}(undef, nc, nc)
    mul!(R, transpose(P.M), P.M)
    _bicor_slow!(R, X, X, P, P, mpo, quick, false, nThreads)
    _finalize!(R, P.invalid)
end

function bicor(X::AbstractMatrix{<:Real}, Y::AbstractMatrix{<:Real};
               use::AbstractString="all.obs", maxPOutliers::Real=1,
               pearsonFallback::AbstractString="individual", quick::Real=0,
               robustX::Bool=true, robustY::Bool=true, cosine::Bool=false,
               cosineX::Bool=cosine, cosineY::Bool=cosine, nThreads::Integer=0)
    X = _float(X)
    Y = _float(Y)
    (isempty(X) || isempty(Y)) && throw(ArgumentError("an input has a zero dimension."))
    size(Y, 1) == size(X, 1) || throw(ArgumentError("X and Y must have the same number of rows."))
    fallback = _bicor_args(use, maxPOutliers, pearsonFallback, quick, any(isnan, X) || any(isnan, Y))
    mpo = Float64(maxPOutliers)
    PX = _bicor_prepare(X, mpo, robustX ? fallback : 4, cosineX, nThreads)
    PY = _bicor_prepare(Y, mpo, robustY ? fallback : 4, cosineY, nThreads)
    R = Matrix{Float64}(undef, size(X, 2), size(Y, 2))
    mul!(R, transpose(PX.M), PY.M)
    _bicor_slow!(R, X, Y, PX, PY, mpo, quick, true, nThreads)
    _finalize_cross!(R, PX.invalid, PY.invalid)
end

function _bicor_args(use, maxPOutliers, pearsonFallback, quick, hasNA)
    _check_use(use, quick, hasNA)
    0 <= maxPOutliers <= 1 || throw(ArgumentError("maxPOutliers must be between 0 and 1."))
    i = findfirst(==(pearsonFallback), ("none", "individual", "all"))
    i === nothing && throw(ArgumentError("Unrecognized pearsonFallback=\"$pearsonFallback\"."))
    i
end

# Column preparation for one side. `fallback` holds the C codes: 1 none, 2 individual,
# 3 all, 4 Pearson for every column. With 3, any zero MAD switches the whole side to 4;
# the pairwise recalculation cannot redo everything, so there an unused 3 becomes 2.
function _bicor_prepare(X::AbstractMatrix{Float64}, mpo::Float64, fallback::Int, cosine::Bool, nThreads)
    nr, nc = size(X)
    M = Matrix{Float64}(undef, nr, nc)
    nNA = zeros(Int, nc)
    invalid = zeros(Bool, nc)
    zeroMAD = zeros(Bool, nc)
    _parallel(nc, nThreads) do next
        aux, buf = Vector{Float64}(undef, nr), Vector{Float64}(undef, nr)
        while (j = next()) != 0
            nNA[j], invalid[j], zeroMAD[j] =
                _prepareColBicor!(view(M, :, j), view(X, :, j), mpo, fallback, cosine, aux, buf)
        end
    end
    fallback == 3 && any(zeroMAD) && return _bicor_prepare(X, mpo, 4, cosine, nThreads)
    (M=M, nNA=nNA, invalid=invalid, fallback=fallback == 3 ? 2 : fallback, cosine=cosine)
end

# Recompute an entry when masking each column by the other's missing values removes more
# than `quick * n` further observations. Undefined pairs become NaN.
function _bicor_slow!(R, X, Y, PX, PY, mpo::Float64, quick, full::Bool, nThreads)
    nr = size(X, 1)
    maxDiffNA = trunc(Int, quick * nr)
    any(>(maxDiffNA), PX.nNA) || any(>(maxDiffNA), PY.nNA) || return R
    _parallel(size(R, 2), nThreads) do next
        x, y, px, py, aux, buf = ntuple(_ -> Vector{Float64}(undef, nr), 6)
        while (j = next()) != 0
            PY.invalid[j] && continue
            for i in 1:(full ? size(R, 1) : j - 1)
                (PX.invalid[i] || (PX.nNA[i] <= maxDiffNA && PY.nNA[j] <= maxDiffNA)) && continue
                n = 0
                @inbounds for k in 1:nr
                    a, b = X[k, i], Y[k, j]
                    gone = isnan(a) | isnan(b)
                    n += gone
                    x[k] = ifelse(gone, NaN, a)
                    y[k] = ifelse(gone, NaN, b)
                end
                redox, redoy = n - PX.nNA[i] > maxDiffNA, n - PY.nNA[j] > maxDiffNA
                redox || redoy || continue
                badx = bady = false
                if redox
                    _, badx, _ = _prepareColBicor!(px, x, mpo, PX.fallback, PX.cosine, aux, buf)
                else
                    copyto!(px, view(PX.M, :, i))
                end
                if redoy
                    _, bady, _ = _prepareColBicor!(py, y, mpo, PY.fallback, PY.cosine, aux, buf)
                else
                    copyto!(py, view(PY.M, :, j))
                end
                s = 0.0
                @inbounds @simd for k in 1:nr
                    s += px[k] * py[k]
                end
                R[i, j] = badx || bady ? NaN : s
            end
        end
    end
    R
end
