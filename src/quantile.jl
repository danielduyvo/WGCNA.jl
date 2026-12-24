# Quantile / order-statistic kernels with R type-7 (default) and type-1 semantics.
#
# Numerical-equivalence contract
# ------------------------------
# Every entry here is written so its *value* equals R's value to full Float64
# precision (bit-identical for the type-7 interpolation, whose exact R expression
# we reproduce). NAs are dropped before quantile computation, matching R/WGCNA.
#
# R type-7 (R `quantile(v, p)`, the default):
#     h = (n-1)*p ;  j = floor(h) ;  gamma = h - j ;
#     q = x[j+1] + gamma*(x[j+2] - x[j+1])     # 1-based order statistics
# R's exact arithmetic (src/library/stats/R/quantile.R) is
#     q = x[j+1];  q = q + gamma * (x[j+2] - q)
# which we reproduce bit-for-bit.
#
# R type-1 (R `quantile(v, p, type=1)`, and R's `median(...)` is type-7 at p=1/2):
#     smallest x[i] (1-based) with p <= i/n  =>  index = ceil(n*p)
#
# All kernels are O(n)-expected via Julia-native `partialsort!` (an in-place
# quickselect). The returned *values* never depend on tie-breaking; hence Julia's
# select is interchangeable with R's C `pivot` quickselect for exactness.

"""
    _finite_prefix!(v::AbstractVector{Float64}) -> (Int, Vector{Float64})

Compact the finite (non-NaN) entries of `v` into a fresh vector (NAs dropped),
returning `(nfinite, compacted)`. O(n) time, O(n) space.
"""
function _finite_prefix!(v::AbstractVector{Float64})
    n = length(v)
    scratch = Vector{Float64}(undef, n)
    j = 0
    @inbounds for i in 1:n
        x = v[i]
        if !isnan(x)
            j += 1
            scratch[j] = x
        end
    end
    (j, resize!(scratch, j))
end

"""
    quantile_type7(v::AbstractVector{Float64}, p::Real) -> Float64

R-default (type-7) quantile of the finite entries of `v`. Returns `NaN` when
there are no finite entries. Bit-identical to R's `quantile(v, p)` on the same
finite values: O(n) expected time, O(n) space.
"""
function quantile_type7(v::AbstractVector{Float64}, p::Real)
    0 <= p <= 1 || throw(ArgumentError("p must be in [0, 1]"))
    nf, scratch = _finite_prefix!(v)
    nf == 0 && return NaN
    h = (nf - 1) * Float64(p)
    h <= 0 && return _minfinite(scratch)    # p == 0 or nf == 1
    h >= nf - 1 && return _maxfinite(scratch)  # p == 1
    j = floor(Int, h)                          # 0-based
    gamma = h - j
    # two adjacent order statistics (1-based j+1, j+2)
    partialsort!(scratch, j + 1)               # scratch[j+1] = (j+1)-th smallest
    xlo = scratch[j + 1]
    xhi = _minfinite_suffix!(scratch, j + 2)   # min over {j+2..nf} = (j+2)-th o.s.
    # R's exact expression:
    #   q = x[j+1];  q = q + gamma * (x[j+2] - q)
    xlo + gamma * (xhi - xlo)
end

"""
    median_type7(v::AbstractVector{Float64}) -> Float64

R-default median of the finite entries (type-7 at p=1/2), bit-identical to R.
O(n) expected.
"""
median_type7(v::AbstractVector{Float64}) = quantile_type7(v, 0.5)

"""
    quantile_type1(v::AbstractVector{Float64}, p::Real) -> Float64

R `quantile(v, p, type=1)` of the finite entries: smallest `x[i]` with
`p <= i/n` (index `ceil(n*p)`). `NaN` if no finite entries. O(n) expected.
"""
function quantile_type1(v::AbstractVector{Float64}, p::Real)
    0 <= p <= 1 || throw(ArgumentError("p must be in [0, 1]"))
    nf, scratch = _finite_prefix!(v)
    nf == 0 && return NaN
    p == 0 && return _minfinite(scratch)
    i = max(ceil(Int, nf * Float64(p)), 1)
    partialsort!(scratch, i)
    scratch[i]
end

"""
    _orderstat_2!(v::AbstractVector{Float64}, r::Int) -> (Float64, Float64)

Return `(r, r+1)`-th smallest of the first `r+1`-relevant entries of `v`
(1-based order statistics `r`, `r+1`). Mutates `v`. Requires `1 <= r < length(v)`.
O(n) expected.
"""
function _orderstat_2!(v::AbstractVector{Float64}, r::Int)
    partialsort!(v, r + 1)                     # v[r+1] = (r+1)-th smallest
    x1 = v[r]
    x2 = @view v[(r + 1):end]
    x2 = _minfinite(x2)                        # min of the suffix = (r+2)-th o.s.
    x1, x2
end

# -- min/max helpers over a pre-compacted (finite) vector ----------------------

function _minfinite(v::AbstractVector{Float64})
    m = v[1]
    @inbounds for i in 2:length(v)
        m = min(m, v[i])
    end
    m
end

function _maxfinite(v::AbstractVector{Float64})
    m = v[1]
    @inbounds for i in 2:length(v)
        m = max(m, v[i])
    end
    m
end

function _minfinite_suffix!(v::AbstractVector{Float64}, first::Int)
    m = v[first]
    @inbounds for i in first + 1:length(v)
        m = min(m, v[i])
    end
    m
end

# -- column-wise quantile kernels (WGCNA C `colQuantile` / `rowQuantile`) -------

"""
    colQuantileC_type7(X::AbstractMatrix{Float64}, p::Real) -> Vector{Float64}

Column-wise type-7 quantile, ignoring NAs: `quantile(X[:, j], p)` for each column.
O(m·n) time, O(m) space.
"""
function colQuantileC_type7(X::AbstractMatrix{Float64}, p::Real)
    m, n = size(X)
    out = Vector{Float64}(undef, n)
    @inbounds for j in 1:n
        col = @view X[:, j]
        out[j] = quantile_type7(col, p)
    end
    out
end

"""
    rowQuantileC_type7(X::AbstractMatrix{Float64}, p::Real) -> Vector{Float64}

Row-wise type-7 quantile, ignoring NAs. O(m·n) time, O(n) space.
"""
function rowQuantileC_type7(X::AbstractMatrix{Float64}, p::Real)
    m, n = size(X)
    out = Vector{Float64}(undef, m)
    for i in 1:m
        out[i] = quantile_type7(view(X, i, :), p)
    end
    out
end

# R's names. The arguments and results are those of the `_type7` functions.
const colQuantileC = colQuantileC_type7
const rowQuantileC = rowQuantileC_type7
