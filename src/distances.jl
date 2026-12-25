# Pairwise dissimilarities feeding the hierarchical clustering.
#
# Mirrors R's `stats::dist`, which WGCNA uses to build clustering inputs. WGCNA
# itself normally hands `hclust` a topological-overlap dissimilarity, but the
# oracle's own helpers (and downstream users) also cluster on metric distances,
# so the common metrics are provided here.

const _DIST_METRICS = ("euclidean", "manhattan", "binary", "maximum",
                       "canberra", "minkowski")

# R's `dist` matches `pmatch(method, "euclidian")` before consulting the method
# table, as a long-standing typo tolerance. That is why "euclidian" and any
# unique prefix of it ("euclid", "euc") select euclidean. Note that R's `dist`
# does *not* accept "cityblock" or "chebyshev" -- those are not aliases here.
const _DIST_TYPO = "euclidian"

# Normalize an R-style metric name: the typo tolerance first, then R's `pmatch`
# partial matching over the method table.
function _normalize_metric(metric::AbstractString)
    m = lowercase(String(metric))
    if !isempty(m) && (m == _DIST_TYPO || startswith(_DIST_TYPO, m))
        return "euclidean"
    end
    exact = findfirst(==(m), _DIST_METRICS)
    exact === nothing || return _DIST_METRICS[exact]
    hits = findall(x -> startswith(x, m), _DIST_METRICS)
    if length(hits) > 1
        throw(ArgumentError("Ambiguous distance metric \"$metric\"; matches $(join(_DIST_METRICS[hits], ", "))."))
    elseif isempty(hits)
        throw(ArgumentError("Unrecognized metric=\"$metric\"; expected one of $(join(_DIST_METRICS, ", "))."))
    end
    _DIST_METRICS[hits[1]]
end

"""
    dist(X; metric="euclidean", p=2) -> Matrix{Float64}

Pairwise dissimilarities between the columns of `X` (rows are observations,
columns are objects), returning a symmetric matrix with a zero diagonal.

`metric` is one of R's `dist` metrics:

- `"euclidean"`  -> `sqrt(sum((x - y)^2))`
- `"manhattan"`  -> `sum(abs(x - y))`
- `"binary"`     -> the share of positions holding a disagreement, counting only
  positions that are not 0-0; any nonzero counts as set
- `"maximum"`    -> `max(abs(x - y))`
- `"canberra"`   -> `sum(abs(x - y) / (abs(x) + abs(y)))`, accumulated only
  over positions that are not 0-0, which count as missing
- `"minkowski"`  -> `(sum(abs(x - y)^p))^(1/p)` for the given `p`, which must
  be positive

Metric names go through R's `pmatch` partial matching, so `"euc"` and `"man"`
resolve, while an ambiguous prefix such as `"m"` is an error. R also tolerates
the `"euclidian"` typo, so that spelling and its unique prefixes select
`"euclidean"`.

Observations that are `NaN` in either column are left out, and as in R's `dist` a sum over
the rest is scaled up in proportion. Without any complete observation the result is `NaN`.

Complexity: O(n p^2) time and O(p^2) space for p columns and n rows.
"""
function dist(X::AbstractMatrix{<:Real};
              metric::AbstractString="euclidean",
              p::Real=2)
    m = _normalize_metric(metric)
    pf = Float64(p)
    (m == "minkowski" && !(0 < pf < Inf)) &&
        throw(ArgumentError("distance(): invalid p"))
    np = size(X, 2)
    d = Matrix{Float64}(undef, np, np)
    for j in 1:np
        d[j, j] = 0.0
        for i in (j + 1):np
            v = _pairwise_metric(X, i, j, m, pf)
            d[i, j] = v
            d[j, i] = v
        end
    end
    d
end

function _pairwise_metric(X::AbstractMatrix{<:Real}, i::Int, j::Int, m::AbstractString, p::Float64)
    m == "euclidean" && return sqrt(_sum_present((a, b) -> abs2(a - b), X, i, j))
    m == "manhattan" && return _sum_present((a, b) -> abs(a - b), X, i, j)
    m == "minkowski" && return _sum_present((a, b) -> abs(a - b)^p, X, i, j)^(1 / p)
    m == "canberra" && return _sum_present((a, b) -> abs(a - b) / (abs(a) + abs(b)), X, i, j)      # 0-0 gives NaN
    # binary: share of the positions with a nonzero value where only one is nonzero
    largest, n, set, differ = 0.0, 0, 0, 0
    @inbounds for k in axes(X, 1)
        a, b = X[k, i], X[k, j]
        (isnan(a) || isnan(b)) && continue
        n += 1
        largest = max(largest, abs(a - b))
        set += (a != 0) | (b != 0)
        differ += (a != 0) != (b != 0)
    end
    n == 0 ? NaN : m == "maximum" ? largest : set == 0 ? 0.0 : differ / set
end

# Sum of f(a, b) over the rows of columns i and j where it is defined, scaled up to all rows.
@inline function _sum_present(f, X, i, j)
    s, n = 0.0, 0
    @inbounds for k in axes(X, 1)
        v = f(X[k, i], X[k, j])
        isnan(v) || (s += v; n += 1)
    end
    n == 0 ? NaN : n == size(X, 1) ? s : s / (n / size(X, 1))
end
