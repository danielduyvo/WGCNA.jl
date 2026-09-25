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
  over positions that differ, so a 0-0 position contributes 0 (canonical R)
- `"minkowski"`  -> `(sum(abs(x - y)^p))^(1/p)` for the given `p`, which must
  be positive

Metric names go through R's `pmatch` partial matching, so `"euc"` and `"man"`
resolve, while an ambiguous prefix such as `"m"` is an error. R also tolerates
the `"euclidian"` typo, so that spelling and its unique prefixes select
`"euclidean"`.

Missing values are not imputed: any observation that is `NaN` in either column
propagates a `NaN` dissimilarity, matching R's `dist`.

Complexity: O(n p^2) time and O(p^2) space for p columns and n rows.
"""
function dist(X::AbstractMatrix{<:Real};
              metric::AbstractString="euclidean",
              p::Real=2)
    m = _normalize_metric(metric)
    pf = Float64(p)
    (m == "minkowski" && !(pf > 0)) &&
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

@inline function _pairwise_metric(X::AbstractMatrix{<:Real}, i::Int, j::Int,
                                  m::AbstractString, p::Float64)
    s = 0.0
    if m == "euclidean"
        @inbounds for k in axes(X, 1)
            a = X[k, i]
            b = X[k, j]
            (isnan(a) || isnan(b)) && return NaN
            t = a - b
            s += t * t
        end
        return sqrt(s)
    elseif m == "manhattan"
        @inbounds for k in axes(X, 1)
            a = X[k, i]
            b = X[k, j]
            (isnan(a) || isnan(b)) && return NaN
            s += abs(a - b)
        end
        return s
    elseif m == "binary"
        # R's binary distance: the share of positions holding a disagreement,
        # counting only positions that are not 0-0. Any nonzero counts as set.
        ndisagree = 0
        ncounted = 0
        @inbounds for k in axes(X, 1)
            a = X[k, i]
            b = X[k, j]
            (isnan(a) || isnan(b)) && return NaN
            (a != 0 || b != 0) && (ncounted += 1)
            ((a != 0) != (b != 0)) && (ndisagree += 1)
        end
        return ndisagree / ncounted
    elseif m == "maximum"
        @inbounds for k in axes(X, 1)
            a = X[k, i]
            b = X[k, j]
            (isnan(a) || isnan(b)) && return NaN
            s = max(s, abs(a - b))
        end
        return s
    elseif m == "canberra"
        @inbounds for k in axes(X, 1)
            a = X[k, i]
            b = X[k, j]
            (isnan(a) || isnan(b)) && return NaN
            # Canonical R only accumulates terms whose difference is nonzero,
            # so a 0-0 position contributes 0 rather than a 0/0.
            d = abs(a - b)
            d == 0 && continue
            s += d / (abs(a) + abs(b))
        end
        return s
    else # minkowski
        @inbounds for k in axes(X, 1)
            a = X[k, i]
            b = X[k, j]
            (isnan(a) || isnan(b)) && return NaN
            s += abs(a - b)^p
        end
        return s^(1 / p)
    end
end
