# impute.knn: port of Bioconductor `impute` 1.76.0 (R/allknnimp.R, src/knnimpute.f).
#
# Rows are variables (genes) and columns are samples; NaN marks a missing entry.

"""
    impute_knn(data; k=10, rowmax=0.5, colmax=0.8, maxp=1500, rng_seed=362436069)

Nearest-neighbour imputation matching `impute::impute.knn(...)\$data`. Each missing
entry becomes the mean, over the `k` rows nearest in average squared distance, of
those observed in that column. Rows with more than `rowmax` missing get column
means; a column with more than `colmax` missing is an error. More than `maxp` rows
are first split recursively by two-means clustering, seeded as in R.

Inherited from R: inside that split, missing entries count as 0 when clustering,
and a cluster of `k` or fewer rows keeps those zeros as its "imputed" values. When
column means are needed, the first kept row counts as 0 in the first column's mean.

Not inherited: with `k` or fewer rows R reads outside its arrays and averages in unrelated
values. Here such inputs use every other row as a neighbour.

Complexity: O(q p n) for `q` rows with missing values among `p` rows, `n` columns.
"""
function impute_knn(data::AbstractMatrix{<:Real}; k::Integer=10, rowmax::Real=0.5,
                    colmax::Real=0.8, maxp::Integer=1500, rng_seed::Union{Integer,RRNG}=362436069)
    k >= 1 || throw(ArgumentError("k must be positive."))
    x = Matrix{Float64}(data)
    p, n = size(x)
    miss = Matrix{Bool}(isnan.(x))
    any(>(colmax * p), sum(miss; dims=1)) &&
        throw(ArgumentError("a column has more than $(round(100colmax))% missing values!"))
    any(miss) || return x
    x[miss] .= 0.0

    nmiss = vec(sum(miss; dims=2))
    omit = nmiss .> trunc(rowmax * n)
    keep = .!omit
    any(omit) && @warn "$(count(omit)) rows with more than $(round(100rowmax; digits=1))% entries missing; mean imputation used for these rows"

    xk, mk = x[keep, :], miss[keep, :]
    imp = _knn_impute(xk, mk, Int(k), Int(maxp), _as_rrng(rng_seed))
    if any(omit) || any(isnan, imp)
        # R's mean.miss runs x[imiss] <- 0 with a 0/1 integer mask, which zeroes x[1, 1]
        # rather than the missing entries. This shifts the first column mean.
        any(mk) && (xk[1, 1] = 0.0)
        xbar = Float64[(o = .!view(mk, :, j); any(o) ? sum(view(xk, :, j)[o]) / count(o) : NaN)
                       for j in 1:n]
        _mean_impute!(imp, isnan.(imp), xbar)
        xo = x[omit, :]
        _mean_impute!(xo, miss[omit, :], xbar)
        x[omit, :] = xo
    end
    x[keep, :] = imp
    x
end

function _mean_impute!(x, miss, xbar)
    size(x, 1) > 1 || return x      # R's meanimp leaves a single row alone
    for j in axes(x, 2), i in axes(x, 1)
        miss[i, j] && (x[i, j] = xbar[j])
    end
    x
end

function _knn_impute(x::Matrix{Float64}, miss::AbstractMatrix{Bool}, k::Int, maxp::Int, rng::RRNG)
    p = size(x, 1)
    p <= maxp && return _knn_impute_block(x, miss, k)
    cluster = _two_means_zero_filled(x, rng)
    out = copy(x)
    for c in 1:2
        idx = findall(==(c), cluster)
        length(idx) <= k && continue
        out[idx, :] = _knn_impute(x[idx, :], miss[idx, :], k, maxp, rng)
    end
    out
end

# Average squared distance from `x0` to every row, over jointly observed columns.
# `miss` must be a Matrix{Bool}: a BitMatrix keeps the inner loop from vectorizing.
function _knn_distances!(dis, cnt, x0, miss0, x::Matrix{Float64}, miss::Matrix{Bool})
    fill!(dis, 0.0)
    fill!(cnt, 0)
    @inbounds for j in axes(x, 2)
        miss0[j] && continue
        a = x0[j]
        @simd for i in axes(x, 1)
            ok = !miss[i, j]
            dis[i] += ifelse(ok, (a - x[i, j])^2, 0.0)
            cnt[i] += ok
        end
    end
    @inbounds for i in eachindex(dis)
        dis[i] = cnt[i] > 0 ? dis[i] / cnt[i] : 1e10
    end
    dis
end

function _knn_impute_block(x::Matrix{Float64}, miss::AbstractMatrix{Bool}, k::Int)
    p, n = size(x)
    out = copy(x)
    dis = Vector{Float64}(undef, p)
    cnt = Vector{Int}(undef, p)
    m = min(k + 1, p)
    for i in 1:p
        any(view(miss, i, :)) || continue
        _knn_distances!(dis, cnt, x[i, :], miss[i, :], x, miss)
        # Fortran drops the first of the k+1 nearest, normally row i itself. Ties
        # resolve to the lower row number.
        near = partialsortperm(collect(zip(dis, 1:p)), 1:m)
        for j in 1:n
            miss[i, j] || continue
            s, c = 0.0, 0
            for t in 2:m
                r = near[t]
                miss[r, j] && continue
                s += x[r, j]
                c += 1
            end
            out[i, j] = c > 0 ? s / c : NaN
        end
    end
    out
end

# twomeans.miss as knnimp.split calls it: missing entries are already zero there and
# R derives the mask from the zero-filled matrix, so nothing is treated as missing.
function _two_means_zero_filled(x::Matrix{Float64}, rng::RRNG; maxit::Int=5, tol::Float64=0.001)
    p, n = size(x)
    none = fill(false, p, n)
    start = r_sample(rng, p, 2)
    centers = [x[start[1], :], x[start[2], :]]
    cmiss = [falses(n), falses(n)]
    dist = [Vector{Float64}(undef, p) for _ in 1:2]
    cnt = Vector{Int}(undef, p)
    cluster = Vector{Int}(undef, p)
    dold, ratio = 0.0, 10.0
    for iter in 1:maxit
        ratio > tol || break
        for c in 1:2
            _knn_distances!(dist[c], cnt, centers[c], cmiss[c], x, none)
        end
        dnew = 0.0
        for i in 1:p
            cluster[i] = dist[1][i] < dist[2][i] ? 1 : 2
            dnew += dist[cluster[i]][i]
        end
        dnew == 0 && break
        iter == 1 && (dold = 10dnew)
        ratio = abs(dnew - dold) / dold
        dold = dnew
        for c in 1:2
            idx = findall(==(c), cluster)
            cmiss[c] = fill(isempty(idx), n)
            centers[c] = isempty(idx) ? zeros(n) : Float64[sum(x[i, j] for i in idx) / length(idx) for j in 1:n]
        end
    end
    cluster
end
