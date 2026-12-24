# qvalue (R/qvalue.R): Storey q-values as modified for WGCNA.

"""
    qvalue(p; lambda=[0.05i for i in 0:18], pi0_method="smoother", fdr_level=nothing, robust=false,
           smooth_df=3, smooth_log_pi0=false, rng=54321)

Returns a NamedTuple `(pi0, qvalues, pvalues, lambda)`, plus `fdr_level` and
`significant` when `fdr_level` is given. `pi0_method="bootstrap"` resamples from
`rng`, a seed or an [`RRNG`](@ref); R uses its global stream, so
`set.seed(s); qvalue(p, pi0.method="bootstrap")` corresponds to `rng=s`.

The default `lambda` is a vector of products, not a range, because R's `seq` computes it that way:
`3 * 0.05` exceeds `0.15`, which decides whether p-values equal to 0.15 are counted.
"""
function qvalue(p::AbstractVector{<:Real}; lambda=[0.05i for i in 0:18], pi0_method::AbstractString="smoother",
                fdr_level=nothing, robust::Bool=false, smooth_df::Real=3,
                smooth_log_pi0::Bool=false, rng::Union{Integer,RRNG}=54321)
    pv = Float64.(p)
    m = length(pv)
    m == 0 && throw(ArgumentError("p is empty."))
    all(x -> 0 <= x <= 1, pv) || throw(ArgumentError("p-values not in valid range."))
    lam = Float64.(vec(collect(lambda)))
    1 < length(lam) < 4 &&
        throw(ArgumentError("If length of lambda greater than 1, you need at least 4 values."))
    all(l -> 0 <= l < 1, lam) || throw(ArgumentError("Lambda must be within [0, 1)."))

    pi0s = [count(>=(l), pv) / m / (1 - l) for l in lam]
    if length(lam) == 1
        pi0 = pi0s[1]
    elseif pi0_method == "smoother"
        smooth_log_pi0 && (pi0s = log.(pi0s))
        pi0 = _smooth_spline(lam, pi0s, smooth_df)(maximum(lam))
        smooth_log_pi0 && (pi0 = exp(pi0))
    elseif pi0_method == "bootstrap"
        r = _as_rrng(rng)
        lowest = minimum(pi0s)
        mse = zeros(length(lam))
        for _ in 1:100
            boot = pv[r_sample(r, m, m; replace=true)]
            # Strictly greater here, unlike the estimate above: R does the same.
            mse .+= [(count(>(l), boot) / m / (1 - l) - lowest)^2 for l in lam]
        end
        pi0 = minimum(pi0s[mse .== minimum(mse)])
    else
        throw(ArgumentError("pi0_method must be 'smoother' or 'bootstrap'."))
    end
    pi0 = min(pi0, 1.0)
    pi0 > 0 || throw(ArgumentError("The estimated pi0 <= 0. Check that you have valid p-values or use another lambda method."))
    fdr_level === nothing || 0 < fdr_level <= 1 ||
        throw(ArgumentError("fdr_level must be within (0, 1]."))

    u = sortperm(pv)
    # Number of p-values <= each one. R ranks through factor(), which treats values
    # agreeing to 15 significant digits as equal.
    lab = [@sprintf("%.15g", x) for x in pv]
    v = Vector{Int}(undef, m)
    i = 1
    while i <= m
        j = i
        while j < m && lab[u[j + 1]] == lab[u[i]]
            j += 1
        end
        v[u[i:j]] .= j
        i = j + 1
    end
    q = robust ? pi0 .* m .* pv ./ (v .* (1 .- (1 .- pv) .^ m)) : pi0 .* m .* pv ./ v
    q[u[m]] = min(q[u[m]], 1.0)
    for i in (m - 1):-1:1
        q[u[i]] = min(q[u[i]], q[u[i + 1]], 1.0)
    end
    out = (pi0=pi0, qvalues=q, pvalues=pv, lambda=lam)
    fdr_level === nothing ? out :
        merge(out, (fdr_level=fdr_level, significant=q .<= fdr_level))
end
