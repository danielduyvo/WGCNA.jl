# qvalue (M7).

function qvalue(p::AbstractVector{<:Real}; lambda=collect(0.0:0.05:0.90),
                pi0_method::AbstractString="smoother", fdr_level=nothing,
                robust::Bool=false, smooth_df::Real=3,
                smooth_log_pi0::Bool=false)
    pp = Float64.(p)
    m = length(pp)
    any(x -> x < 0 || x > 1, pp) && throw(ArgumentError("p-values not in valid range."))
    lamb = Float64.(lambda)
    if length(lamb) > 1 && length(lamb) < 4
        throw(ArgumentError("If length of lambda greater than 1, you need at least 4 values."))
    end
    if length(lamb) > 1 && (minimum(lamb) < 0 || maximum(lamb) >= 1)
        throw(ArgumentError("Lambda must be within [0, 1)."))
    end

    if length(lamb) == 1
        lam = lamb[1]
        (lam < 0 || lam >= 1) && throw(ArgumentError("Lambda must be within [0, 1)."))
        pi0 = mean(pp .>= lam) / (1 - lam)
        pi0 = min(pi0, 1.0)
    else
        pi0v = [mean(pp .>= l) / (1 - l) for l in lamb]
        if pi0_method == "smoother"
            if smooth_log_pi0
                pi0v = log.(pi0v)
            end
            # Approximate smooth.spline with a cubic polynomial fit (degree 3).
            # Divergence: R uses smooth.spline(df=smooth_df); this is a coarse
            # approximation and will not match R's pi0 exactly.
            A = hcat(ones(length(lamb)), lamb, lamb.^2, lamb.^3)
            coef = A \ pi0v
            pi0 = coef[1] + coef[2]*maximum(lamb) + coef[3]*maximum(lamb)^2 + coef[4]*maximum(lamb)^3
            if smooth_log_pi0
                pi0 = exp(pi0)
            end
            pi0 = min(pi0, 1.0)
        elseif pi0_method == "bootstrap"
            minpi0 = minimum(pi0v)
            mse = zeros(length(lamb))
            for _ in 1:100
                pboot = [pp[rand(1:m)] for _ in 1:m]
                pi0boot = [mean(pboot .>= l) / (1 - l) for l in lamb]
                mse .+= (pi0boot .- minpi0).^2
            end
            pi0 = minimum(pi0v[mse .== minimum(mse)])
            pi0 = min(pi0, 1.0)
        else
            throw(ArgumentError("pi0.method must be 'smoother' or 'bootstrap'."))
        end
    end
    if pi0 <= 0
        throw(ArgumentError("The estimated pi0 <= 0."))
    end
    if fdr_level !== nothing && (fdr_level <= 0 || fdr_level > 1)
        throw(ArgumentError("fdr.level must be within (0, 1]."))
    end

    u = sortperm(pp)
    # qvalue.rank
    fc = pp  # values
    # compute ranks as cumulative counts
    sortedp = sort(pp)
    # number of observations <= each p
    ranks = [searchsortedlast(sortedp, pp[i]) for i in 1:m]
    # Actually R's qvalue.rank returns count of observations <= x (with ties handled by cumsum of tabulate)
    # The above searchsortedlast gives last index = count <= x, matches for ties? searchsortedlast returns last position, = count <=. Good.
    v = Float64.(ranks)

    qvals = pi0 .* m .* pp ./ v
    if robust
        qvals = pi0 .* m .* pp ./ (v .* (1 .- (1 .- pp).^m))
    end
    qvals[u[m]] = min(qvals[u[m]], 1.0)
    for i in (m-1):-1:1
        qvals[u[i]] = min(qvals[u[i]], qvals[u[i+1]], 1.0)
    end

    if fdr_level !== nothing
        return (pi0=pi0, qvalues=qvals, pvalues=pp, fdr_level=fdr_level,
                significant=(qvals .<= fdr_level), lambda=lamb)
    else
        return (pi0=pi0, qvalues=qvals, pvalues=pp, lambda=lamb)
    end
end