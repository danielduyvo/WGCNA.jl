# corAndPvalue / bicorAndPvalue (M7).

# Student-t distribution function. The smaller tail is computed directly, so tiny
# p-values keep full relative precision.
function _pt_cdf(t::Real, df::Real; lower_tail::Bool=true)
    (isnan(t) || !isfinite(df) || df <= 0) && return NaN
    isinf(t) && return (t > 0) == lower_tail ? 1.0 : 0.0
    # beta_inc returns the integral and its complement; near t = 0 only the latter's
    # argument, t^2/(df+t^2), is represented accurately.
    tail = 0.5 * (t * t < df ? beta_inc(0.5, df / 2, t * t / (df + t * t))[2] :
                               beta_inc(df / 2, 0.5, df / (df + t * t))[1])
    (t > 0) == lower_tail ? 1 - tail : tail
end

function _match_arg_alternative(a::AbstractString)
    opts = ["two.sided", "less", "greater"]
    matches = [o for o in opts if startswith(o, String(a))]
    length(matches) == 1 || throw(ArgumentError("alternative must be one of " * join(opts, ", ")))
    return matches[1]
end

function _as_matrix(x)
    if x isa AbstractMatrix
        return Matrix{Float64}(x)
    elseif x isa AbstractVector
        return reshape(Float64.(x), :, 1)
    else
        return Matrix{Float64}(x)
    end
end

"""
    corAndPvalue(x; y=nothing, use="pairwise.complete.obs", alternative="two.sided", kwargs...)

R's `corAndPvalue`. Returns a NamedTuple (cor, p, Z, t, nObs).
"""
function corAndPvalue(x, y=nothing; use::AbstractString="pairwise.complete.obs",
                      alternative::AbstractString="two.sided", kwargs...)
    ia = _match_arg_alternative(alternative)
    X = _as_matrix(x)
    corMat = if y === nothing
        cor(X; use=use, kwargs...)
    else
        Y = _as_matrix(y)
        cor(X, Y; use=use, kwargs...)
    end
    finMat = .!isnan.(X)
    if y === nothing
        np = (finMat' * finMat)
    else
        Y = _as_matrix(y)
        finY = .!isnan.(Y)
        np = (finMat' * finY)
    end
    np = Float64.(np)
    # Z, T, p elementwise
    Z = similar(corMat, Float64)
    Tt = similar(corMat, Float64)
    P = similar(corMat, Float64)
    for i in eachindex(corMat)
        c = corMat[i]
        n = np[i]
        # Z
        if c == 1.0
            Z[i] = Inf
        elseif c == -1.0
            Z[i] = -Inf
        else
            Z[i] = 0.5 * log((1 + c) / (1 - c)) * sqrt(max(n - 2, 0))      # without data c is NaN
        end
        denom = sqrt(1 - c*c)
        if ia == "two.sided"
            Ti = (denom == 0 || n <= 2) ? (c >= 0 ? Inf : -Inf) : sqrt(n - 2) * abs(c) / denom
            Tt[i] = Ti
            P[i] = 2 * _pt_cdf(Ti, n - 2; lower_tail=false)
        elseif ia == "less"
            Ti = (denom == 0 || n <= 2) ? (c >= 0 ? Inf : -Inf) : sqrt(n - 2) * c / denom
            Tt[i] = Ti
            P[i] = _pt_cdf(Ti, n - 2; lower_tail=true)
        else
            Ti = (denom == 0 || n <= 2) ? (c >= 0 ? Inf : -Inf) : sqrt(n - 2) * c / denom
            Tt[i] = Ti
            P[i] = _pt_cdf(Ti, n - 2; lower_tail=false)
        end
    end
    return (cor=corMat, p=P, Z=Z, t=Tt, nObs=np)
end

function bicorAndPvalue(x, y=nothing; use::AbstractString="pairwise.complete.obs",
                        alternative::AbstractString="two.sided", kwargs...)
    ia = _match_arg_alternative(alternative)
    X = _as_matrix(x)
    corMat = if y === nothing
        bicor(X; use=use, kwargs...)
    else
        Y = _as_matrix(y)
        bicor(X, Y; use=use, kwargs...)
    end
    finMat = .!isnan.(X)
    if y === nothing
        np = (finMat' * finMat)
    else
        Y = _as_matrix(y)
        finY = .!isnan.(Y)
        np = (finMat' * finY)
    end
    np = Float64.(np)
    Z = similar(corMat, Float64)
    Tt = similar(corMat, Float64)
    P = similar(corMat, Float64)
    for i in eachindex(corMat)
        c = corMat[i]
        n = np[i]
        if c == 1.0
            Z[i] = Inf
        elseif c == -1.0
            Z[i] = -Inf
        else
            Z[i] = 0.5 * log((1 + c) / (1 - c)) * sqrt(max(n - 2, 0))      # without data c is NaN
        end
        denom = sqrt(1 - c*c)
        if ia == "two.sided"
            Ti = (denom == 0 || n <= 2) ? (c >= 0 ? Inf : -Inf) : sqrt(n - 2) * abs(c) / denom
            Tt[i] = Ti
            P[i] = 2 * _pt_cdf(Ti, n - 2; lower_tail=false)
        elseif ia == "less"
            Ti = (denom == 0 || n <= 2) ? (c >= 0 ? Inf : -Inf) : sqrt(n - 2) * c / denom
            Tt[i] = Ti
            P[i] = _pt_cdf(Ti, n - 2; lower_tail=true)
        else
            Ti = (denom == 0 || n <= 2) ? (c >= 0 ? Inf : -Inf) : sqrt(n - 2) * c / denom
            Tt[i] = Ti
            P[i] = _pt_cdf(Ti, n - 2; lower_tail=false)
        end
    end
    return (bicor=corMat, p=P, Z=Z, t=Tt, nObs=np)
end
