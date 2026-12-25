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
    corAndPvalue(x, y=nothing; use="pairwise.complete.obs", alternative="two.sided", kwargs...)
        -> (cor, p, Z, t, nObs)

Correlations with Student p-values, Fisher Z, t statistics and the number of samples present in both columns.
`kwargs` go to [`cor`](@ref); as in R, `nObs` does not take weights into account.
"""
corAndPvalue(x, y=nothing; use::AbstractString="pairwise.complete.obs", alternative::AbstractString="two.sided", kwargs...) =
    _cor_and_pvalue(cor, :cor, x, y, alternative; use=use, kwargs...)

"[`corAndPvalue`](@ref) with [`bicor`](@ref); the correlations are named `bicor`."
bicorAndPvalue(x, y=nothing; use::AbstractString="pairwise.complete.obs", alternative::AbstractString="two.sided", kwargs...) =
    _cor_and_pvalue(bicor, :bicor, x, y, alternative; use=use, kwargs...)

function _cor_and_pvalue(f, name, x, y, alternative; options...)
    tail = _match_arg_alternative(alternative)
    X = _as_matrix(x)
    Y = y === nothing ? X : _as_matrix(y)
    C = y === nothing ? f(X; options...) : f(X, Y; options...)
    N = Float64.(.!isnan.(X))' * Float64.(.!isnan.(Y))
    root(n) = sqrt(max(n - 2, 0))           # correlations of fewer than two samples are NaN already
    Z = ((c, n) -> 0.5 * log((1 + c) / (1 - c)) * root(n)).(C, N)
    T = ((c, n) -> root(n) * (tail == "two.sided" ? abs(c) : c) / sqrt(1 - c^2)).(C, N)
    P = ((t, n) -> _pt_cdf(t, n - 2; lower_tail=tail == "less")).(T, N)
    tail == "two.sided" && (P .*= 2)
    NamedTuple{(name, :p, :Z, :t, :nObs)}((C, P, Z, T, N))
end
