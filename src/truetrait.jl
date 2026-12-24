# TrueTrait (R/TrueTrait.R): estimate a trait from noisy surrogates (Klemera 2006).

# y.true1 and y.true2 for scaled surrogates `Z` (rows are samples).
function _truetrait_estimates(Z::Matrix{Float64}, w::Vector{Float64}, skipMissing::Bool)
    skipMissing || return (vec(mean(Z; dims=2)), Z * w)
    y1 = [_mean_narm(r) for r in eachrow(Z)]
    y2 = map(eachrow(Z)) do r
        ok = .!isnan.(r)
        s = sum(w[ok])
        sum(r[ok] .* (w[ok] ./ s))
    end
    (y1, y2)
end

# coef(lm(datX ~ y)): intercept and slope per column, on rows complete throughout.
function _truetrait_coef(X, y)
    ok = [!isnan(y[i]) && !any(isnan, view(X, i, :)) for i in axes(X, 1)]
    any(ok) || throw(ArgumentError("no sample has complete data in datX and y."))
    B = _lm_coef(hcat(ones(count(ok)), y[ok]), X[ok, :])
    (B[1, :], B[2, :])
end

"""
    TrueTrait(datX, y; datXtest=nothing, corFnc="bicor", corOptions=(;),
              LeaveOneOut_CV=false, skipMissingVariables=true, addLinearModel=false,
              variableNames=nothing)

Returns a NamedTuple with `datEstimates` (`y`, `y_true1`..`y_true3`, and `y_lm` with
`addLinearModel`), `SD_ytrue2`, `SD_ytrue3`, `datVariableInfo`, and, when requested,
`datEstimatestest` and `datEstimates_LeaveOneOut_CV`.
"""
function TrueTrait(datX::AbstractMatrix{<:Real}, y::AbstractVector{<:Real}; datXtest=nothing,
                   corFnc="bicor", corOptions=NamedTuple(), LeaveOneOut_CV::Bool=false,
                   skipMissingVariables::Bool=true, addLinearModel::Bool=false, variableNames=nothing)
    X, yv = Matrix{Float64}(datX), Float64.(y)
    n, p = size(X)
    n == length(yv) || throw(ArgumentError("The number of rows of datX does not correspond to the length of y."))
    n > 1 || throw(ArgumentError("TrueTrait needs more than one observation."))
    Xt = datXtest === nothing ? nothing : Matrix{Float64}(datXtest)
    Xt === nothing || size(Xt, 2) == p ||
        throw(ArgumentError("the number of variables in the test data is not the same as in the training data."))
    assoc = _assoc_function(corFnc, corOptions)
    enough = count(!isnan, yv) > 3
    nas(k) = fill(NaN, k)
    zscale(M, c, s) = (M .- c') ./ s'

    center, slope, weights = nas(p), nas(p), nas(p)
    y1, y2, y3 = nas(n), nas(n), nas(n)
    sd2 = sd3 = NaN
    if enough
        r = vec(assoc(X, _colmat(yv)))
        center, slope = _truetrait_coef(X, yv)
        vy = _var_narm(yv)
        w0 = r .^ 2 ./ ((1 .- r .^ 2) .* vy)
        weights = w0 ./ sum(w0)
        Z = zscale(X, center, slope)
        y1, y2 = _truetrait_estimates(Z, weights, skipMissingVariables)
        rc = sum(r .^ 2 ./ sqrt.(1 .- r .^ 2)) / sum(abs.(r) ./ sqrt.(1 .- r .^ 2))
        any(isnan, X) && @warn "datX contains missing values; imputing them before running this function is recommended."
        s2 = _var_narm(y2 .- yv) - (1 - rc^2) / rc^2 * vy / p
        y3 = (Z * w0 .+ yv ./ s2) ./ (sum(w0) + 1 / s2)
        y3 = ifelse.(isnan.(y3), yv, y3)
        sd2 = sqrt(1 - rc^2) / rc * sqrt(vy / p)
        sd3 = _sqrt_nan(sd2^2 / (1 + sd2^2 / s2))
    end
    est = (y=yv, y_true1=y1, y_true2=y2, y_true3=y3)
    lm = nothing
    if addLinearModel
        lm = enough ? _lm_fit(X, yv) : nas(p + 1)
        est = merge(est, (y_lm=_lm_predict(lm, X, yv),))
    end
    out = (datEstimates=est,)

    if Xt !== nothing
        t1, t2 = enough ? _truetrait_estimates(zscale(Xt, center, slope), weights, skipMissingVariables) :
                 (nas(n), nas(n))
        test = (y_true1=t1, y_true2=t2)
        addLinearModel && (test = merge(test, (y_lm=_lm_predict(lm, Xt),)))
        out = merge(out, (datEstimatestest=test,))
    end
    if LeaveOneOut_CV
        l1, l2, ll = nas(n), nas(n), nas(n)
        for i in 1:n
            tr = setdiff(1:n, i)
            r = vec(assoc(X[tr, :], _colmat(yv[tr])))
            c, s = _truetrait_coef(X[tr, :], yv[tr])
            w0 = r .^ 2 ./ (1 .- r .^ 2)
            a, b = _truetrait_estimates(zscale(X[i:i, :], c, s), w0 ./ sum(w0), skipMissingVariables)
            l1[i], l2[i] = a[1], b[1]
            if addLinearModel
                f = _lm_fit(X[tr, :], yv[tr])
                ll[i] = f[1] + sum(X[i, :] .* f[2:end])
            end
        end
        loo = (y_true1=l1, y_true2=l2)
        addLinearModel && (loo = merge(loo, (y_lm=ll,)))
        out = merge(out, (datEstimates_LeaveOneOut_CV=loo,))
    end
    merge(out, (SD_ytrue2=sd2, SD_ytrue3=sd3,
                datVariableInfo=(Variable=variableNames === nothing ? collect(1:p) : collect(variableNames),
                                 center=center, scale=slope, weights_y_true2=weights)))
end

# R's sqrt gives NaN (with a warning) for a negative argument.
_sqrt_nan(x) = x < 0 ? NaN : sqrt(x)

# coef(lm(y ~ X)) on complete rows; aliased terms are NaN.
function _lm_fit(X, y)
    ok = [!isnan(y[i]) && !any(isnan, view(X, i, :)) for i in axes(X, 1)]
    vec(_lm_coef(hcat(ones(count(ok)), X[ok, :]), _colmat(y[ok])))
end

# predict(lm): aliased terms are dropped, rows with missing values give NaN.
function _lm_predict(b, X, y=nothing)
    all(isnan, b) && return fill(NaN, size(X, 1))
    pred = hcat(ones(size(X, 1)), X) * ifelse.(isnan.(b), 0.0, b)
    y === nothing || (pred[isnan.(y)] .= NaN)
    pred
end
