# empiricalBayesLM (R/empiricalBayesLM.R): remove covariates from each column of a data
# matrix, shrinking the regression coefficients towards a common multivariate prior.

function _weighted_var(x, w)
    v1, v2 = sum(w), sum(abs2, w)
    mu = sum(x .* w) / v1
    sum((x .- mu) .^ 2 .* w) / (v1 - v2 / v1)
end

function _col_weighted_means(Y, W, rows)
    [(ok = [i for i in rows if !isnan(Y[i, j])]; sum(Y[i, j] * W[i, j] for i in ok; init=0.0) / sum(W[i, j] for i in ok; init=0.0))
     for j in axes(Y, 2)]
end

# Biweight midcovariance (.bicov).
function _bicov(X)
    n = size(X, 1)
    mx = _colmap(median_type7, X)
    D = X .- mx'
    U = abs.(D ./ (9 .* _colmap(c -> median_type7(abs.(c .- median_type7(c))), X)'))
    A = U .< 1
    top = A .* D .* (1 .- U .^ 2) .^ 2
    bot = vec(sum(A .* (1 .- U .^ 2) .* (1 .- 5 .* U .^ 2); dims=1))
    n .* (top' * top) ./ (bot * bot')
end

function _covariate_matrix(z, n, what)
    M = _colmat(z)
    size(M, 1) == n || throw(ArgumentError("Numbers of rows in data and $what differ."))
    all(isfinite, M) || throw(ArgumentError("All elements of $what must be finite."))
    any(j -> allequal(view(M, :, j)), axes(M, 2)) &&
        throw(ArgumentError("Some columns in $what have zero variance."))
    M
end

_row_indices(::Nothing, n) = collect(1:n)
_row_indices(i::AbstractVector{Bool}, n) = findall(i)
_row_indices(i, n) = collect(Int, i)

"""
    empiricalBayesLM(data, removedCovariates; retainedCovariates=nothing, fitToSamples=nothing,
        weights=nothing, automaticWeights="none", aw_maxPOutliers=0.1, weightType="apriori",
        stopOnSmallWeights=true, minDesignDeviation=1e-10, robustPriors=false, tol=1e-4,
        maxIterations=1000, scaleMeanToSamples=fitToSamples, scaleMeanOfSamples=nothing,
        getOLSAdjustedData=true, getResiduals=true, getFittedValues=true, getWeights=true,
        getEBadjustedData=true)

Adjust the columns of `data` (samples x variables) for `removedCovariates`, protecting
`retainedCovariates`. Fields keep R's names with dots as underscores: `adjustedData`,
`residuals`, `coefficients`, `sigmaSq`, `adjustedData_OLS`, `finalWeights`, and so on.
Coefficient rows are the intercept, retained, then removed covariates.

Covariates must be numeric; expand categories to indicator columns first. R's
`initialFitFunction` (robust fits through other packages) is not ported. With constant
data columns R zeroes unrelated entries of `coefficients`; that is not reproduced.
"""
function empiricalBayesLM(data::AbstractMatrix{<:Real}, removedCovariates::AbstractVecOrMat{<:Real};
        retainedCovariates=nothing, fitToSamples=nothing, weights=nothing,
        automaticWeights::AbstractString="none", aw_maxPOutliers::Real=0.1,
        weightType::AbstractString="apriori", stopOnSmallWeights::Bool=true,
        minDesignDeviation::Real=1e-10, robustPriors::Bool=false, tol::Real=1e-4,
        maxIterations::Integer=1000, scaleMeanToSamples=fitToSamples, scaleMeanOfSamples=nothing,
        getOLSAdjustedData::Bool=true, getResiduals::Bool=true, getFittedValues::Bool=true,
        getWeights::Bool=true, getEBadjustedData::Bool=true)
    Yall = Matrix{Float64}(data)
    n, Nall = size(Yall)
    automaticWeights in ("none", "bicov") || throw(ArgumentError("automaticWeights must be \"none\" or \"bicov\"."))
    weightType in ("apriori", "empirical") || throw(ArgumentError("weightType must be \"apriori\" or \"empirical\"."))
    if automaticWeights == "bicov"
        weightType = "empirical"
        weights = bicovWeights(Yall; maxPOutliers=aw_maxPOutliers)
    end
    apriori = weightType == "apriori"
    removed = _covariate_matrix(removedCovariates, n, "removedCovariates")
    dm = retainedCovariates === nothing ? removed :
         hcat(_covariate_matrix(retainedCovariates, n, "retainedCovariates"), removed)
    nc = size(dm, 2)
    remcols = (nc - size(removed, 2) + 1):nc

    missY = .!isfinite.(Yall)
    any(missY) && @warn "Found missing and/or non-finite data. These will be removed."
    Yall[missY] .= NaN
    Wall = weights === nothing ? ones(n, Nall) : Matrix{Float64}(weights)
    size(Wall) == (n, Nall) || throw(ArgumentError("weights must have the same dimensions as data."))
    all(isfinite, Wall) || throw(ArgumentError("All weights must be present and finite."))
    all(>=(0), Wall) || throw(ArgumentError("All weights must be non-negative."))

    v = _colmap(_var_narm, Yall)
    zeroVar = v .== 0
    keepY = .!(zeroVar .| isnan.(v))
    any(keepY) || throw(ArgumentError("no column of data varies."))
    y, w = Yall[:, keepY], Wall[:, keepY]
    fin = .!isnan.(y)
    if apriori && any(<(1), w[fin])
        stopOnSmallWeights && throw(ArgumentError("Weights must be at least 1 with weightType=\"apriori\". Use weightType=\"empirical\" if weights were determined from data."))
        @warn "Small weights found. This can lead to unreliable fit with weightType=\"apriori\"."
    end
    w[.!fin] .= 0
    N = size(y, 2)

    fit = _row_indices(fitToSamples, n)
    length(fit) >= 3 || throw(ArgumentError("fitToSamples must specify at least 3 samples for the fit."))
    target = _col_weighted_means(y, w, _row_indices(scaleMeanToSamples, n))
    ofRows = _row_indices(scaleMeanOfSamples, n)

    # Standardize responses on the fitted samples, so that one prior suits all columns.
    wr = w[fit, :]
    V1, V2 = vec(sum(wr; dims=1)), vec(sum(abs2, wr; dims=1))
    muY = _col_weighted_means(y, w, fit)
    sdY = [sqrt(sum(wr[k, j] * (y[i, j] - muY[j])^2 for (k, i) in enumerate(fit) if fin[i, j]; init=0.0) /
                (V1[j] - V2[j] / V1[j])) for j in 1:N]
    yScaled = (y .- muY') ./ sdY'
    yr = ifelse.(fin[fit, :], yScaled[fit, :], 0.0)
    dr = dm[fit, :]
    meansDM = (dr' * wr) ./ V1'

    beta = fill(NaN, nc, N)
    betaValid = trues(nc, N)
    sigma = fill(NaN, N)
    valid = trues(N)
    lastError = nothing
    for i in 1:N
        w1, y1 = wr[:, i], yr[:, i]
        C = dr .- meansDM[:, i]'
        kd = [_weighted_var(c, w1) > minDesignDeviation^2 for c in eachcol(C)]
        Ck = C[:, kd]
        xtxInv = try
            any(kd) || throw(SingularException(0))
            _r_solve(Ck' * (Ck .* w1))
        catch err
            err isa SingularException || rethrow()
            lastError = err
            valid[i] = false
            betaValid[:, i] .= false
            continue
        end
        b = xtxInv * (Ck' * (y1 .* w1))
        beta[kd, i] = b
        betaValid[:, i] = kd .& isfinite.(beta[:, i])
        any(betaValid[:, i]) || (valid[i] = false)
        res = y1 .- Ck * b
        sigma[i] = apriori ? sum((w1 .> 0) .* res .^ 2) / (count(>(0), w1) - nc - 1) :
                   sum(w1 .* res .^ 2) / (V1[i] - V2[i] / V1[i] - sum((Ck' * (Ck .* w1 .^ 2)) .* xtxInv))
    end
    all(valid) || @warn "empiricalBayesLM: initial regression failed in $(count(!, valid)) variables." lastError
    any(valid) || throw(ArgumentError("Initial regression model failed for all columns in data."))

    betaEB, sigmaEB = copy(beta), copy(sigma)
    if getEBadjustedData
        B = permutedims(beta[:, valid])
        if robustPriors
            any(isnan, B) && throw(ArgumentError("Some OLS coefficients are missing. Please use non-robust priors."))
            pm, pcov = _colmap(median_type7, B), _bicov(B)
        else
            pm = _colmap(_mean_narm, B)
            pcov = cov(B[[!any(isnan, r) for r in eachrow(B)], :])
        end
        pinv_ = _r_solve(pcov)
        sm, sv = _mean_narm(sigma[valid]), _var_narm(sigma[valid])
        a = sm^2 / sv + 2
        b0 = sm * (a - 1)
        for i in findall(valid)
            w1, y1 = wr[:, i], yr[:, i]
            C = dr .- meansDM[:, i]'
            kd = [_weighted_var(c, w1) > 0 for c in eachcol(C)] .& betaValid[:, i]
            Ck = C[:, kd]
            xtx = Ck' * (Ck .* w1)
            pk = all(kd) ? pinv_ : _r_solve(pcov[kd, kd])
            xty, prior = Ck' * (y1 .* w1), pk * pm[kd]
            dof = apriori ? count(view(fin, fit, i)) - nc + 2a + 1 :
                  V1[i] - V2[i] / V1[i] - sum((Ck' * (Ck .* w1 .^ 2)) .* _r_solve(xtx)) + 2a + 2
            bOld, sOld = beta[kd, i], sigma[i]
            diff, iter = 1.0, 1
            while diff > tol && iter <= maxIterations
                res = y1 .- Ck * bOld
                ss = apriori ? sum(abs2, res[view(fin, fit, i)]) : sum(w1 .* res .^ 2)
                sNew = (ss + 2b0) / dof
                bNew = _r_solve((pk .+ xtx ./ sNew) ./ 2) * (xty ./ sNew .+ prior) ./ 2
                # The denominators are signed in R too, so a negative coefficient never
                # delays convergence.
                diff = max(abs(sNew - sOld) / (sNew + sOld), maximum(abs.(bNew .- bOld) ./ (bNew .+ bOld)))
                isfinite(diff) || throw(ErrorException("empirical Bayes iteration for variable $i became non-finite."))
                bOld, sOld = bNew, sNew
                iter += 1
            end
            iter > maxIterations && @warn "Exceeded maximum number of iterations for variable $i."
            betaEB[kd, i] = bOld
            sigmaEB[i] = sOld
        end
    end

    function expand(M, rows)
        A = fill(NaN, rows, Nall)
        A[:, keepY] = M
        A
    end
    function assemble(bt, sg)
        bf = ifelse.(isnan.(bt), 0.0, bt)
        bf[:, .!valid] .= 0
        fitted(cols) = dm[:, cols] * bf[cols, :] .- sum(meansDM[cols, :] .* bf[cols, :]; dims=1)
        # R leaves columns whose regression failed at their initial value, the raw data.
        fr = ifelse.(valid', fitted(remcols), y)
        resid = (yScaled .- fr) .* sdY'
        shift = (target .- _col_weighted_means(resid, w, ofRows))'
        function finish(M)
            A = expand(M, n)
            A[:, zeroVar] .= 0
            A[missY] .= NaN
            A
        end
        alpha = muY .- [sum(_nn(bt[:, i] .* meansDM[:, i]); init=0.0) for i in 1:N] .* sdY
        coefs = expand(vcat(alpha', bf .* sdY'), nc + 1)
        scaled = expand(vcat(zeros(1, N), bf), nc + 1)
        coefs[2:end, zeroVar] .= 0
        scaled[2:end, zeroVar] .= 0
        (resid=finish(resid), adjusted=finish(resid .+ shift), coef=coefs, coefScaled=scaled,
         sigmaSq=vec(expand((sg .* sdY .^ 2)', 1)), sigmaSqScaled=vec(expand(sg', 1)),
         fitted=getFittedValues ? expand(ifelse.(valid', fitted(1:nc), y) .* sdY' .+ shift, n) : nothing)
    end
    ols = assemble(beta, sigma)
    eb = getEBadjustedData ? assemble(betaEB, sigmaEB) : nothing
    only_eb(f) = eb === nothing ? nothing : f(eb)

    validAll = falses(nc + 1, Nall)
    validAll[1, keepY] .= true
    validAll[2:end, keepY] = betaValid
    finalW = copy(Wall)
    finalW[fit, keepY] = wr
    (adjustedData=only_eb(e -> e.adjusted), residuals=getResiduals ? only_eb(e -> e.resid) : nothing,
     coefficients=only_eb(e -> e.coef), coefficients_scaled=only_eb(e -> e.coefScaled),
     sigmaSq=only_eb(e -> e.sigmaSq), sigmaSq_scaled=only_eb(e -> e.sigmaSqScaled),
     fittedValues=only_eb(e -> e.fitted),
     adjustedData_OLS=getOLSAdjustedData ? ols.adjusted : nothing,
     residuals_OLS=getResiduals ? ols.resid : nothing,
     coefficients_OLS=ols.coef, coefficients_OLS_scaled=ols.coefScaled,
     sigmaSq_OLS=ols.sigmaSq, sigmaSq_OLS_scaled=ols.sigmaSqScaled, fittedValues_OLS=ols.fitted,
     initialWeights=getWeights ? Wall : nothing, finalWeights=getWeights ? finalW : nothing,
     dataColumnValid=keepY, dataColumnWithZeroVariance=zeroVar, coefficientValid=validAll)
end
