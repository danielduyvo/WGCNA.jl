# votingLinearPredictor and the quick gene predictor it shares with
# nearestCentroidPredictor (R/votingLinearPredictor.R).

# Fold sizes: as equal as possible, the smaller folds first.
function _cv_bins(n::Int, folds::Int)
    small, larger = divrem(n, folds)
    ends = cumsum(vcat(fill(small, folds - larger), fill(small + 1, larger)))
    [(i == 1 ? 1 : ends[i - 1] + 1):ends[i] for i in 1:folds]
end

function _quick_voting(x, xtest; nPredictorGenes::Int=20, power::Real=3)
    p = size(x, 2)
    k = min(nPredictorGenes, p - 1)
    mu = _colmap(_mean_narm, x)
    sdv = sqrt.(_colmap(c -> _mean_narm(c .^ 2), x) .- mu .^ 2)
    Z, Zt = (x .- mu') ./ sdv', (xtest .- mu') ./ sdv'
    sig = _bicor(Z, Z)
    pred = Matrix{Float64}(undef, size(xtest, 1), p)
    for g in 1:p
        use = sortperm(sig[:, g]; by=v -> isnan(v) ? Inf : -v)[2:(k + 1)]
        w = sig[use, g] .* abs.(sig[use, g]) .^ (power - 1)
        fit = Z[:, use] * w
        pred[:, g] = (Zt[:, use] * w) ./ sqrt(mean(abs2, fit)) .* sdv[g] .+ mu[g]
    end
    pred
end

# (dCV/dTS)^power capped at 1: down-weights features predicted worse in the test set
# than in 10-fold cross-validation of the training set.
function _validation_weights(x, xtest, power::Real, rng::RRNG)
    n, folds = size(x, 1), 10
    n >= folds || throw(ArgumentError("weighting by prediction needs at least $folds samples."))
    ord = r_sample(rng, n)
    cv, test = similar(x), zeros(size(xtest))
    for bin in _cv_bins(n, folds)
        oob = ord[bin]
        pr = _quick_voting(x[setdiff(1:n, oob), :], vcat(x[oob, :], xtest))
        cv[oob, :] = pr[1:length(oob), :]
        test .+= pr[(length(oob) + 1):end, :]
    end
    test ./= folds
    rms(d) = sqrt.(_colmap(c -> _mean_narm(c .^ 2), d))
    dCV, dTS = rms(cv .- x), rms(test .- xtest)
    dTS[dTS .== 0] .= minimum(dTS[dTS .> 0])
    min.((dCV ./ dTS) .^ power, 1.0)
end

"""
    votingLinearPredictor(x, y; xtest=nothing, classify=false, CVfold=0, randomSeed=12345,
        assocFnc="cor", assocOptions=(;), featureWeightPowers=0, priorWeights=nothing,
        weighByPrediction=0, nFeatures_hi=nothing, nFeatures_lo=nothing,
        dropUnusedDimensions=true, rng=RRNG(randomSeed))

Predict the columns of `y` as association-weighted votes of the columns of `x`.
Returns `predicted`, `weightBase`, `variableImportance`, and `predictedTest` /
`CVpredicted` when requested. Predictions are samples x traits x powers, with
length-one dimensions dropped unless `dropUnusedDimensions=false`.

`rng` is the stream for `weighByPrediction` outside cross-validation, where R uses its
global one; with `CVfold > 0` both start from `randomSeed`, as in R.

Survival responses are not supported. Two R defects are not reproduced: R rejects
every vector `priorWeights`, and fills `variableImportance` in the wrong order when
there is more than one trait.
"""
function votingLinearPredictor(x::AbstractMatrix{<:Real}, y::AbstractVecOrMat; xtest=nothing,
                               classify::Bool=false, CVfold::Integer=0, randomSeed::Integer=12345,
                               assocFnc="cor", assocOptions=NamedTuple(), featureWeightPowers=0,
                               priorWeights=nothing, weighByPrediction::Real=0, nFeatures_hi=nothing,
                               nFeatures_lo=nothing, dropUnusedDimensions::Bool=true,
                               rng::RRNG=RRNG(randomSeed))
    X = Matrix{Float64}(x)
    n, p = size(X)
    Xt = xtest === nothing ? nothing : Matrix{Float64}(xtest)
    Xt === nothing || size(Xt, 2) == p ||
        throw(ArgumentError("Number of learning and testing predictors (columns of x, xtest) must equal."))
    ymat = y isa AbstractVector ? reshape(y, :, 1) : y
    size(ymat, 1) == n || throw(ArgumentError("Number of observations in x and y must equal."))
    T = size(ymat, 2)
    ylev = classify ? [sort(unique(ymat[:, t])) for t in 1:T] : nothing
    Y = classify ? Float64[searchsortedfirst(ylev[t], ymat[i, t]) for i in 1:n, t in 1:T] :
        Matrix{Float64}(ymat)
    powers = Float64.(vec(collect(featureWeightPowers)))
    P = length(powers)
    weighByPrediction > 0 && Xt === nothing &&
        throw(ArgumentError("weighting by prediction is not possible without xtest."))

    CV = nothing
    if CVfold > 0
        CV = fill(NaN, n, T, P)
        ord = r_sample(rng, n)
        for bin in _cv_bins(n, min(Int(CVfold), n))
            oob = ord[bin]
            tr = setdiff(1:n, oob)
            pr = votingLinearPredictor(X[tr, :], Y[tr, :]; xtest=X[oob, :], assocFnc=assocFnc,
                assocOptions=assocOptions, featureWeightPowers=powers, priorWeights=priorWeights,
                nFeatures_hi=nFeatures_hi, nFeatures_lo=nFeatures_lo, dropUnusedDimensions=false, rng=rng)
            CV[oob, :, :] = pr.predictedTest
        end
    end

    sdx, mx = _colmap(_sd_narm, X), _colmap(_mean_narm, X)
    bad = .!(sdx .> 0)
    Z = _r_scale(X)
    Z[:, bad] .= 0
    Zt = Xt === nothing ? nothing : (Xt .- mx') ./ sdx'
    Zt === nothing || (Zt[:, bad] .= 0)
    my, sy = _colmap(_mean_narm, Y), _colmap(_sd_narm, Y)
    all(isfinite, sy) || throw(ArgumentError("not all standard deviations of the given traits are finite."))
    all(>(0), sy) || throw(ArgumentError("Some of the given traits have variance zero."))

    prior = priorWeights === nothing ? ones(T, P, p) :
            ndims(priorWeights) == 1 ? [Float64(priorWeights[v]) for _ in 1:T, _ in 1:P, v in eachindex(priorWeights)] :
            ndims(priorWeights) == 2 ? [Float64(priorWeights[q, v]) for _ in 1:T, q in axes(priorWeights, 1), v in axes(priorWeights, 2)] :
            Float64.(priorWeights)
    size(prior) == (T, P, p) ||
        throw(ArgumentError("priorWeights have incorrect dimensions; expected (ncol(y), length(featureWeightPowers), ncol(x))."))

    r = _assoc_function(assocFnc, assocOptions)(Z, _r_scale(Y))
    if nFeatures_hi !== nothing
        lo = nFeatures_lo === nothing ? nFeatures_hi : nFeatures_lo
        for t in 1:T
            rk = _rank_average(r[:, t])
            r[lo .< rk .<= count(!isnan, r[:, t]) - nFeatures_hi, t] .= 0
        end
    end
    r[isnan.(r)] .= 0

    vw = ones(p)
    if weighByPrediction > 0
        sel = findall(row -> any(!=(0), row), eachrow(r))
        vw[sel] = _validation_weights(Z[:, sel], Zt[:, sel], weighByPrediction, rng)
    end

    zero_nan(M) = ifelse.(isfinite.(M), M, 0.0)
    pred = Array{Float64}(undef, n, T, P)
    predt = Xt === nothing ? nothing : Array{Float64}(undef, size(Xt, 1), T, P)
    importance = Array{Float64}(undef, T, P, p)
    for (q, pow) in enumerate(powers)
        W = abs.(r) .^ pow .* permutedims(prior[:, q, :]) .* vw
        RW = sign.(r) .* W
        raw = (zero_nan(Z) * RW) ./ (isfinite.(Z) * W)
        pm, ps = _colmap(_mean_narm, raw), _colmap(_sd_narm, raw)
        restore(M) = (M .- pm') ./ ps' .* sy' .+ my'
        pred[:, :, q] = restore(raw)
        predt === nothing || (predt[:, :, q] = restore((zero_nan(Zt) * RW) ./ (isfinite.(Zt) * W)))
        importance[:, q, :] = permutedims(RW)
    end

    function finish(A)
        if classify
            A = [ylev[t][clamp(round(Int, A[i, t, q]), 1, length(ylev[t]))]
                 for i in axes(A, 1), t in 1:T, q in 1:P]
        end
        dropUnusedDimensions || return A
        drop = Tuple(d for d in 1:3 if size(A, d) == 1)
        dropdims(A; dims=drop)
    end
    out = (predicted=finish(pred), weightBase=abs.(r), variableImportance=importance)
    predt === nothing || (out = merge(out, (predictedTest=finish(predt),)))
    CV === nothing || (out = merge(out, (CVpredicted=finish(CV),)))
    out
end
