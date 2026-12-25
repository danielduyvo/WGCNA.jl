# nearestCentroidPredictor (R/nearestCentroidPredictor.R).

# Negative squared Euclidean distance between columns, so larger means closer.
_neg_sqdist(X, Y) = [-sum(abs2, _nn(view(X, :, i) .- view(Y, :, j)); init=0.0)
                     for i in axes(X, 2), j in axes(Y, 2)]

"""
    nearestCentroidPredictor(x, y; xtest=nothing, featureSignificance=nothing,
        assocFnc="cor", assocOptions=(;), assocCut_hi=nothing, assocCut_lo=nothing,
        nFeatures_hi=10, nFeatures_lo=10, weighFeaturesByAssociation=0,
        scaleFeatureMean=true, scaleFeatureVar=true, centroidMethod="mean", simFnc="cor",
        simOptions=(;), useQuantile=nothing, sampleWeights=nothing, weighSimByPrediction=0,
        CVfold=0, randomSeed=12345, rng=RRNG(randomSeed))

Assign each sample to the class whose centroid (or, with `useQuantile`, whose member
samples) it most resembles over the selected features. `simFnc` is `"cor"`, `"bicor"`,
`"dist"` or a function of two matrices comparing columns.

`rng` is the stream for `weighSimByPrediction` outside cross-validation, where R uses
its global one. R's `returnFactor=TRUE` always errors upstream and is not offered.
"""
function nearestCentroidPredictor(x::AbstractMatrix{<:Real}, y::AbstractVector; xtest=nothing,
        featureSignificance=nothing, assocFnc="cor", assocOptions=NamedTuple(), assocCut_hi=nothing,
        assocCut_lo=nothing, nFeatures_hi::Integer=10, nFeatures_lo::Integer=10,
        weighFeaturesByAssociation::Real=0, scaleFeatureMean::Bool=true, scaleFeatureVar::Bool=true,
        centroidMethod::AbstractString="mean", simFnc="cor", simOptions=NamedTuple(),
        useQuantile=nothing, sampleWeights=nothing, weighSimByPrediction::Real=0, CVfold::Integer=0,
        randomSeed::Integer=12345, rng::RRNG=RRNG(randomSeed))
    centroidMethod in ("mean", "eigensample") ||
        throw(ArgumentError("centroidMethod must be \"mean\" or \"eigensample\"."))
    sim = simFnc == "dist" ? _neg_sqdist : _assoc_function(simFnc, simOptions)
    X = Matrix{Float64}(x)
    n, p = size(X)
    length(y) == n || throw(ArgumentError("Number of observations in x and y must equal."))
    Xt = xtest === nothing ? nothing : Matrix{Float64}(xtest)
    Xt === nothing || size(Xt, 2) == p ||
        throw(ArgumentError("Number of learning and testing predictors (columns of x, xtest) must equal."))
    weighSimByPrediction > 0 && Xt === nothing &&
        throw(ArgumentError("weighting similarity by prediction is not possible when xtest is not given."))
    useQuantile === nothing || 0 <= useQuantile <= 1 ||
        throw(ArgumentError("If useQuantile is given, it must be between 0 and 1."))
    levs = sort(unique(y))
    K = length(levs)
    code = [searchsortedfirst(levs, v) for v in y]
    sw = sampleWeights === nothing ? ones(n) : Float64.(sampleWeights)

    CVpred = nothing
    if CVfold > 0
        CVpred = similar(code)
        ord = r_sample(rng, n)
        for bin in _cv_bins(n, min(Int(CVfold), n))
            oob = ord[bin]
            tr = setdiff(1:n, oob)
            CVpred[oob] = nearestCentroidPredictor(X[tr, :], code[tr]; xtest=X[oob, :],
                featureSignificance=featureSignificance, assocFnc=assocFnc, assocOptions=assocOptions,
                assocCut_hi=assocCut_hi, assocCut_lo=assocCut_lo, nFeatures_hi=nFeatures_hi,
                nFeatures_lo=nFeatures_lo, weighFeaturesByAssociation=weighFeaturesByAssociation,
                scaleFeatureMean=scaleFeatureMean, scaleFeatureVar=scaleFeatureVar,
                centroidMethod=centroidMethod, simFnc=simFnc, simOptions=simOptions,
                useQuantile=useQuantile, sampleWeights=sw[tr],
                weighSimByPrediction=weighSimByPrediction, rng=rng).predictedTest
        end
    end

    # Feature selection.
    signif = featureSignificance === nothing ?
             vec(_assoc_function(assocFnc, assocOptions)(X .* sw, _colmat(code .* sw))) :
             Float64.(featureSignificance)
    length(signif) == p || throw(ArgumentError("featureSignificance has incorrect length."))
    keep = findall(isfinite.(signif) .& (_colmap(_sd_narm, X) .> 0))
    nk = length(keep)
    if assocCut_hi === nothing
        nFeatures_hi + nFeatures_lo > 0 ||
            throw(ArgumentError("At least one of nFeatures_hi, nFeatures_lo must be nonzero."))
        idx = unique(vcat(1:min(nFeatures_lo, nk), max(nk - nFeatures_hi + 1, 1):nk))
        sel = keep[sortperm(signif[keep])[idx]]
    else
        lo = assocCut_lo === nothing ? -assocCut_hi : assocCut_lo
        sel = [j for j in keep if signif[j] >= assocCut_hi || signif[j] <= lo]
    end
    length(sel) >= 3 || throw(ArgumentError("Less than 3 features were selected. Please relax the selection criteria."))

    raw = X[:, sel]
    F = _r_scale(raw; center=scaleFeatureMean, scale=scaleFeatureVar)
    Ft = nothing
    if Xt !== nothing
        mu = scaleFeatureMean ? _colmap(_mean_narm, raw) : zeros(length(sel))
        # Without centring, R scales test data by sqrt(sum(x^2))/(n-1), not by the
        # root mean square used for training data. Kept for parity.
        s = !scaleFeatureVar ? ones(length(sel)) :
            scaleFeatureMean ? _colmap(_sd_narm, raw) :
            _colmap(c -> (w = _nn(c); sqrt(sum(abs2, w)) / max(length(w) - 1, 1)), raw)
        Ft = (Xt[:, sel] .- mu') ./ s'
    end
    vw = weighSimByPrediction > 0 ? _validation_weights(F, Ft, weighSimByPrediction, rng) : ones(length(sel))
    fw = weighFeaturesByAssociation > 0 ? vw .* sqrt.(abs.(signif[sel]) .^ weighFeaturesByAssociation) : vw
    W = permutedims(F) .* fw
    Wt = Ft === nothing ? nothing : permutedims(Ft) .* fw

    profiles = nothing
    if useQuantile === nothing
        profiles = Matrix{Float64}(undef, length(sel), K)
        for l in 1:K
            sub = F[code .== l, :]
            if centroidMethod == "mean"
                profiles[:, l] = _colmap(_mean_narm, sub)
            else
                any(isnan, sub) && throw(ArgumentError("centroidMethod=\"eigensample\" requires complete data."))
                v = svd(sub).V[:, 1]
                sum(_nn(_cor(permutedims(sub), _colmat(v)))) < 0 && (v = -v)
                profiles[:, l] = v
            end
        end
        S = sim(profiles .* fw, W)
        St = Wt === nothing ? nothing : sim(profiles .* fw, Wt)
    else
        byclass(D) = reduce(vcat, [permutedims(_colmap(c -> quantile_type7(c, 1 - useQuantile), D[code .== l, :])) for l in 1:K])
        S = byclass(sim(W, W))
        St = Wt === nothing ? nothing : byclass(sim(W, Wt))
    end
    function assign(M)
        k = [_which_max(c) for c in eachcol(M)]
        any(==(0), k) && throw(ArgumentError("a sample has no defined similarity to any class."))
        levs[k]
    end
    out = (predicted=assign(S), predictedTest=St === nothing ? nothing : assign(St),
           featureSignificance=signif, selectedFeatures=sel, centroidProfiles=profiles,
           testSample2centroidSimilarities=St === nothing ? nothing : permutedims(St),
           featureValidationWeights=vw)
    CVpred === nothing ? out : merge(out, (CVpredicted=levs[CVpred],))
end
