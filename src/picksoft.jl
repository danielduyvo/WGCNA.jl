# x^p where R gives NaN instead of an error: fractional powers of negative numbers.
_r_pow(x, p) = x < 0 && !isinteger(p) ? NaN : x^p

"""
    pickSoftThreshold(data; dataIsExpr=true, weights=nothing, RsquaredCut=0.85, powerVector=[1:10; 12:2:20],
                      removeFirst=false, nBreaks=10, blockSize=1000, corFnc="cor", corOptions=(;),
                      networkType="unsigned", moreNetworkConcepts=false, verbose=0) -> (powerEstimate, fitIndices)

Scale-free fit of the network at each power. `data` is expression (samples x genes), or a similarity
matrix with `dataIsExpr=false`, to which `networkType` is not applied. `weights` has the shape of `data` and
needs a `corFnc` that takes `weights_x` and `weights_y`, such as `"cor"`. Columns of `fitIndices` are power,
scale-free R^2, slope, truncated R^2, and mean, median and maximum connectivity; `moreNetworkConcepts` adds
density, centralization and heterogeneity. `powerEstimate` is `NaN` if no power reaches `RsquaredCut`.
"""
function pickSoftThreshold(data::AbstractMatrix{<:Real}; dataIsExpr::Bool=true, weights=nothing, RsquaredCut::Real=0.85,
                           powerVector=[1:10; 12:2:20], removeFirst::Bool=false, nBreaks::Int=10, blockSize::Integer=1000,
                           corFnc="cor", corOptions=(;), networkType::AbstractString="unsigned",
                           moreNetworkConcepts::Bool=false, verbose::Int=0, indent::Int=0)
    X = _float(data)
    powers = sort(Float64.(vec(collect(powerVector))))
    _check_network_type(networkType)
    nGenes = size(X, 2)
    nGenes < 3 && throw(ArgumentError("The input data contain fewer than 3 columns (nodes)."))
    blockSize > 0 || throw(ArgumentError("blockSize must be positive."))
    dataIsExpr || checkSimilarity(X)
    weights === nothing || dataIsExpr || throw(ArgumentError("Weights can only be used with expression data (dataIsExpr=true)."))
    W = _checkAndScaleWeights(weights, X; scaleByMax=false)
    options = _cor_options(corOptions)
    steps = diff([0.0; powers])
    K = Matrix{Float64}(undef, nGenes, length(powers))
    for start in 1:blockSize:nGenes
        genes = start:min(start + blockSize - 1, nGenes)
        verbose > 1 && println("  "^indent, "  ..working on genes ", first(genes), " through ", last(genes), " of ", nGenes)
        C = X[:, genes]
        if dataIsExpr
            opts = W === nothing ? options : merge(options, (weights_x=W, weights_y=W[:, genes]))
            C = _similarity(_assoc_function(corFnc, opts)(X, C), networkType)
        end
        for (t, g) in enumerate(genes)
            C[g, t] = 1.0
        end
        # Successive powers are products of the few distinct steps between them.
        stepPowers = Dict(s => _r_pow.(C, s) for s in unique(steps))
        fill!(C, 1.0)
        for (j, s) in enumerate(steps)
            C .*= stepPowers[s]
            for (t, g) in enumerate(genes)
                K[g, j] = sum(x -> isnan(x) ? 0.0 : x, view(C, :, t)) - 1
            end
        end
    end
    fit = Matrix{Float64}(undef, length(powers), moreNetworkConcepts ? 10 : 7)
    for (i, k) in enumerate(eachcol(K))
        s = scaleFreeFitIndex(k; nBreaks=nBreaks, removeFirst=removeFirst)
        fit[i, 1:7] = [powers[i], s.Rsquared_SFT, s.slope_SFT, s.truncatedExponentialAdjRsquared, mean(k), median(k), maximum(k)]
        if moreNetworkConcepts
            fit[i, 8:10] = [sum(k) / (nGenes * (nGenes - 1)),
                            nGenes * (maximum(k) - mean(k)) / ((nGenes - 1) * (nGenes - 2)),
                            sqrt(max(nGenes * sum(abs2, k) / sum(k)^2 - 1, 0))]
        end
    end
    best = findfirst(>(RsquaredCut), fit[:, 2])
    (powerEstimate=best === nothing ? NaN : powers[best], fitIndices=fit)
end

"[`pickHardThreshold`](@ref) for a similarity matrix."
pickHardThreshold_fromSimilarity(similarity::AbstractMatrix{<:Real}; RsquaredCut::Real=0.85, cutVector=nothing,
                                 moreNetworkConcepts::Bool=false, removeFirst::Bool=false, nBreaks::Int=10) =
    pickHardThreshold(similarity; dataIsExpr=false, RsquaredCut, cutVector, moreNetworkConcepts, removeFirst, nBreaks)

"[`pickSoftThreshold`](@ref) for a similarity matrix with entries between -1 and 1."
pickSoftThreshold_fromSimilarity(similarity::AbstractMatrix{<:Real}; RsquaredCut::Real=0.85, powerVector=[1:10; 12:2:20],
                                 removeFirst::Bool=false, nBreaks::Int=10, blockSize::Integer=1000,
                                 moreNetworkConcepts::Bool=false, verbose::Int=0, indent::Int=0) =
    pickSoftThreshold(similarity; dataIsExpr=false, RsquaredCut, powerVector, removeFirst, nBreaks, blockSize,
                      moreNetworkConcepts, verbose, indent)
