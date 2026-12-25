"""
    pickHardThreshold(data; dataIsExpr=true, RsquaredCut=0.85, cutVector=nothing,
                      moreNetworkConcepts=false, removeFirst=false, nBreaks=10,
                      corFnc="cor", corOptions=(;)) -> (cutEstimate, fitIndices)

Scale-free fit of the unweighted network at each hard threshold in `cutVector` (default
0.1 to 0.9 by 0.05). `data` is expression, or a similarity matrix in [0, 1] with
`dataIsExpr=false`. Columns of `fitIndices` are cut, p-value, scale-free R^2, slope,
truncated R^2, and mean, median and maximum connectivity; `moreNetworkConcepts` adds
density, centralization and heterogeneity. `cutEstimate` is `NaN` if no cut qualifies.

The p-value is `2 * (1 - cdf)` as in R, so it reaches 0 near 1e-16.
"""
function pickHardThreshold(data::AbstractMatrix{<:Real}; dataIsExpr::Bool=true,
                           RsquaredCut::Real=0.85, cutVector=nothing,
                           moreNetworkConcepts::Bool=false, removeFirst::Bool=false,
                           nBreaks::Int=10, corFnc="cor", corOptions=NamedTuple())
    X = Matrix{Float64}(data)
    cuts = cutVector === nothing ? [0.1 + 0.05i for i in 0:16] : Float64.(vec(collect(cutVector)))
    n, nGenes = size(X)
    if dataIsExpr
        C = abs.(_assoc_function(corFnc, corOptions)(X, X))
    else
        checkAdjMat(X)
        C = X                                   # already a copy of the caller's matrix
        for i in 1:nGenes
            C[i, i] = 1.0
        end
    end
    fit = fill(NaN, length(cuts), moreNetworkConcepts ? 11 : 8)
    for (i, cut) in enumerate(cuts)
        k = [count(>(cut), c) - 1 for c in eachcol(C)]
        s = scaleFreeFitIndex(k; nBreaks=nBreaks, removeFirst=removeFirst)
        pval = dataIsExpr ? 2 * (1 - _pt_cdf(sqrt(n - 1) * cut / sqrt(1 - cut^2), n - 1)) : NaN
        fit[i, 1:8] = [cut, pval, s.Rsquared_SFT, s.slope_SFT, s.truncatedExponentialAdjRsquared,
                       mean(k), median(k), maximum(k)]
        if moreNetworkConcepts
            fit[i, 9:11] = [sum(k) / (nGenes * (nGenes - 1)),
                            nGenes * (maximum(k) - mean(k)) / ((nGenes - 1) * (nGenes - 2)),
                            sqrt(max(nGenes * sum(abs2, k) / sum(k)^2 - 1, 0))]
        end
    end
    best = findfirst(>(RsquaredCut), fit[:, 3])
    (cutEstimate=best === nothing ? NaN : cuts[best], fitIndices=fit)
end
