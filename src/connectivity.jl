# Intramodular connectivity and signedKME.

function intramodularConnectivity(adjMat::AbstractMatrix{<:Real}, colors;
                                 scaleByMax::Bool=false)
    adjMat = _float(adjMat)
    n = size(adjMat,1)
    size(adjMat,2)==n || throw(ArgumentError("adjMat not square"))
    length(colors)==n || throw(ArgumentError("dimension mismatch"))
    colL = collect(colors)
    levels = sort(unique(colL))
    kWithin = fill(NaN, n)
    AM = Matrix{Float64}(copy(adjMat))
    for i in 1:n
        AM[i,i] = 0.0
    end
    for lvl in levels
        rest = [colL[i]==lvl for i in 1:n]
        cnt = sum(rest)
        if cnt < 3
            for i in 1:n
                if rest[i]
                    kWithin[i] = 0.0
                end
            end
        else
            idx = findall(rest)
            for (t,i) in enumerate(idx)
                s = 0.0
                for (u,j) in enumerate(idx)
                    v = AM[i,j]
                    s += isnan(v) ? 0.0 : v
                end
                kWithin[i] = s
            end
            if scaleByMax
                mx = maximum(kWithin[idx])
                for i in idx
                    kWithin[i] = kWithin[i] / mx
                end
            end
        end
    end
    kTotal = Vector{Float64}(undef, n)
    for j in 1:n
        s = 0.0
        for i in 1:n
            v = AM[i,j]
            s += isnan(v) ? 0.0 : v
        end
        kTotal[j] = s
    end
    kOut = kTotal .- kWithin
    if scaleByMax
        kOut = fill(NaN, n)
    end
    kDiff = kWithin .- kOut
    (kTotal=kTotal, kWithin=kWithin, kOut=kOut, kDiff=kDiff)
end

"""
    intramodularConnectivity_fromExpr(datExpr, colors; corFnc="cor", corOptions=(;), weights=nothing, distFnc=nothing,
        networkType="unsigned", power=networkType == "distance" ? 1 : 6, scaleByMax=false, ignoreColors,
        getWholeNetworkConnectivity=true) -> (kTotal, kWithin, kOut, kDiff)

[`intramodularConnectivity`](@ref) of the network that [`adjacency`](@ref) builds from the same arguments, without
holding all of it. Genes in `ignoreColors` (default 0 or `"grey"`) get `NaN`. Without `getWholeNetworkConnectivity`,
which distance networks require, only `kWithin` is returned.
"""
function intramodularConnectivity_fromExpr(datExpr::AbstractMatrix{<:Real}, colors; corFnc="cor", corOptions=(;),
                                           weights=nothing, distFnc=nothing, networkType::AbstractString="unsigned",
                                           power::Real=networkType == "distance" ? 1 : 6, scaleByMax::Bool=false,
                                           ignoreColors=_numeric_labels(colors) ? 0 : "grey",
                                           getWholeNetworkConnectivity::Bool=true)
    X = _float(datExpr)
    size(X, 2) == length(colors) || throw(ArgumentError("Number of columns (genes) in 'datExpr' and length of 'colors' differ."))
    W = _checkAndScaleWeights(weights, X; scaleByMax=false)
    ignored = ignoreColors isa AbstractVector ? ignoreColors : [ignoreColors]
    kWithin = fill(NaN, size(X, 2))
    for level in setdiff(unique(colors), ignored)
        genes = findall(==(level), colors)
        if length(genes) < 3
            kWithin[genes] .= 0
            continue
        end
        A = adjacency(X[:, genes]; type=networkType, power=power, corFnc=corFnc, corOptions=_cor_options(corOptions),
                      distFnc=distFnc, weights=W === nothing ? nothing : W[:, genes])
        k = _connectivity(A)
        kWithin[genes] = scaleByMax ? k ./ maximum(k) : k
    end
    getWholeNetworkConnectivity || return kWithin
    kTotal = softConnectivity(X; corFnc=corFnc, corOptions=corOptions, weights=W, type=networkType, power=power)
    kOut = scaleByMax ? fill(NaN, length(kTotal)) : kTotal .- kWithin
    (kTotal=kTotal, kWithin=kWithin, kOut=kOut, kDiff=kWithin .- kOut)
end

"""
    signedKME(datExpr, datME; exprWeights=nothing, MEWeights=nothing, corFnc="cor", corOptions=(;)) -> Matrix

Correlation of every gene with every eigengene (genes x eigengenes); `NaN` for genes seen in
fewer than 4 samples. Weights must match their data in size and need `corFnc="cor"`.
The result has no column names, so R's `outputColumnName` is not offered. R ignores `MEWeights`, or fails if `exprWeights` are given as well.
"""
function signedKME(datExpr::AbstractMatrix{<:Real}, datME::AbstractMatrix{<:Real};
                   exprWeights=nothing, MEWeights=nothing, corFnc="cor", corOptions=(;))
    datExpr = _float(datExpr)
    datME = _float(datME)
    size(datME, 1) == size(datExpr, 1) || throw(ArgumentError("sample count mismatch"))
    options = _cor_options(corOptions)
    exprWeights === nothing || (options = merge(options, (weights_x=_checkAndScaleWeights(exprWeights, datExpr; scaleByMax=false),)))
    MEWeights === nothing || (options = merge(options, (weights_y=_checkAndScaleWeights(MEWeights, datME; scaleByMax=false),)))
    K = _assoc_function(corFnc, options)(datExpr, datME)
    for j in axes(datExpr, 2)
        count(!isnan, view(datExpr, :, j)) < _MIN_N && (K[j, :] .= NaN)
    end
    K
end
