# Intramodular connectivity and signedKME.

function intramodularConnectivity(adjMat::AbstractMatrix{Float64}, colors;
                                 scaleByMax::Bool=false)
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

function intramodularConnectivity_fromExpr(datExpr::AbstractMatrix{Float64}, colors;
                                          corFnc::AbstractString="cor",
                                          corOptions::AbstractString="use = 'p'",
                                          weights=nothing,
                                          networkType::AbstractString="unsigned",
                                          power::Real=if (networkType=="distance") 1 else 6 end,
                                          scaleByMax::Bool=false,
                                          ignoreColors=nothing,
                                          getWholeNetworkConnectivity::Bool=true)
    nNodes = size(datExpr,2)
    length(colors)==nNodes || throw(ArgumentError("dimension mismatch"))
    if ignoreColors === nothing
        ignoreColors = isa(colors[1], Number) ? 0 : "grey"
    end
    colL = collect(colors)
    levels = sort(unique(colL))
    levels = [l for l in levels if !(l in (ignoreColors isa AbstractVector ? ignoreColors : [ignoreColors]))]
    kWithin = fill(NaN, nNodes)
    for lvl in levels
        rest = [colL[i]==lvl for i in 1:nNodes]
        cnt = sum(rest)
        if cnt < 3
            for i in 1:nNodes
                if rest[i]
                    kWithin[i] = 0.0
                end
            end
        else
            sub = datExpr[:, rest]
            adj = adjacency(sub; type=networkType, power=power, corFnc=corFnc, maxPOutliers=1)
            idx = findall(rest)
            for (t,i) in enumerate(idx)
                s = 0.0
                for u in 1:size(adj,1)
                    v = adj[u,t]
                    s += isnan(v) ? 0.0 : v
                end
                kWithin[i] = s - 1.0
            end
            if scaleByMax
                mx = maximum(kWithin[idx])
                for i in idx
                    kWithin[i] = kWithin[i]/mx
                end
            end
        end
    end
    if getWholeNetworkConnectivity
        kTotal = softConnectivity(datExpr; corFnc=corFnc, type=networkType, power=power)
        kOut = kTotal .- kWithin
        if scaleByMax
            kOut = fill(NaN, nNodes)
        end
        kDiff = kWithin .- kOut
        (kTotal=kTotal, kWithin=kWithin, kOut=kOut, kDiff=kDiff)
    else
        kWithin
    end
end

"""
    signedKME(datExpr, datME; exprWeights=nothing, MEWeights=nothing, corFnc="cor", corOptions=(;)) -> Matrix

Correlation of every gene with every eigengene (genes x eigengenes); `NaN` for genes seen in
fewer than 4 samples. Weights must match their data in size and need `corFnc="cor"`.
R ignores `MEWeights`, or fails if `exprWeights` are given as well.
"""
function signedKME(datExpr::AbstractMatrix{Float64}, datME::AbstractMatrix{Float64};
                   exprWeights=nothing, MEWeights=nothing, outputColumnName::AbstractString="kME",
                   corFnc="cor", corOptions=(;))
    size(datME, 1) == size(datExpr, 1) || throw(ArgumentError("sample count mismatch"))
    options = NamedTuple(corOptions)
    exprWeights === nothing || (options = merge(options, (weights_x=_checkAndScaleWeights(exprWeights, datExpr; scaleByMax=false),)))
    MEWeights === nothing || (options = merge(options, (weights_y=_checkAndScaleWeights(MEWeights, datME; scaleByMax=false),)))
    K = _assoc_function(corFnc, options)(datExpr, datME)
    for j in axes(datExpr, 2)
        count(!isnan, view(datExpr, :, j)) < _MIN_N && (K[j, :] .= NaN)
    end
    K
end
