function pickSoftThreshold(data::AbstractMatrix{Float64};
                          dataIsExpr::Bool=true,
                          weights=nothing,
                          RsquaredCut::Real=0.85,
                          powerVector=nothing,
                          removeFirst::Bool=false,
                          nBreaks::Int=10,
                          blockSize=nothing,
                          corFnc::AbstractString="cor",
                          corOptions::AbstractString="use = 'p'",
                          networkType::AbstractString="unsigned",
                          moreNetworkConcepts::Bool=false,
                          verbose::Int=0, indent::Int=0)
    if powerVector === nothing
        powerVector = vcat(collect(1:10), collect(12:2:20))
    end
    powerVector = sort(collect(float.(powerVector)))
    if !(networkType in ("unsigned","signed","signed hybrid","distance"))
        # accept
    end
    intType = networkType == "unsigned" ? 1 : networkType == "signed" ? 2 : networkType == "signed hybrid" ? 3 : 1
    nGenes = size(data, 2)
    nGenes < 3 && throw(ArgumentError("fewer than 3 nodes"))
    if !dataIsExpr
        checkSimilarity(data)
        # set diag to 1
    end
    if blockSize === nothing
        blockSize = 1000  # simplify; R uses blockSize() memory
    end
    blockSize = Int(blockSize)
    colname = ["Power","SFT.R.sq","slope","truncated R.sq","mean(k)","median(k)","max(k)"]
    if moreNetworkConcepts
        append!(colname, ["Density","Centralization","Heterogeneity"])
    end
    nPowers = length(powerVector)
    datout = Matrix{Float64}(undef, nPowers, length(colname))
    fill!(datout, NaN)
    for i in 1:nPowers
        datout[i,1] = powerVector[i]
    end
    datk = zeros(Float64, nGenes, nPowers)
    nThreads = 1
    startG = 1
    lastGC = 0
    gcInterval = 4*blockSize
    while startG <= nGenes
        endG = min(startG + blockSize - 1, nGenes)
        if verbose > 1
            # print
        end
        nBlockGenes = endG - startG + 1
        # compute corx for block genes: correlations between all genes and block genes
        useGenes = collect(startG:endG)
        if dataIsExpr
            sub = data[:, useGenes]
            if corFnc == "cor"
                corx = _crosscor_pearson(data, sub)
            elseif corFnc == "bicor"
                corx = _crosscor_bicor(data, sub)
            else
                throw(ArgumentError("unrecognized corFnc"))
            end
            # transform by type
            if intType == 1
                corx = abs.(corx)
            elseif intType == 2
                corx = (1.0 .+ corx) ./ 2
            elseif intType == 3
                corx[corx .< 0] .= 0.0
            end
        else
            corx = data[:, useGenes]
        end
        # set diagonal elements of corx (for useGenes) to 1
        for (t, g) in enumerate(useGenes)
            if g <= size(corx,1)
                corx[g, t] = 1.0
            end
        end
        # compute datk for this block
        # incremental powers
        corxPrev = ones(Float64, size(corx,1), size(corx,2))
        powerVector1 = vcat([0.0], powerVector[1:end-1])
        powerSteps = powerVector .- powerVector1
        uniqueSteps = unique(powerSteps)
        corxPowers = Dict{Float64, Matrix{Float64}}()
        for p in uniqueSteps
            corxPowers[p] = corx .^ p
        end
        datk_local = Matrix{Float64}(undef, nBlockGenes, nPowers)
        for j in 1:nPowers
            corxCur = corxPrev .* corxPowers[powerSteps[j]]
            # colSums over rows for each column, minus 1
            for t in 1:size(corx,2)
                s = 0.0
                for i in 1:size(corx,1)
                    v = corxCur[i,t]
                    s += isnan(v) ? 0.0 : v
                end
                datk_local[t, j] = s - 1.0
            end
            corxPrev = corxCur
        end
        # assign to datk
        for t in 1:nBlockGenes
            g = useGenes[t]
            for j in 1:nPowers
                datk[g, j] = datk_local[t, j]
            end
        end
        startG = endG + 1
    end
    # now compute fitIndices
    for i in 1:nPowers
        khelp = datk[:, i]
        if any(khelp .< 0)
            # browser
        end
        sfi = scaleFreeFitIndex(khelp; nBreaks=nBreaks, removeFirst=removeFirst)
        datout[i, 2] = sfi.Rsquared_SFT
        datout[i, 3] = sfi.slope_SFT
        datout[i, 4] = sfi.truncatedExponentialAdjRsquared
        datout[i, 5] = mean(khelp)
        datout[i, 6] = median(khelp)
        datout[i, 7] = maximum(khelp)
        if moreNetworkConcepts
            Density = sum(khelp)/(nGenes*(nGenes-1))
            datout[i,8] = Density
            Centralization = nGenes*(maximum(khelp)-mean(khelp))/((nGenes-1)*(nGenes-2))
            datout[i,9] = Centralization
            Heterogeneity = sqrt(nGenes*sum(khelp.^2)/sum(khelp)^2 - 1)
            datout[i,10] = Heterogeneity
        end
    end
    # print
    ind1 = datout[:,2] .> RsquaredCut
    indcut = nothing
    if any(ind1)
        indcut = findfirst(ind1)
    end
    powerEstimate = indcut === nothing ? NaN : powerVector[indcut]
    (powerEstimate=powerEstimate, fitIndices=datout)
end

# fromSimilarity wrappers
function pickHardThreshold_fromSimilarity(similarity::AbstractMatrix{Float64}; kwargs...)
    checkSimilarity(similarity)
    # set diag to 1 if needed
    S = Matrix{Float64}(copy(similarity))
    if any(diag(S) .!= 1)
        for i in 1:size(S,1); S[i,i]=1.0; end
    end
    pickHardThreshold(S; dataIsExpr=false, kwargs...)
end

function pickSoftThreshold_fromSimilarity(similarity::AbstractMatrix{Float64}; kwargs...)
    checkSimilarity(similarity)
    S = Matrix{Float64}(copy(similarity))
    if any(diag(S) .!= 1)
        for i in 1:size(S,1); S[i,i]=1.0; end
    end
    pickSoftThreshold(S; dataIsExpr=false, kwargs...)
end
