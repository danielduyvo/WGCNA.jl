# Cross-correlation overloads (M7 support).

function cor(X::AbstractMatrix{Float64}, Y::AbstractMatrix{Float64};
            use::AbstractString="pairwise.complete.obs",
            quick::Real=0,
            cosine::Bool=false)
    nx, px = size(X)
    ny, py = size(Y)
    nx == ny || throw(ArgumentError("X and Y must have the same number of rows."))
    hasNA = any(isnan, X) || any(isnan, Y)
    if use == "all.obs" && hasNA
        throw(ArgumentError("Missing values present in input. Consider use = \"pairwise.complete.obs\"."))
    end
    use in ("all.obs", "pairwise.complete.obs") ||
        throw(ArgumentError("Unrecognized use=\"$use\"."))
    cosine && throw(ArgumentError("cosine is not yet supported in this port."))

    MX = Matrix{Float64}(undef, nx, px)
    invalidX = falses(px); nNAX = zeros(Int, px)
    @inbounds for j in 1:px
        rc, nna, nmean = _prepareColCor(view(X, :, j))
        MX[:, j] = rc; nNAX[j] = nna; invalidX[j] = nmean
    end
    MY = Matrix{Float64}(undef, ny, py)
    invalidY = falses(py); nNAY = zeros(Int, py)
    @inbounds for j in 1:py
        rc, nna, nmean = _prepareColCor(view(Y, :, j))
        MY[:, j] = rc; nNAY[j] = nna; invalidY[j] = nmean
    end

    R = Matrix{Float64}(undef, px, py)
    mul!(R, transpose(MX), MY)

    if hasNA
        maxDiffNA = Int(quick * nx)
        @inbounds for i in 1:px
            invalidX[i] && continue
            for j in 1:py
                invalidY[j] && continue
                if nNAX[i] > maxDiffNA || nNAY[j] > maxDiffNA
                    v, _ = _basic2varCor(view(X, :, i), view(Y, :, j))
                    R[i, j] = v
                end
            end
        end
    end
    @inbounds for i in 1:px
        if invalidX[i]
            R[i, :] .= NaN
        end
    end
    @inbounds for j in 1:py
        if invalidY[j]
            R[:, j] .= NaN
        end
    end
    return R
end

function bicor(X::AbstractMatrix{Float64}, Y::AbstractMatrix{Float64};
               use::AbstractString="pairwise.complete.obs",
               maxPOutliers::Real=1,
               pearsonFallback::AbstractString="individual",
               quick::Real=0,
               robustX::Bool=true,
               robustY::Bool=true)
    nx, px = size(X)
    ny, py = size(Y)
    nx == ny || throw(ArgumentError("X and Y must have the same number of rows."))
    hasNA = any(isnan, X) || any(isnan, Y)
    if use == "all.obs" && hasNA
        throw(ArgumentError("Missing values present in input. Consider use = \"pairwise.complete.obs\"."))
    end
    use in ("all.obs", "pairwise.complete.obs") ||
        throw(ArgumentError("Unrecognized use=\"$use\"."))
    mpo = Float64(maxPOutliers)
    (mpo < 0 || mpo > 1) && throw(ArgumentError("maxPOutliers must be between 0 and 1."))
    fallback = pearsonFallback == "none" ? 1 :
               pearsonFallback == "individual" ? 2 :
               pearsonFallback == "all" ? 3 :
               throw(ArgumentError("Unrecognized pearsonFallback=\"$pearsonFallback\"."))

    MX = Matrix{Float64}(undef, nx, px)
    invalidX = falses(px); nNAX = zeros(Int, px)
    if robustX
        @inbounds for j in 1:px
            rc, nna, nmed, _ = _prepareColBicor(view(X, :, j), mpo, fallback)
            MX[:, j] = rc; nNAX[j] = nna; invalidX[j] = nmed
        end
    else
        @inbounds for j in 1:px
            rc, nna, nmean = _prepareColCor(view(X, :, j))
            MX[:, j] = rc; nNAX[j] = nna; invalidX[j] = nmean
        end
    end
    MY = Matrix{Float64}(undef, ny, py)
    invalidY = falses(py); nNAY = zeros(Int, py)
    if robustY
        @inbounds for j in 1:py
            rc, nna, nmed, _ = _prepareColBicor(view(Y, :, j), mpo, fallback)
            MY[:, j] = rc; nNAY[j] = nna; invalidY[j] = nmed
        end
    else
        @inbounds for j in 1:py
            rc, nna, nmean = _prepareColCor(view(Y, :, j))
            MY[:, j] = rc; nNAY[j] = nna; invalidY[j] = nmean
        end
    end

    R = Matrix{Float64}(undef, px, py)
    mul!(R, transpose(MX), MY)

    if hasNA
        maxDiffNA = Int(quick * nx)
        @inbounds for i in 1:px
            invalidX[i] && continue
            for j in 1:py
                invalidY[j] && continue
                if nNAX[i] > maxDiffNA || nNAY[j] > maxDiffNA
                    xy = hcat(view(X, :, i), view(Y, :, j))
                    R[i, j] = bicor(xy; use=use, maxPOutliers=mpo,
                                     pearsonFallback=pearsonFallback)[1, 2]
                end
            end
        end
    end
    @inbounds for i in 1:px
        if invalidX[i]
            R[i, :] .= NaN
        end
    end
    @inbounds for j in 1:py
        if invalidY[j]
            R[:, j] .= NaN
        end
    end
    return R
end