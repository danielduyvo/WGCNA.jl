# Cross-correlation helpers (Pearson + bicor) for softConnectivity / pickSoftThreshold blocks.
function _crosscor_pearson(X::AbstractMatrix{Float64}, Y::AbstractMatrix{Float64})
    nr, ncx = size(X)
    size(Y, 1) == nr || throw(ArgumentError("row count mismatch"))
    ncy = size(Y, 2)
    R = Matrix{Float64}(undef, ncx, ncy)
    @inbounds for i in 1:ncx, j in 1:ncy
        v, isna = _basic2varCor(view(X, :, i), view(Y, :, j))
        R[i, j] = isna ? NaN : v
    end
    R
end

function _crosscor_bicor(X::AbstractMatrix{Float64}, Y::AbstractMatrix{Float64};
                         maxPOutliers::Real=1)
    nr, ncx = size(X)
    size(Y, 1) == nr || throw(ArgumentError("row count mismatch"))
    ncy = size(Y, 2)
    mpo = Float64(maxPOutliers)
    # prepare columns
    PX = Matrix{Float64}(undef, nr, ncx)
    PY = Matrix{Float64}(undef, nr, ncy)
    for j in 1:ncx
        rc, nna, nmean, zm = _prepareColBicor(view(X,:,j), mpo, 2)
        PX[:,j] = rc
    end
    for j in 1:ncy
        rc, nna, nmean, zm = _prepareColBicor(view(Y,:,j), mpo, 2)
        PY[:,j] = rc
    end
    R = Matrix{Float64}(undef, ncx, ncy)
    @inbounds for i in 1:ncx, j in 1:ncy
        s = 0.0
        for k in 1:nr
            s += PX[k,i] * PY[k,j]
        end
        R[i,j] = s
    end
    R
end