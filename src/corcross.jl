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
        maxDiffNA = trunc(Int, quick * nx)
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
    _finalize_cross!(R, invalidX, invalidY)
end

# Mirrors threadNAing: NaN for undefined columns, everything else clamped to [-1, 1].
function _finalize_cross!(R::Matrix{Float64}, invalidX, invalidY)
    @inbounds for j in axes(R, 2), i in axes(R, 1)
        R[i, j] = invalidX[i] || invalidY[j] ? NaN : clamp(R[i, j], -1.0, 1.0)
    end
    R
end

function bicor(X::AbstractMatrix{Float64}, Y::AbstractMatrix{Float64};
               use::AbstractString="pairwise.complete.obs",
               maxPOutliers::Real=1,
               pearsonFallback::AbstractString="individual",
               quick::Real=0,
               robustX::Bool=true,
               robustY::Bool=true)
    nr, px = size(X)
    size(Y, 1) == nr || throw(ArgumentError("X and Y must have the same number of rows."))
    fallback = _bicor_args(use, maxPOutliers, pearsonFallback, quick, any(isnan, X) || any(isnan, Y))
    mpo = Float64(maxPOutliers)
    PX = _bicor_prepare(X, mpo, robustX ? fallback : 4)
    PY = _bicor_prepare(Y, mpo, robustY ? fallback : 4)
    R = Matrix{Float64}(undef, px, size(Y, 2))
    mul!(R, transpose(PX.M), PY.M)
    if any(>(0), PX.nNA) || any(>(0), PY.nNA)
        maxDiffNA = trunc(Int, quick * nr)
        w = _BicorPairBuffers(nr)
        for i in axes(R, 1), j in axes(R, 2)
            _bicor_pair!(R, i, j, X, Y, PX, PY, mpo, maxDiffNA, w)
        end
    end
    _finalize_cross!(R, PX.invalid, PY.invalid)
end
