# Cross-correlation helpers for softConnectivity / pickSoftThreshold blocks.
_crosscor_pearson(X::AbstractMatrix{Float64}, Y::AbstractMatrix{Float64}) = cor(X, Y)
_crosscor_bicor(X::AbstractMatrix{Float64}, Y::AbstractMatrix{Float64}; maxPOutliers::Real=1) =
    bicor(X, Y; maxPOutliers=maxPOutliers)
