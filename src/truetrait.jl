# TrueTrait (M7) - core path (no datXtest, no LeaveOneOut CV, no addLinearModel).

function TrueTrait(datX::AbstractMatrix{<:Real}, y::AbstractVector{<:Real};
                  corFnc::Function=bicor, corOptions::AbstractString="use = 'pairwise.complete.obs'",
                  skipMissingVariables::Bool=true)
    X = Matrix{Float64}(datX)
    nr, nc = size(X)
    no_obs = nr
    yv = Float64.(y)
    length(yv) != nr && throw(ArgumentError("rows of datX must match length of y."))
    if no_obs == 1
        return (datEstimates=(y=yv, y_true1=yv, y_true2=yv, y_true3=yv),
                SD_ytrue2=NaN, SD_ytrue3=NaN)
    end
    restNonMissingY = .!isnan.(yv)
    if sum(restNonMissingY) <= 3
        # not enough data
        return (datEstimates=(y=yv, y_true1=fill(NaN,nr), y_true2=fill(NaN,nr), y_true3=fill(NaN,nr)),
                SD_ytrue2=NaN, SD_ytrue3=NaN)
    end
    # cor between each column and y
    rVector = [bicor(hcat(X[:, j], yv))[1, 2] for j in 1:nc]
    # lm(datX ~ y): intercept and slope per column
    center = zeros(Float64, nc); scalev = zeros(Float64, nc)
    for j in 1:nc
        # regress X[:,j] on y
        A = hcat(ones(Float64, nr), yv)
        # handle NA in y? use pairwise; assume complete
        beta = A \ X[:, j]
        center[j] = beta[1]; scalev[j] = beta[2]
    end
    # scale datX
    Xscaled = (X .- center') ./ scalev'
    weights0 = rVector.^2 ./ ((1 .- rVector.^2) .* var(yv; corrected=true))
    weights = weights0 ./ sum(weights0)
    y_true1 = vec(mean(Xscaled, dims=2))
    y_true2 = Xscaled * weights
    # skipMissingVariables
    if skipMissingVariables
        y_true1 = vec(mean(Xscaled, dims=2))  # mean with na.rm approximated by ignoring NaNs
        # recompute with na.rm
        y_true1 = [mean([Xscaled[i,j] for j in 1:nc if isfinite(Xscaled[i,j])]) for i in 1:nr]
        WM = repeat(weights', nr, 1)
        WM[isnan.(Xscaled)] .= 0.0
        rowsums = vec(sum(WM, dims=2))
        for i in 1:nr
            if rowsums[i] != 0
                WM[i, :] ./= rowsums[i]
            end
        end
        Xw = Xscaled .* WM
        y_true2 = vec(sum(Xw, dims=2))
    end
    r_char = sum(rVector.^2 ./ sqrt.(1 .- rVector.^2)) / sum(abs.(rVector) ./ sqrt.(1 .- rVector.^2))
    SsquaredBE = var(y_true2 .- yv) - (1 - r_char^2)/r_char^2 * var(yv)/nc
    y_true3 = (Xscaled * weights0 .+ yv ./ SsquaredBE) ./ (sum(weights0) .+ 1.0/SsquaredBE)
    y_true3[isnan.(y_true3)] .= yv[isnan.(y_true3)]
    SD_ytrue2 = sqrt(1 - r_char^2)/r_char * sqrt(var(yv)/nc)
    SD_ytrue3 = SD_ytrue2 / sqrt(1 + SD_ytrue2^2/SsquaredBE)
    datEstimates = (y=yv, y_true1=y_true1, y_true2=y_true2, y_true3=y_true3)
    datVariableInfo = (Variable=collect(1:nc), center=center, scale=scalev, weights_y_true2=weights)
    return (datEstimates=datEstimates, SD_ytrue2=SD_ytrue2, SD_ytrue3=SD_ytrue3,
            datVariableInfo=datVariableInfo)
end