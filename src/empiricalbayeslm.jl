# empiricalBayesLM (M7) - simplified OLS-based adjustment.

function empiricalBayesLM(data::AbstractMatrix{<:Real}, removedCovariates::AbstractMatrix{<:Real};
                        retainedCovariates=nothing, getOLSAdjustedData::Bool=true,
                        getFittedValues::Bool=false, getEBadjustedData::Bool=false)
    X = Matrix{Float64}(data)
    nr, nc = size(X)
    Z = hcat(ones(Float64, nr), Matrix{Float64}(removedCovariates))
    if retainedCovariates !== nothing
        Z = hcat(Z, Matrix{Float64}(retainedCovariates))
    end
    residuals = similar(X)
    fitted = similar(X)
    for j in 1:nc
        y = X[:, j]
        beta = Z \ y
        fitted[:, j] = Z * beta
        residuals[:, j] = y - fitted[:, j]
    end
    out = (residuals_OLS=residuals,)
    if getFittedValues
        out = merge(out, (fitted_values=fitted,))
    end
    if getEBadjustedData
        out = merge(out, (EBadjusted=residuals,))  # simplified: same as residuals
    end
    return out
end