# removePrincipalComponents (M7).

function removePrincipalComponents(x::AbstractMatrix{<:Real}, n::Int)
    X = Matrix{Float64}(x)
    nr, nc = size(X)
    # impute NAs via column means if present (simple fallback; R uses impute.knn)
    if any(isnan, X)
        for j in 1:nc
            col = X[:, j]
            m = mean([v for v in col if isfinite(v)])
            for i in 1:nr
                if isnan(X[i, j]); X[i, j] = m; end
            end
        end
    end
    # svd, first n components
    svdres = svd(X)
    k = min(n, size(svdres.U, 2))
    PCs = svdres.U[:, 1:k]
    # regress each column of X on PCs, return residuals
    # design matrix with intercept
    Z = hcat(ones(Float64, nr), PCs)
    res = similar(X)
    for j in 1:nc
        y = X[:, j]
        beta = Z \ y
        res[:, j] = y - Z * beta
    end
    return res
end