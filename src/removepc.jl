# removePrincipalComponents (R/votingLinearPredictor.R).

"""
    removePrincipalComponents(x, n)

Residuals of the columns of `x` after regressing out its first `n` left singular
vectors and an intercept. Missing values are first imputed with [`impute_knn`](@ref).
"""
function removePrincipalComponents(x::AbstractMatrix{<:Real}, n::Integer)
    X = Matrix{Float64}(x)
    1 <= n <= size(X, 1) || throw(ArgumentError("n must be between 1 and the number of rows of x."))
    any(isnan, X) && (X = permutedims(impute_knn(permutedims(X))))
    Z = hcat(ones(size(X, 1)), svd(X).U[:, 1:min(n, minimum(size(X)))])
    B = _lm_coef(Z, X)
    X - Z * ifelse.(isnan.(B), 0.0, B)
end
