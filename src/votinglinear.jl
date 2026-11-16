# votingLinearPredictor (M7) - simplified.

function votingLinearPredictor(x::AbstractMatrix{<:Real}, y::AbstractVector;
                              xtest=nothing, nFeatures::Int=10)
    # Simplified: use removePrincipalComponents + per-feature linear vote.
    X = Matrix{Float64}(x)
    nr, nc = size(X)
    yv = Float64.(y)
    # residualize
    Xr = removePrincipalComponents(X, min(2, nr-1))
    # feature selection
    scores = [abs(bicor(hcat(Xr[:, j], yv))[1, 2]) for j in 1:nc]
    sel = sortperm(scores; rev=true)[1:min(nFeatures, nc)]
    # vote: sign of correlation
    votes = [sign(bicor(hcat(Xr[:, j], yv))[1, 2]) for j in sel]
    pred = [sum(votes[k] * Xr[i, sel[k]] for k in 1:length(sel)) for i in 1:nr]
    predTest = nothing
    if xtest !== nothing
        Xt = Matrix{Float64}(xtest)
        Xtr = removePrincipalComponents(Xt, min(2, size(Xt,1)-1))
        predTest = [sum(votes[k] * Xtr[i, sel[k]] for k in 1:length(sel)) for i in 1:size(Xt,1)]
    end
    return (predicted=pred, predictedTest=predTest)
end