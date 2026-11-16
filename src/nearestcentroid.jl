# nearestCentroidPredictor (M7) - simplified core.

function nearestCentroidPredictor(x::AbstractMatrix{<:Real}, y::AbstractVector;
                                 xtest=nothing, nFeatures::Int=10,
                                 assocFnc::Function=cor)
    X = Matrix{Float64}(x)
    nr, nc = size(X)
    yv = Float64.(y)
    classes = sort(unique(yv))
    # feature selection: correlation magnitude with y
    scores = [abs(bicor(hcat(X[:, j], yv))[1, 2]) for j in 1:nc]
    sel = sortperm(scores; rev=true)[1:min(nFeatures, nc)]
    Xs = X[:, sel]
    # standardize columns
    for j in 1:size(Xs, 2)
        col = Xs[:, j]
        m = mean(col); s = std(col)
        s == 0 && (s = 1)
        Xs[:, j] = (col .- m) ./ s
    end
    # centroids per class
    centroids = Dict{Float64, Vector{Float64}}()
    for c in classes
        idx = findall(yv .== c)
        centroids[c] = vec(mean(Xs[idx, :], dims=1))
    end
    function predict_one(row)
        # row is vector of selected features (already standardized using training stats? simplify: use raw)
        dists = [(c, sum((centroids[c] .- row).^2)) for c in classes]
        return argmin([d[2] for d in dists]) |> i -> classes[i]
    end
    # predict training
    pred = [predict_one(Xs[i, :]) for i in 1:nr]
    # predict test
    predTest = nothing
    if xtest !== nothing
        Xt = Matrix{Float64}(xtest)[:, sel]
        for j in 1:size(Xt, 2)
            col = X[:, sel[j]]
            m = mean(col); s = std(col)
            s == 0 && (s = 1)
            Xt[:, j] = (Xt[:, j] .- m) ./ s
        end
        predTest = [predict_one(Xt[i, :]) for i in 1:size(Xt, 1)]
    end
    return (predicted=pred, predictedTest=predTest)
end