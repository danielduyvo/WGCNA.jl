# Branch eigengene similarity/dissimilarity (M6).

# R's rowWeightedMeans (matrixStats): weighted mean per row.
function _row_weighted_means(X::AbstractMatrix{<:Real}, w::AbstractVector{<:Real})
    n, g = size(X)
    out = Vector{Float64}(undef, n)
    sw = sum(w)
    for i in 1:n
        s = 0.0
        for j in 1:g
            v = X[i, j]
            if isfinite(v) && isfinite(w[j])
                s += v * w[j]
            end
        end
        out[i] = sw == 0 ? NaN : s / sw
    end
    return out
end

function _scalar_cor(x::AbstractVector{<:Real}, y::AbstractVector{<:Real}; use::AbstractString="pairwise.complete.obs")
    idx = [i for i in eachindex(x, y) if isfinite(x[i]) && isfinite(y[i])]
    n = length(idx)
    n < 2 && return NaN
    mx = sum(x[i] for i in idx) / n
    my = sum(y[i] for i in idx) / n
    sx = sqrt(sum((x[i]-mx)^2 for i in idx) / (n-1))
    sy = sqrt(sum((y[i]-my)^2 for i in idx) / (n-1))
    if !(sx > 0) || !(sy > 0)
        return NaN
    end
    return sum((x[i]-mx)*(y[i]-my) for i in idx) / ((n-1)*sx*sy)
end

"""
    alignedFirstPC(x; power=6)

R's `.alignedFirstPC`: first principal component of `x` (samples x genes),
aligned along the average expression.
"""
function alignedFirstPC(x::AbstractMatrix{<:Real}; power::Real=6, verbose::Int=0)
    X = Matrix{Float64}(x)
    n, g = size(X)
    pc = try
        svd(X).U[:, 1]
    catch
        nothing
    end
    if pc === nothing
        # fallback: weighted mean
        pc0 = vec(mean(X, dims=2))
        w = [abs(_scalar_cor(view(X, :, j), pc0))^power for j in 1:g]
        W = reshape(w, 1, g)
        pc = vec(mean(X .* W, dims=2))
        # scale (center + scale by sd)
        m = mean(pc); s = sqrt(sum((pc .- m).^2)/(length(pc)-1))
        pc = s > 0 ? (pc .- m) ./ s : pc .- m
        return pc
    end
    if any(!isfinite, pc)
        pc0 = vec(mean(X, dims=2))
        w = [abs(_scalar_cor(view(X, :, j), pc0))^power for j in 1:g]
        W = reshape(w, 1, g)
        pc = vec(mean(X .* W, dims=2))
        m = mean(pc); s = sqrt(sum((pc .- m).^2)/(length(pc)-1))
        pc = s > 0 ? (pc .- m) ./ s : pc .- m
        return pc
    end
    # align
    w = [abs(_scalar_cor(view(X, :, j), pc))^power for j in 1:g]
    meanX = _row_weighted_means(X, w)
    cov1 = _scalar_cor(pc, meanX)
    if !isfinite(cov1)
        cov1 = 0.0
    end
    if cov1 < 0
        pc = -pc
    end
    return Vector{Float64}(pc)
end

function _get_netopt(no, key, default=nothing)
    if no isa AbstractDict
        haskey(no, key) ? no[key] : (haskey(no, Symbol(key)) ? no[Symbol(key)] : default)
    elseif no isa NamedTuple
        haskey(no, Symbol(key)) ? getproperty(no, Symbol(key)) : default
    else
        # try property
        try
            getproperty(no, Symbol(key))
        catch
            default
        end
    end
end

"""
    branchEigengeneDissim(expr, branch1, branch2; ...)

R's `branchEigengeneDissim` for a single expression matrix (samples x genes).
`branch1`/`branch2` are gene-index vectors.
"""
function branchEigengeneDissim(expr::AbstractMatrix{<:Real}, branch1, branch2;
                               corFnc::Function=_scalar_cor,
                               corOptions::Union{AbstractDict,NamedTuple}=Dict("use"=>"pairwise.complete.obs"),
                               signed::Bool=true,
                               consensusQuantile::Real=0.0,
                               reproduceQuantileError::Bool=false)
    X = Matrix{Float64}(expr)
    b1 = Int.(branch1); b2 = Int.(branch2)
    pc1 = alignedFirstPC(X[:, b1])
    pc2 = alignedFirstPC(X[:, b2])
    use = _get_netopt(corOptions, "use", "pairwise.complete.obs")
    cor0 = corFnc(pc1, pc2; use=use)
    # allow corFnc to be a function accepting (x,y; use=)
    if !isfinite(cor0)
        cor0 = _scalar_cor(pc1, pc2; use=String(use))
    end
    if signed
        return 1.0 - cor0
    else
        return 1.0 - abs(cor0)
    end
end

# Multi-set variant (quantile across sets)
function branchEigengeneDissim(exprs::AbstractVector, branch1, branch2;
                               corFnc::Function=_scalar_cor,
                               corOptions::Union{AbstractDict,NamedTuple}=Dict("use"=>"pairwise.complete.obs"),
                               signed::Bool=true,
                               consensusQuantile::Real=0.0,
                               reproduceQuantileError::Bool=false)
    vals = Float64[]
    for E in exprs
        d = branchEigengeneDissim(E, branch1, branch2; corFnc=corFnc, corOptions=corOptions, signed=signed)
        # recompute cor0 to collect? Instead store diss; quantile of diss directly.
        push!(vals, d)
    end
    # R quantiles the correlations then 1-cor. We collected diss; for consensusQuantile, R does
    # quantile(setSplits, prob = 1-consensusQuantile) on the diss values (setSplits are diss already).
    prob = reproduceQuantileError ? consensusQuantile : (1.0 - consensusQuantile)
    return quantile_type7(vals, prob)
end

"""
    branchEigengeneSimilarity(expr, branch1, branch2; networkOptions=..., returnDissim=true)

R's `branchEigengeneSimilarity`.
"""
function branchEigengeneSimilarity(expr::AbstractMatrix{<:Real}, branch1, branch2;
                                   networkOptions=nothing,
                                   corFnc::Function=_scalar_cor,
                                   corOptions::Union{AbstractDict,NamedTuple}=Dict("use"=>"pairwise.complete.obs"),
                                   networkType::AbstractString="unsigned",
                                   returnDissim::Bool=true)
    X = Matrix{Float64}(expr)
    b1 = Int.(branch1); b2 = Int.(branch2)
    if networkOptions !== nothing
        cf = _get_netopt(networkOptions, "corFnc", nothing)
        if cf !== nothing
            corFnc = cf
        end
        co = _get_netopt(networkOptions, "corOptions", nothing)
        if co !== nothing
            corOptions = co
        end
        nt = _get_netopt(networkOptions, "networkType", nothing)
        if nt !== nothing
            networkType = String(nt)
        end
    end
    pc1 = alignedFirstPC(X[:, b1])
    pc2 = alignedFirstPC(X[:, b2])
    use = _get_netopt(corOptions, "use", "pairwise.complete.obs")
    cor0 = corFnc(pc1, pc2; use=use)
    if !isfinite(cor0)
        cor0 = _scalar_cor(pc1, pc2; use=String(use))
    end
    if occursin("signed", networkType)
        cor0 = abs(cor0)
    end
    if returnDissim
        return 1.0 - cor0
    else
        return cor0
    end
end

# Multi-set hierarchical variant deferred (needs simpleHierarchicalConsensusCalculation / M10).
function hierarchicalBranchEigengeneDissim(args...)
    throw(ArgumentError("hierarchicalBranchEigengeneDissim requires M10 consensus infrastructure; not yet implemented."))
end

function orderMEsByHierarchicalConsensus(args...)
    throw(ArgumentError("orderMEsByHierarchicalConsensus requires M10 consensus infrastructure; not yet implemented."))
end

function hierarchicalConsensusMEDissimilarity(args...)
    throw(ArgumentError("hierarchicalConsensusMEDissimilarity requires M10 consensus infrastructure; not yet implemented."))
end
