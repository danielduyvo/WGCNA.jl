# bicovWeights (M7).

function _col_median(M::AbstractMatrix{<:Real}; dims=1)
    nr, nc = size(M)
    out = Vector{Float64}(undef, nc)
    for j in 1:nc
        vals = [M[i,j] for i in 1:nr if isfinite(M[i,j])]
        out[j] = isempty(vals) ? NaN : (length(vals)==1 ? vals[1] :
            (let s=sort(vals); m=length(s); m%2==1 ? s[(m+1)÷2] : (s[m÷2]+s[m÷2+1])/2.0 end))
    end
    return out
end

function _col_mad(M::AbstractMatrix{<:Real}; constant::Real=1.0)
    nr, nc = size(M)
    out = Vector{Float64}(undef, nc)
    for j in 1:nc
        vals = [M[i,j] for i in 1:nr if isfinite(M[i,j])]
        if isempty(vals)
            out[j] = NaN; continue
        end
        med = (let s=sort(vals); m=length(s); m%2==1 ? s[(m+1)÷2] : (s[m÷2]+s[m÷2+1])/2.0 end)
        devs = [abs(v-med) for v in vals]
        out[j] = (let s=sort(devs); m=length(s); m%2==1 ? s[(m+1)÷2] : (s[m÷2]+s[m÷2+1])/2.0 end) * constant
    end
    return out
end

function bicovWeightFactors(x::AbstractMatrix{<:Real}; pearsonFallback::Bool=true,
                           maxPOutliers::Real=1.0,
                           outlierReferenceWeight::Real=0.5625,
                           defaultFactor=NaN)
    X = Matrix{Float64}(x)
    nr, nc = size(X)
    referenceU = sqrt(1 - sqrt(outlierReferenceWeight))
    mx = _col_median(X)
    mxmat = repeat(mx', nr, 1)
    mads = _col_mad(X; constant=1.0)
    madZero = [!isfinite(mads[j]) || mads[j] == 0.0 for j in 1:nc]
    if any(madZero)
        if pearsonFallback
            for j in 1:nc
                if madZero[j]
                    vals = [X[i,j] for i in 1:nr if isfinite(X[i,j])]
                    if length(vals) >= 2
                        m = mean(vals); s = sqrt(sum((v-m)^2 for v in vals)/(length(vals)-1))
                        mads[j] = s * 0.6744897501960817
                    end
                end
            end
        end
    end
    madmat = repeat(mads', nr, 1)
    u = (X .- mxmat) ./ (9 .* madmat)
    if maxPOutliers < 0.5
        lq = WGCNA.colQuantileC_type7(u, Float64(maxPOutliers))
        uq = WGCNA.colQuantileC_type7(u, 1.0 - Float64(maxPOutliers))
        lq[isnan.(lq)] .= 0.0
        uq[isnan.(uq)] .= 0.0
        lq[lq .> -referenceU] .= -referenceU   # lq > -ref => set -ref (R: lq[lq>-referenceU] = -referenceU)
        # careful: R sets where lq > -referenceU to -referenceU
        uq[uq .< referenceU] .= referenceU
        lq = abs.(lq)
        changeNeg = findall(lq .> referenceU)
        changePos = findall(uq .> referenceU)
        for c in changeNeg
            for i in 1:nr
                if isfinite(u[i,c]) && u[i,c] < 0
                    u[i,c] = u[i,c] * referenceU / lq[c]
                end
            end
        end
        for c in changePos
            for i in 1:nr
                if isfinite(u[i,c]) && u[i,c] > 0
                    u[i,c] = u[i,c] * referenceU / uq[c]
                end
            end
        end
    end
    if !isnan(defaultFactor)  # defaultFactor is NA in bicovWeights call (NA)
        # NA defaultFactor => don't fill
    end
    # defaultFactor handling: R fills !is.finite(u) with defaultFactor only if !is.null(defaultFactor)
    # Here defaultFactor=NA means null; skip filling
    if defaultFactor !== nothing && ! (defaultFactor isa Number && isnan(defaultFactor))
        u[.!isfinite.(u)] .= defaultFactor
    end
    return u
end

function bicovWeights(x::AbstractMatrix{<:Real}; pearsonFallback::Bool=true,
                      maxPOutliers::Real=1.0,
                      outlierReferenceWeight::Real=0.5625,
                      defaultWeight::Real=0.0)
    X = Matrix{Float64}(x)
    nr, nc = size(X)
    u = bicovWeightFactors(X; pearsonFallback=pearsonFallback, maxPOutliers=maxPOutliers,
                           outlierReferenceWeight=outlierReferenceWeight, defaultFactor=NaN)
    a = Float64.(abs.(u) .< 1)
    weights = a .* (1 .- u.^2).^2
    weights[isnan.(X)] .= defaultWeight
    weights[.!isfinite.(weights)] .= defaultWeight
    return weights
end

function bicovWeightsFromFactors(u::AbstractMatrix{<:Real}; defaultWeight::Real=0.0)
    U = Matrix{Float64}(u)
    nr, nc = size(U)
    a = Float64.(abs.(U) .< 1)
    weights = a .* (1 .- U.^2).^2
    weights[isnan.(U)] .= defaultWeight
    weights[.!isfinite.(weights)] .= defaultWeight
    return weights
end

"""
    modifiedBisquareWeights(x; removedCovariates=nothing, pearsonFallback=true, maxPOutliers=0.05,
        outlierReferenceWeight=0.1, groupsForMinWeightRestriction=nothing, minWeightInGroups=0,
        maxPropUnderMinWeight=1, defaultWeight=1, getFactors=false)

Bisquare observation weights for the columns of `x`, computed after regressing out
`removedCovariates`. With groups of samples and `minWeightInGroups > 0`, a column's factors
are shrunk until no group has more than `maxPropUnderMinWeight` of its weights below that
minimum. Returns the weights, or with `getFactors` a NamedTuple `(weights, factors,
scaledColumns, scaleFactors)`; the last two are R's attributes, `nothing` without a
restriction.

As in R, a group of one sample is judged by the quantile over all columns, not per column.
"""
function modifiedBisquareWeights(x::AbstractMatrix{<:Real}; removedCovariates=nothing,
        pearsonFallback::Bool=true, maxPOutliers::Real=0.05, outlierReferenceWeight::Real=0.1,
        groupsForMinWeightRestriction=nothing, minWeightInGroups::Real=0,
        maxPropUnderMinWeight::Real=1, defaultWeight::Real=1, getFactors::Bool=false)
    X = Matrix{Float64}(x)
    n, p = size(X)
    if removedCovariates !== nothing
        Z = _colmat(removedCovariates)
        size(Z, 1) == n || throw(ArgumentError("'removedCovariates' must have as many rows as 'x'."))
        Z = Z[:, [length(unique(_nn(c))) > 1 for c in eachcol(Z)]]
        size(Z, 2) > 0 && (X = empiricalBayesLM(X, Z; getOLSAdjustedData=false, getFittedValues=false,
                                                 getEBadjustedData=false).residuals_OLS)
    end
    factors = abs.(bicovWeightFactors(X; pearsonFallback=pearsonFallback, maxPOutliers=maxPOutliers,
        outlierReferenceWeight=outlierReferenceWeight, defaultFactor=1 - defaultWeight))
    g = groupsForMinWeightRestriction
    g === nothing || length(g) == n ||
        throw(ArgumentError("'groupsForMinWeightRestriction' must have one entry per row of 'x'."))
    scaled = scale = nothing
    if g !== nothing && minWeightInGroups > 0
        maxFactor = sqrt(1 - sqrt(minWeightInGroups))
        ref = fill(maxFactor, p)
        for l in unique(g)
            rows = findall(==(l), g)
            q = 1 - maxPropUnderMinWeight
            fq = length(rows) == 1 ? fill(quantile_type7(factors[rows[1], :], q), p) :
                                     colQuantileC_type7(factors[rows, :], q)
            ref .= max.(ref, fq)
        end
        scaled = findall(>(maxFactor), ref)
        factors = factors ./ ref' .* maxFactor
        scale = repeat(maxFactor ./ ref', n)
    end
    weights = bicovWeightsFromFactors(factors; defaultWeight=defaultWeight)
    getFactors ? (weights=weights, factors=factors, scaledColumns=scaled, scaleFactors=scale) : weights
end
