"""
    ModuleEigengenes

Result of [`moduleEigengenes`](@ref), mirroring the fields of R's
`moduleEigengenes`: `eigengenes`, `averageExpr`, `varExplained`, `nPC`,
`validMEs`, `validColors`, `allOK`, `allPC`, `isPC`, `isHub`, `validAEs`,
`allAEOK`.
"""
struct ModuleEigengenes
    eigengenes::Matrix{Float64}
    averageExpr::Matrix{Float64}
    varExplained::Matrix{Float64}
    nPC::Int
    validMEs::Vector{Bool}
    validColors
    allOK::Bool
    allPC::Bool
    isPC::Vector{Bool}
    isHub::Vector{Bool}
    validAEs::Vector{Bool}
    allAEOK::Bool
    levels::Vector{String}
end

# ----------------------------------------------------------------------------
# helpers
# ----------------------------------------------------------------------------

function _me_scale_rows(M::AbstractMatrix{Float64})
    n, p = size(M)
    out = Matrix{Float64}(undef, n, p)
    for i in 1:n
        row = @view M[i, :]
        m = 0.0; cnt = 0
        for k in 1:p
            if !isnan(row[k]); m += row[k]; cnt += 1; end
        end
        if cnt == 0
            fill!(@view(out[i, :]), NaN); continue
        end
        m /= cnt
        s = 0.0
        for k in 1:p
            if !isnan(row[k]); s += (row[k] - m)^2; end
        end
        denom = cnt > 1 ? sqrt(s / (cnt - 1)) : NaN
        @inbounds for k in 1:p
            out[i, k] = isnan(row[k]) ? NaN : (row[k] - m) / denom
        end
    end
    out
end

function _pairwise_cov(M::AbstractMatrix{Float64})
    n, g = size(M)
    C = Matrix{Float64}(undef, g, g)
    for j in 1:g
        for k in j:g
            idx = [i for i in 1:n if isfinite(M[i, j]) && isfinite(M[i, k])]
            m = length(idx)
            if m < 2
                C[j, k] = NaN
                C[k, j] = NaN
                continue
            end
            mj = sum(M[i, j] for i in idx) / m
            mk = sum(M[i, k] for i in idx) / m
            cov = sum((M[i, j] - mj) * (M[i, k] - mk) for i in idx) / (m - 1)
            C[j, k] = cov
            C[k, j] = cov
        end
    end
    C
end

function _me_cor_vec(a::AbstractVector{Float64}, b::AbstractVector{Float64})
    idx = [i for i in eachindex(a, b) if isfinite(a[i]) && isfinite(b[i])]
    n = length(idx)
    n < 2 && return NaN
    ma = sum(a[i] for i in idx) / n
    mb = sum(b[i] for i in idx) / n
    sa = sqrt(sum((a[i] - ma)^2 for i in idx) / (n - 1))
    sb = sqrt(sum((b[i] - mb)^2 for i in idx) / (n - 1))
    if !(sa > 0) || !(sb > 0)
        return NaN
    end
    sum((a[i] - ma) * (b[i] - mb) for i in idx) / ((n - 1) * sa * sb)
end

# R recycles a shorter logical index when subsetting; reproduce for parity.
function _r_logical_subset(v::AbstractVector, idx::AbstractVector{Bool})
    n = length(v)
    m = length(idx)
    m == 0 && return v[Bool[]]
    positions = [i for i in 1:n if idx[mod1(i, m)]]
    v[positions]
end

function moduleEigengenes(expr::AbstractMatrix{<:Real}, colors;
                          impute::Bool=true,
                          nPC::Int=1,
                          align::AbstractString="along average",
                          excludeGrey::Bool=false,
                          grey=nothing,
                          subHubs::Bool=true,
                          trapErrors::Bool=false,
                          returnValidOnly::Bool=trapErrors,
                          softPower::Real=6,
                          scale::Bool=true,
                          verbose::Int=0,
                          indent::Int=0,
                          _cache=nothing)
    expr = _float(expr)
    size(expr, 2) == length(colors) ||
        throw(ArgumentError("ncol(expr) and length(colors) must be equal (one color per gene)."))
    ndims(expr) == 2 || throw(ArgumentError("expr must be two-dimensional."))
    softPower < 0 && throw(ArgumentError("softPower must be non-negative"))
    align in ("", "along average") ||
        throw(ArgumentError("align has an unrecognised value: $align"))
    nPC = max(nPC, 1)

    if grey === nothing
        grey = _numeric_labels(colors) ? 0 : "grey"
    end

    colorstr = _r_string.(colors)
    modlevels = _label_levels(colors)
    if excludeGrey
        modlevels = [m for m in modlevels if m != _r_string(grey)]
        if isempty(modlevels)
            throw(ArgumentError("Color levels are empty. Possible reason: the only color is grey and grey module is excluded from the calculation."))
        end
    end

    maxVarExplained = 10
    if nPC > maxVarExplained
        @warn "Given nPC is too large. Will use value $maxVarExplained"
    end
    nVarExplained = min(nPC, maxVarExplained)

    nsamples = size(expr, 1)
    nmod = length(modlevels)

    eigengenes = fill(NaN, nsamples, nmod)
    averageExpr = fill(NaN, nsamples, nmod)
    varExplained = fill(NaN, nVarExplained, nmod)
    validMEs = trues(nmod)
    validAEs = falses(nmod)
    isPC = trues(nmod)
    isHub = falses(nmod)
    validColors = collect(colors)

    for (i, mstr) in enumerate(modlevels)
        restrict1 = colorstr .== mstr
        # mergeCloseModules recomputes eigengenes of mostly unchanged modules.
        members = _cache === nothing ? nothing : findall(restrict1)
        if members !== nothing && haskey(_cache, members)
            c = _cache[members]
            eigengenes[:, i], averageExpr[:, i], varExplained[:, i] = c.me, c.ae, c.ve
            isPC[i], isHub[i], validAEs[i] = c.isPC, c.isHub, true
            continue
        end
        datModule = Matrix(expr[:, restrict1]')   # genes x samples
        n = size(datModule, 1)
        p = size(datModule, 2)

        # R leaves a single-gene module alone; its SVD then fails into the hub path.
        if impute && n > 1 && any(isnan, datModule)
            datModule = try
                impute_knn(datModule; k=min(10, n - 1))
            catch err
                # R's try() turns any imputation failure into the hub fallback.
                err isa ArgumentError || rethrow()
                datModule
            end
        end

        # working (possibly scaled) matrix for SVD
        working = scale ? _me_scale_rows(datModule) : copy(datModule)
        # averageExpr always uses scaled expression
        scaledExpr = _me_scale_rows(datModule)

        pc = Float64[]
        svd_ok = false
        try
            ksvd = min(n, p, nPC)
            ksvd = max(ksvd, 1)
            svdres = svd(working)
            V = svdres.V
            ncols = size(V, 2)
            ksvd = min(ksvd, ncols)
            kve = min(n, p, nVarExplained)
            kve = max(kve, 1)
            kve = min(kve, ncols)

            if n > 1 && ncols >= 1
                A = V[:, 1:kve]
                B = working'
                veMat = _cor(A, Matrix(B))
                ve = [_mean_narm(abs2.(r)) for r in eachrow(veMat)]
                for r in 1:min(kve, nVarExplained)
                    varExplained[r, i] = r <= length(ve) ? ve[r] : NaN
                end
            elseif ncols >= 1
                if nVarExplained >= 1
                    varExplained[1, i] = 1.0
                end
            end

            pc = V[:, 1]
            if any(!isfinite, pc)
                throw(ErrorException("SVD produced non-finite values"))
            end
            svd_ok = true

            # average expression
            ae = [_mean_narm(x) for x in eachcol(scaledExpr)]   # skips constant genes
            averageExpr[:, i] = ae

            # align
            if align == "along average"
                corAve = _me_cor_vec(ae, pc)
                if !isfinite(corAve)
                    corAve = 0.0
                end
                if corAve < 0
                    pc = -pc
                end
            end
            eigengenes[:, i] = pc
        catch err
            svd_ok = false
            if subHubs
                try
                    scaledExpr = _me_scale_rows(datModule)   # genes x samples
                    scaledSG = scaledExpr'                     # samples x genes
                    covEx = _pairwise_cov(scaledSG)
                    covEx = [isfinite(x) ? x : 0.0 for x in covEx]
                    modAdj = abs.(covEx) .^ softPower
                    kIM = vec(sum(modAdj, dims=2) ./ size(modAdj, 2)) .^ 3
                    kIM[isnan.(kIM)] .= 0.0
                    if maximum(kIM; init=0.0) > 1
                        kIM = kIM .- 1.0
                    end
                    kIM[isnan.(kIM)] .= 0.0
                    hub = argmax(kIM)
                    alignSign = sign.(covEx[:, hub])
                    alignSign[isnan.(alignSign)] .= 0.0
                    isHub[i] = true
                    isPC[i] = false
                    weights = kIM .* alignSign
                    s = sum(kIM)      # not sum(weights): R normalizes before signs apply
                    if s == 0
                        pc = fill(NaN, p)
                    else
                        pcxMat = scaledSG .* reshape(weights, 1, :)
                        pc = Vector{Float64}(undef, p)
                        for r in 1:p
                            vals = [pcxMat[r, c] for c in 1:size(pcxMat, 2) if isfinite(pcxMat[r, c])]
                            pc[r] = isempty(vals) ? NaN : (sum(vals) / length(vals)) / s
                        end
                    end

                    # varExplained[1] = mean cor^2 over genes
                    corsq = 0.0
                    ng = 0
                    for g in 1:n
                        c = _me_cor_vec(pc, vec(datModule[g, :]))
                        if isfinite(c)
                            corsq += c^2
                            ng += 1
                        end
                    end
                    if nVarExplained >= 1
                        varExplained[1, i] = ng > 0 ? corsq / ng : NaN
                    end

                    ae = Vector{Float64}(undef, p)
                    for r in 1:p
                        vals = [scaledSG[r, c] for c in 1:size(scaledSG,2) if isfinite(scaledSG[r, c])]
                        ae[r] = isempty(vals) ? NaN : sum(vals) / length(vals)
                    end
                    averageExpr[:, i] = ae
                    if align == "along average"
                        corAve = _me_cor_vec(ae, pc)
                        if !isfinite(corAve)
                            corAve = 0.0
                        end
                        if corAve < 0
                            pc = -pc
                        end
                    end
                    eigengenes[:, i] = pc
                    svd_ok = true
                catch err2
                    svd_ok = false
                end
            end

            if !svd_ok
                if trapErrors
                    validMEs[i] = false
                    isPC[i] = false
                    isHub[i] = false
                    validAEs[i] = false
                    validColors[restrict1] .= grey
                    continue
                else
                    throw(err)
                end
            end
        end

        validAEs[i] = true
        members === nothing || (_cache[members] = (me=eigengenes[:, i], ae=averageExpr[:, i],
            ve=varExplained[:, i], isPC=isPC[i], isHub=isHub[i]))
    end

    allOK = all(validMEs)
    allPC = all(isPC)
    allAEOK = all(validAEs)

    if returnValidOnly && any(x -> !x, validMEs)
        _oldvm = copy(validMEs)
        eig2 = eigengenes[:, validMEs]
        ae2 = averageExpr[:, validMEs]
        ve2 = varExplained[:, validMEs]
        validMEs2 = trues(size(eig2, 2))
        isPC2 = _r_logical_subset(isPC, validMEs2)
        isHub2 = _r_logical_subset(isHub, validMEs2)
        validAEs2 = _r_logical_subset(validAEs, validMEs2)
        eigengenes = eig2
        averageExpr = ae2
        varExplained = ve2
        validMEs = validMEs2
        isPC = isPC2
        isHub = isHub2
        validAEs = validAEs2
        modlevels = modlevels[_oldvm]
    end

    ModuleEigengenes(eigengenes, averageExpr, varExplained, nPC,
                     validMEs, validColors, allOK, allPC, isPC, isHub,
                     validAEs, allAEOK, modlevels)
end
