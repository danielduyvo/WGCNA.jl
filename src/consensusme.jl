# Consensus dissimilarity and ordering of module eigengenes (M6).

function _charmatch_method(method::AbstractString)
    methods = ["consensus", "majority"]
    matches = [i for (i, m) in enumerate(methods) if startswith(m, String(method))]
    length(matches) == 1 || throw(ArgumentError(
        "Unrecognized method '$method'. Recognized: " * join(methods, ", ")))
    return matches[1]
end

# Average ranks (ties.method = "average").
function _avg_rank(v::AbstractVector{<:Real})
    n = length(v)
    ord = sortperm(collect(v))
    ranks = zeros(Float64, n)
    i = 1
    while i <= n
        j = i
        while j < n && v[ord[j+1]] == v[ord[i]]
            j += 1
        end
        avg = (i + j) / 2.0
        for k in i:j
            ranks[ord[k]] = avg
        end
        i = j + 1
    end
    return ranks
end

function _distvec_to_matrix(x::AbstractVector{<:Real}, n::Int; diagValue::Real=0.0)
    M = Matrix{Float64}(undef, n, n)
    for i in 1:n
        M[i, i] = Float64(diagValue)
    end
    idx = 1
    for j in 1:(n-1)
        for i in (j+1):n
            v = Float64(x[idx])
            M[i, j] = v
            M[j, i] = v
            idx += 1
        end
    end
    return M
end

function _equalizeQuantiles(data::Matrix{Float64}; summaryType::AbstractString="mean")
    nr, nc = size(data)
    data_sorted = sort(data, dims=1)
    refSample = Vector{Float64}(undef, nr)
    if summaryType == "median"
        for r in 1:nr
            vals = [data_sorted[r, c] for c in 1:nc if isfinite(data_sorted[r, c])]
            refSample[r] = isempty(vals) ? NaN : (length(vals) == 1 ? vals[1] :
                (let s = sort(vals); m = length(s);
                    m % 2 == 1 ? s[(m+1)÷2] : (s[m÷2] + s[m÷2+1]) / 2.0 end))
        end
    else
        for r in 1:nr
            s = 0.0; cnt = 0
            for c in 1:nc
                v = data_sorted[r, c]
                if isfinite(v); s += v; cnt += 1; end
            end
            refSample[r] = cnt == 0 ? NaN : s / cnt
        end
    end
    ranks = Matrix{Float64}(undef, nr, nc)
    for c in 1:nc
        ranks[:, c] = _avg_rank(data[:, c])
    end
    ranksr = round.(Int, ranks)
    out = Matrix{Float64}(undef, nr, nc)
    for i in 1:nr, c in 1:nc
        r = clamp(ranksr[i, c], 1, nr)
        out[i, c] = refSample[r]
    end
    return out
end

"""
    consensusMEDissimilarity(MEs; useAbs=false, useSets=nothing, method="consensus")

Consensus dissimilarity among sets of module eigengenes (R's
`consensusMEDissimilarity`). `MEs` may be a single [`ModuleEigengenes`] or a
vector of them (multi-set). Returns a `Matrix{Float64}`.
"""
function consensusMEDissimilarity(MEs; useAbs::Bool=false, useSets=nothing,
                                  method::AbstractString="consensus")
    single = MEs isa ModuleEigengenes
    mevec = single ? [MEs] : collect(MEs)
    nSets = length(mevec)
    m = _charmatch_method(method)
    if useSets === nothing
        useSets = collect(1:nSets)
    else
        useSets = Int.(useSets)
    end
    isempty(useSets) && (useSets = collect(1:nSets))

    diss_list = Vector{Matrix{Float64}}()
    for set in useSets
        ME = mevec[set]
        C = cor(ME.eigengenes; use="pairwise.complete.obs")
        D = useAbs ? (1 .- abs.(C)) : (1 .- C)
        push!(diss_list, Matrix{Float64}(D))
    end

    ConsDiss = copy(diss_list[1])
    if m == 1  # consensus: pmax across sets
        for k in 2:length(diss_list)
            ConsDiss = max.(ConsDiss, diss_list[k])
        end
    else  # majority: average across sets
        for k in 2:length(diss_list)
            ConsDiss = ConsDiss .+ diss_list[k]
        end
        ConsDiss = ConsDiss ./ nSets
    end
    return ConsDiss
end

"""
    _consensusMEDissimilarity(MEs; ...)

Julia port of R's dotted `.consensusMEDissimilarity`: excludes the grey module,
aggregates across sets by quantile, with optional quantile equalization.
"""
function _consensusMEDissimilarity(MEs; useSets=nothing,
                                   corOptions=Dict("use" => "pairwise.complete.obs"),
                                   equalizeQuantiles::Bool=false,
                                   quantileSummary::AbstractString="mean",
                                   consensusQuantile::Real=0.0,
                                   useAbs::Bool=false,
                                   greyName::AbstractString="ME0")
    single = MEs isa ModuleEigengenes
    mevec = single ? [MEs] : collect(MEs)
    nSets = length(mevec)
    greyLevel = _strip_me_prefix(greyName)
    if useSets === nothing
        useSets = collect(1:nSets)
    else
        useSets = Int.(useSets)
    end
    isempty(useSets) && (useSets = collect(1:nSets))

    levels0 = mevec[1].levels
    useMEs_idx = [i for i in 1:length(levels0) if levels0[i] != greyLevel]
    nUseMEs = length(useMEs_idx)
    if nUseMEs == 0
        return Matrix{Float64}(undef, 0, 0)
    end

    use_str = if corOptions isa AbstractDict
        get(corOptions, "use", get(corOptions, :use, "pairwise.complete.obs"))
    else
        "pairwise.complete.obs"
    end

    nUseSets = length(useSets)
    MEDiss = Array{Float64}(undef, nUseMEs, nUseMEs, nUseSets)
    for (sk, set) in enumerate(useSets)
        ME = mevec[set]
        sub = ME.eigengenes[:, useMEs_idx]
        C = cor(sub; use=String(use_str))
        D = useAbs ? (1 .- abs.(C)) : (1 .- C)
        MEDiss[:, :, sk] = D
    end

    if equalizeQuantiles
        ndist = nUseMEs * (nUseMEs - 1) ÷ 2
        distMat = Matrix{Float64}(undef, ndist, nUseSets)
        for sk in 1:nUseSets
            col = Vector{Float64}(undef, ndist)
            idx = 1
            for j in 1:(nUseMEs-1)
                for i in (j+1):nUseMEs
                    col[idx] = MEDiss[i, j, sk]
                    idx += 1
                end
            end
            distMat[:, sk] = col
        end
        normd = _equalizeQuantiles(distMat; summaryType=quantileSummary)
        for sk in 1:nUseSets
            col = normd[:, sk]
            MEDiss[:, :, sk] = _distvec_to_matrix(col, nUseMEs; diagValue=0.0)
        end
    end

    ConsDiss = Matrix{Float64}(undef, nUseMEs, nUseMEs)
    prob = 1.0 - Float64(consensusQuantile)
    for i in 1:nUseMEs, j in 1:nUseMEs
        vals = [MEDiss[i, j, sk] for sk in 1:nUseSets if isfinite(MEDiss[i, j, sk])]
        ConsDiss[i, j] = isempty(vals) ? NaN : quantile_type7(vals, prob)
    end
    return ConsDiss
end

"""
    consensusOrderMEs(MEs; useAbs=false, useSets=nothing, greyLast=true,
                      greyName="MEgrey", method="consensus")

Orders MEs by the dendrogram of their consensus dissimilarity (R's
`consensusOrderMEs`). Returns reordered MEs (single or vector matching input).
"""
function consensusOrderMEs(MEs; useAbs::Bool=false, useSets=nothing,
                           greyLast::Bool=true, greyName::AbstractString="MEgrey",
                           method::AbstractString="consensus")
    single = MEs isa ModuleEigengenes
    mevec = single ? [MEs] : collect(MEs)
    nSets = length(mevec)
    Diss = consensusMEDissimilarity(mevec; useAbs=useAbs, useSets=useSets, method=method)
    if useSets === nothing
        us = collect(1:nSets)
    else
        us = Int.(useSets)
    end
    isempty(us) && (us = collect(1:nSets))
    levels = mevec[us[1]].levels
    ord = _clustOrder(Diss, levels; greyLast=greyLast, greyName=greyName)
    out = orderMEs(mevec; greyLast=greyLast, greyName=greyName, order=ord, useSets=useSets)
    return single ? out[1] : out
end
