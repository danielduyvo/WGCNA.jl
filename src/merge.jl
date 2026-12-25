# collapseRows, collapseRowsUsingKME (R/collapseRows*.R) and overlapTableUsingKME.

const _COLLAPSE_METHODS = ("function", "ME", "MaxMean", "maxRowVariance", "MinMean",
                           "absMinMean", "absMaxMean", "Average")

function _collapse_function(method, methodFunction)
    rowsum(D) = [sum(_nn(r); init=0.0) for r in eachrow(D)]
    pick(score) = D -> D[_which_max(score(D)), :]
    method == "MaxMean" ? pick(rowsum) :
    method == "MinMean" ? pick(D -> -rowsum(D)) :
    method == "absMaxMean" ? D -> pick(rowsum)(abs.(D)) :
    method == "absMinMean" ? D -> pick(M -> -rowsum(M))(abs.(D)) :
    method == "maxRowVariance" ? pick(D -> [_var_narm(r) for r in eachrow(D)]) :
    method == "Average" ? D -> vec(mean(D; dims=1)) :
    methodFunction isa Function ? methodFunction :
    throw(ArgumentError("method=\"function\" needs methodFunction."))
end

"""
    collapseRows(datET, rowGroup, rowID; method="MaxMean", connectivityBasedCollapsing=false,
                 methodFunction=nothing, connectivityPower=1, selectFewestMissing=true,
                 thresholdCombine=nothing, rowNames=rowID)

Reduce the rows of `datET` (e.g. probes) to one per group (e.g. gene). `rowID` and
`rowGroup` map row names to groups; `rowNames` names the rows of `datET` when they are not
in `rowID` order. `method` is `"MaxMean"`, `"maxRowVariance"`, `"MinMean"`,
`"absMinMean"`, `"absMaxMean"`, `"Average"`, `"ME"`, or `"function"` with `methodFunction`
taking a matrix and returning a row.

Returns `(datETcollapsed, rowNames, group2row, selectedRow)`: `rowNames` labels the
collapsed rows, `group2row` has columns group and selected row ID, and `selectedRow` flags
the rows of `datET` that were kept, among those with a group.

Invalid input is an error, where R prints a message and returns 0. Names sort by code
point; R sorts by locale, which can change row order and how ties resolve.
"""
function collapseRows(datET::AbstractMatrix{<:Real}, rowGroup::AbstractVector, rowID::AbstractVector;
                      method::AbstractString="MaxMean", connectivityBasedCollapsing::Bool=false,
                      methodFunction=nothing, connectivityPower::Real=1, selectFewestMissing::Bool=true,
                      thresholdCombine=nothing, rowNames::AbstractVector=rowID)
    method in _COLLAPSE_METHODS ||
        throw(ArgumentError("method must be one of $(join(_COLLAPSE_METHODS, ", "))."))
    length(rowGroup) == length(rowID) || throw(ArgumentError("rowGroup and rowID are not the same length."))
    any(isnan_or_missing, rowID) && throw(ArgumentError("rowID contains missing entries."))
    ids = string.(rowID)
    allunique(ids) || throw(ArgumentError("rowID contains duplicate entries."))
    length(rowNames) == size(datET, 1) || throw(ArgumentError("rowNames must name every row of datET."))
    groupOf = Dict{String,String}()
    for (i, g) in zip(ids, rowGroup)
        (isnan_or_missing(g) || g == "") || (groupOf[i] = string(g))
    end
    length(groupOf) < length(ids) && @warn "rowGroup contains missing or blank entries; these rows are removed."
    named = string.(rowNames)
    rows = [i for i in eachindex(named) if haskey(groupOf, named[i])]
    D, nms = Matrix{Float64}(datET[rows, :]), named[rows]
    grp = [groupOf[k] for k in nms]
    input = copy(nms)

    # Drop rows more than 90% missing and, optionally, all but the most complete in each group.
    if any(isnan, D)
        nmiss = [count(isnan, r) for r in eachrow(D)]
        keep = nmiss .< 90 * size(D, 2) / 100
        if selectFewestMissing
            fewest = Dict{String,Int}()
            for (g, m) in zip(grp, nmiss)
                fewest[g] = min(get(fewest, g, typemax(Int)), m)
            end
            keep .&= [m == fewest[g] for (g, m) in zip(grp, nmiss)]
        end
        D, nms, grp = D[keep, :], nms[keep], grp[keep]
    end
    selected(k) = [x in k for x in input]
    if thresholdCombine !== nothing && -1 <= thresholdCombine <= 1
        keep = _combine_similar(D, grp, Float64(thresholdCombine))
        return (datETcollapsed=D[keep, :], rowNames=nms[keep], group2row=hcat(grp[keep], nms[keep]),
                selectedRow=selected(Set(nms[keep])))
    end
    length(nms) > 1 || throw(ArgumentError("fewer than two usable rows of datET are in rowID."))

    o = sortperm(nms)
    D, nms, grp = D[o, :], nms[o], grp[o]
    groups = sort(unique(grp))
    placeholder(tag) = hcat(groups, tag .* "." .* groups)
    if method == "ME"
        E = moduleEigengenes(permutedims(D), grp)
        return (datETcollapsed=permutedims(E.eigengenes), rowNames=groups, group2row=placeholder("ME"),
                selectedRow=falses(length(input)))
    end
    f = _collapse_function(method, methodFunction)
    power = connectivityPower > 0 ? connectivityPower : 2
    out = Matrix{Float64}(undef, length(groups), size(D, 2))
    chosen = Vector{String}(undef, length(groups))
    for (k, g) in enumerate(groups)
        idx = findall(==(g), grp)
        sub = D[idx, :]
        if length(idx) == 1
            out[k, :] = sub[1, :]
            chosen[k] = nms[idx[1]]
            continue
        end
        if connectivityBasedCollapsing && length(idx) > 2
            A = (0.5 .+ 0.5 .* _cor(permutedims(sub))) .^ power
            out[k, :] = sub[_which_max([sum(_nn(r); init=0.0) for r in eachrow(A)]), :]
        else
            out[k, :] = f(sub)
        end
        chosen[k] = nms[idx[argmax([count(sub[r, :] .== out[k, :]) for r in eachindex(idx)])]]
    end
    if method in ("function", "Average")
        return (datETcollapsed=out, rowNames=groups, group2row=placeholder(method),
                selectedRow=falses(length(input)))
    end
    (datETcollapsed=out, rowNames=groups, group2row=hcat(groups, chosen), selectedRow=selected(Set(chosen)))
end

# .filterSimilarPS: within each group, repeatedly drop the lower-mean row of the most
# correlated pair until none exceeds the threshold. Returns the rows kept.
function _combine_similar(D, grp, thresh)
    any(isnan, D) && throw(ArgumentError("thresholdCombine requires complete data."))
    keep = trues(length(grp))
    for g in unique(grp)
        while true
            idx = [i for i in eachindex(grp) if keep[i] && grp[i] == g]
            length(idx) < 2 && break
            C = _cor(permutedims(D[idx, :]))
            for i in eachindex(idx)
                C[i, i] = -2
            end
            hit = argmax(C)                      # first maximum, column-major
            C[hit] > thresh || break
            i, j = idx[hit[1]], idx[hit[2]]
            mi, mj = mean(view(D, i, :)), mean(view(D, j, :))
            mi <= mj && (keep[i] = false)        # equal means drop both rows, as in R
            mj <= mi && (keep[j] = false)
        end
    end
    findall(keep)
end

"""
    collapseRowsUsingKME(MM, Gin; Pin=nothing, kMEcols=axes(MM, 2))

Keep, for each group in `Gin`, the row of the kME table `MM` with the highest value in any
of `kMEcols`. Returns `(MMcollapsed, rowNames, group2Row, selectedRow)`; rows are identified
by `Pin`, or by index.
"""
function collapseRowsUsingKME(MM::AbstractMatrix{<:Real}, Gin::AbstractVector; Pin=nothing,
                              kMEcols=axes(MM, 2))
    n = size(MM, 1)
    length(Gin) == n || throw(ArgumentError("Gin must have one entry per row of MM."))
    ids = _node_names(Pin, n)
    G = string.(Gin)
    maxC = [maximum(MM[i, j] for j in kMEcols) for i in 1:n]
    any(isnan, maxC) && throw(ArgumentError("MM contains missing values."))
    groups = sort(unique(G))
    rows = [(idx = findall(==(g), G); idx[argmax(maxC[idx])]) for g in groups]
    (MMcollapsed=Matrix{Float64}(MM[rows, :]), rowNames=groups, group2Row=hcat(groups, ids[rows]),
     selectedRow=[i in rows for i in 1:n])
end

# Strip "ME", then "PC", when every name contains it (R uses grep, so anywhere).
function _strip_module_prefix(mods)
    for prefix in ("ME", "PC")
        all(m -> occursin(prefix, m), mods) && (mods = [m[nextind(m, 0, 3):end] for m in mods])
    end
    mods
end

"""
    overlapTableUsingKME(dat1, dat2, colorh1, colorh2; MEs1=nothing, MEs2=nothing,
        name1="MM1", name2="MM2", cutoffMethod="assigned", cutoff=0.5, omitGrey=true,
        datIsExpression=true, geneNames1=nothing, geneNames2=nothing,
        modules1=nothing, modules2=nothing)

Hypergeometric overlap of modules between two data sets, over genes in both. Module
membership follows `cutoffMethod`: `"assigned"` (the colors), `"kME"` (kME >= `cutoff`),
`"numGenes"` (the top `cutoff` genes) or `"pvalue"` (kME p-value <= `cutoff`).

With `datIsExpression=false`, `dat1` and `dat2` are genes x modules kME tables.
`modules1`/`modules2` name the columns of supplied eigengenes or kME tables. Genes are
matched by name; without names, by column number.

Returns `(PvaluesHypergeo, AllCommonGenes, Genes1, Genes2, OverlappingGenes, rowNames,
colNames)`; the gene lists are vectors of `name => genes`.
"""
function overlapTableUsingKME(dat1::AbstractMatrix{<:Real}, dat2::AbstractMatrix{<:Real},
        colorh1::AbstractVector, colorh2::AbstractVector; MEs1=nothing, MEs2=nothing,
        name1::AbstractString="MM1", name2::AbstractString="MM2",
        cutoffMethod::AbstractString="assigned", cutoff::Real=0.5, omitGrey::Bool=true,
        datIsExpression::Bool=true, geneNames1=nothing, geneNames2=nothing,
        modules1=nothing, modules2=nothing)
    how = isempty(cutoffMethod) ? ' ' : first(cutoffMethod)
    how in ('a', 'k', 'n', 'p') || throw(ArgumentError("cutoffMethod entered is not supported."))
    how == 'p' && !datIsExpression &&
        throw(ArgumentError("p-values are not calculated if datIsExpression=false. Choose another cutoffMethod."))

    function membership(dat, colorh, MEs, geneNames, modules, name)
        gdim = datIsExpression ? 2 : 1
        colors = string.(colorh)
        size(dat, gdim) == length(colors) ||
            throw(ArgumentError("input data and color vectors must have the same length."))
        G = geneNames === nothing ? collect(1:length(colors)) : collect(geneNames)
        length(G) == length(colors) || throw(ArgumentError("gene names must match the data."))
        P = nothing
        if datIsExpression
            if MEs === nothing
                e = moduleEigengenes(Matrix{Float64}(dat), colors; excludeGrey=omitGrey)
                MEs, mods = e.eigengenes, e.levels
            else
                modules === nothing && throw(ArgumentError("modules must name the columns of the given eigengenes."))
                mods = _strip_module_prefix(string.(modules))
            end
            cp = corAndPvalue(Matrix{Float64}(dat), Matrix{Float64}(MEs))
            M, P = cp.cor, cp.p
        else
            modules === nothing && throw(ArgumentError("modules must name the columns of the kME table."))
            o = sortperm(string.(modules))
            M, mods = Matrix{Float64}(dat)[:, o], _strip_module_prefix(string.(modules)[o])
            if omitGrey
                ok = mods .!= "grey"
                M, mods = M[:, ok], mods[ok]
            end
        end
        length(setdiff(mods, colors)) > omitGrey &&
            throw(ArgumentError("MEs cannot include colors with no genes assigned."))
        (genes=G, colors=colors, M=M, P=P, mods=mods, names=name .* "_" .* mods)
    end
    s1 = membership(dat1, colorh1, MEs1, geneNames1, modules1, name1)
    s2 = membership(dat2, colorh2, MEs2, geneNames2, modules2, name2)
    common = sort(unique(intersect(s1.genes, s2.genes)))
    function lists(s)
        at = Dict(g => i for (i, g) in Iterators.reverse(enumerate(s.genes)))
        rows = [at[g] for g in common]
        map(eachindex(s.mods)) do j
            in_ = how == 'a' ? s.colors[rows] .== s.mods[j] :
                  how == 'p' ? s.P[rows, j] .<= cutoff :
                  how == 'k' ? s.M[rows, j] .>= cutoff :
                  _rank_average(-s.M[rows, j]) .<= cutoff
            common[in_]
        end
    end
    g1, g2 = lists(s1), lists(s2)
    total = length(common)
    ov = [intersect(a, b) for a in g1, b in g2]
    pv = map(CartesianIndices(ov)) do I
        a, b = length(g1[I[1]]), length(g2[I[2]])
        S = _phyper_upper(length(ov[I]), a, total - a, b)
        # R reports P(X > overlap), or -log(P(X <= overlap)) once that is below 1e-10.
        L = -log1p(-S)
        L > 1e-10 ? S : L
    end
    (PvaluesHypergeo=pv, AllCommonGenes=common, Genes1=s1.names .=> g1, Genes2=s2.names .=> g2,
     OverlappingGenes=[string(s1.names[i], "_", s2.names[j]) => ov[i, j] for i in eachindex(g1) for j in eachindex(g2)],
     rowNames=s1.names, colNames=s2.names)
end
