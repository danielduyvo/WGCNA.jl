"""
    overlapTable(labels1, labels2; na_rm=true, ignore=nothing, levels1=nothing, levels2=nothing, log_p=false)
        -> (countTable, pTable, expected, fraction)

Overlap of every module of `labels1` (rows) with every module of `labels2` (columns): genes in common, the
hypergeometric p-value for at least that many, the number expected by chance, and the ratio of both numbers.
Rows and columns follow `levels1` and `levels2`, by default the sorted labels without those in `ignore`. With
`na_rm`, genes without a label on either side are left out altogether.
"""
function overlapTable(labels1, labels2; na_rm::Bool=true, ignore=nothing, levels1=nothing, levels2=nothing, log_p::Bool=false)
    length(labels1) == length(labels2) || throw(ArgumentError("Lengths of labels1 and labels2 must be the same."))
    keep = [!na_rm || !(isnan_or_missing(a) || isnan_or_missing(b)) for (a, b) in zip(labels1, labels2)]
    _overlap(vec(collect(labels1))[keep], vec(collect(labels2))[keep], ignore, levels1, levels2, log_p)
end

function _overlap(l1, l2, ignore, levels1, levels2, log_p)
    levels(l, given) = given !== nothing ? collect(given) :
        [x for x in sort(unique(l)) if ignore === nothing || !(x in ignore)]
    lev1, lev2 = levels(l1, levels1), levels(l2, levels2)
    # Each gene goes to one cell; the last row and column hold labels that are not listed.
    n1, n2 = length(lev1), length(lev2)
    row, col = Dict(l => i for (i, l) in enumerate(lev1)), Dict(l => i for (i, l) in enumerate(lev2))
    counts = zeros(Int, n1 + 1, n2 + 1)
    for (a, b) in zip(l1, l2)
        counts[get(row, a, n1 + 1), get(col, b, n2 + 1)] += 1
    end
    size1, size2, total = vec(sum(counts; dims=2)), vec(sum(counts; dims=1)), length(l1)
    countTable = counts[1:n1, 1:n2]
    expected = Float64[size1[i] * size2[j] / total for i in 1:n1, j in 1:n2]
    p(i, j) = countTable[i, j] == 0 ? (log_p ? 0.0 : 1.0) :
        _phyper_upper(countTable[i, j] - 1, size1[i], total - size1[i], size2[j]; logp=log_p)
    pTable = Float64[(q = p(i, j); isnan(q) ? 1.0 : q) for i in 1:n1, j in 1:n2]
    fraction = Float64[expected[i, j] == 0 ? 0.0 : countTable[i, j] / expected[i, j] for i in 1:n1, j in 1:n2]
    (countTable=countTable, pTable=pTable, expected=expected, fraction=fraction)
end

function isnan_or_missing(x)
    x === missing && return true
    (x isa Real) && isnan(x)
end

"""
    matchLabels(source, reference; pThreshold=0.05, na_rm=true, ignoreLabels, extraLabels) -> Matrix

Relabel each column of `source` (a matrix, or a vector for one column) so that modules overlapping significantly
with a module in `reference` take its label. Other modules get the first unused `extraLabels` (default 1:1000 or
[`standardColors`](@ref)()); `ignoreLabels` (default 0 or `"grey"`) stay as they are. Labels are numbers or strings, and
the result has those of `reference`. Missing labels stay `NaN` or `missing`. With `na_rm`, so does a module that occurs only
where `reference` is missing, as nothing can be said about it.

As in R, the least overlapping source module is never tried, even if it overlaps significantly.
"""
function matchLabels(source, reference::AbstractVector; pThreshold::Real=5e-2, na_rm::Bool=true, ignoreLabels=nothing, extraLabels=nothing)
    numeric = _numeric_labels(reference)
    src = source isa AbstractVector ? reshape(source, :, 1) : source
    size(src, 1) == length(reference) || throw(ArgumentError("Number of rows of 'source' must equal the length of 'reference'."))
    ignore = something(ignoreLabels, numeric ? [0] : ["grey"])
    ignore = ignore isa AbstractVector ? ignore : [ignore]
    extra = something(extraLabels, numeric ? (1:1000) : standardColors())
    ignored = Set(_r_string.(ignore))
    levels(x) = [l for l in sort(unique(filter(!isnan_or_missing, x))) if !(_r_string(l) in ignored)]
    none = numeric ? NaN : missing
    result = Matrix{Any}(undef, size(src))
    for (col, x) in enumerate(eachcol(src))
        both = [!na_rm || !(isnan_or_missing(a) || isnan_or_missing(b)) for (a, b) in zip(x, reference)]
        mods, refMods = levels(x[both]), levels(reference[both])
        if isempty(mods) || isempty(refMods)
            result[:, col] = [isnan_or_missing(l) ? none : l for l in x]
            continue
        end
        P = overlapTable(x, reference; na_rm=na_rm, levels1=mods, levels2=refMods).pTable
        new = Dict{String,Any}(_r_string(l) => l for l in ignore)
        for r in sortperm(vec(minimum(P, dims=1)))
            free = filter(s -> !haskey(new, _r_string(mods[s])), sortperm(P[:, r])[1:(end - 1)])
            isempty(free) || P[free[1], r] > pThreshold || (new[_r_string(mods[free[1]])] = refMods[r])
        end
        used = union(ignored, _r_string.(refMods), _r_string.(mods))
        spare = Iterators.Stateful(e for e in extra if !(_r_string(e) in used))
        for m in mods
            haskey(new, _r_string(m)) || (new[_r_string(m)] = isempty(spare) ? none : popfirst!(spare))
        end
        result[:, col] = [isnan_or_missing(l) ? none : get(new, _r_string(l), none) for l in x]
    end
    numeric && all(l -> l isa Number, result) ? Float64.(result) : identity.(result)
end
