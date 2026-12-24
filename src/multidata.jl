"""
    DataSet

One set in a [`MultiData`](@ref): its `data`, usually a samples-by-genes `Matrix{Float64}`,
plus attributes. Row and column names live in `attrs[:rownames]` and `attrs[:colnames]`,
since Julia matrices carry none.
"""
struct DataSet{T}
    data::T
    attrs::Dict{Symbol,Any}
end

DataSet(data::AbstractMatrix{<:Real}; attrs...) = DataSet(Matrix{Float64}(data), Dict{Symbol,Any}(attrs))
DataSet(data; attrs...) = DataSet(data, Dict{Symbol,Any}(attrs))

"""
    MultiData

R's `multiData`: a named collection of data sets, each a [`DataSet`](@ref). Sets normally
share their columns (genes); results of [`mtd_apply`](@ref) may hold anything.
"""
struct MultiData{T}
    sets::Vector{DataSet{T}}
    names::Vector{String}
end

function MultiData(sets::AbstractVector{<:DataSet}, names::AbstractVector{<:AbstractString})
    length(names) == length(sets) || throw(ArgumentError("need one name per data set."))
    T = isempty(sets) ? Any : mapreduce(s -> typeof(s.data), typejoin, sets)
    MultiData{T}(DataSet{T}[DataSet{T}(s.data, s.attrs) for s in sets], String.(names))
end

function MultiData(items::AbstractVector; names::Union{Nothing,AbstractVector{<:AbstractString}}=nothing)
    sets = DataSet[x isa DataSet ? x : DataSet(x) for x in items]
    MultiData(sets, names === nothing ? ["Set_$i" for i in eachindex(sets)] : names)
end

MultiData(mats::Union{DataSet,AbstractMatrix{<:Real}}...) = MultiData(collect(Any, mats))

"`multiData(name1=X1, name2=X2)` or `multiData(X1, X2)`; see [`MultiData`](@ref)."
function MultiData(; kwargs...)
    isempty(kwargs) && return MultiData(DataSet[], String[])
    MultiData(collect(Any, values(values(kwargs))); names=collect(String.(keys(kwargs))))
end
multiData(args...; kwargs...) = MultiData(args...; kwargs...)

# Base interface
Base.length(m::MultiData) = length(m.sets)
Base.getindex(m::MultiData, i::Int) = m.sets[i]
Base.getindex(m::MultiData, i::AbstractVector{Int}) = MultiData(m.sets[i], m.names[i])
Base.iterate(m::MultiData) = iterate(m.sets)
Base.iterate(m::MultiData, s) = iterate(m.sets, s)
Base.names(m::MultiData) = m.names
Base.eltype(::Type{MultiData{T}}) where {T} = DataSet{T}

# Accessor helpers
data(m::MultiData, i::Int) = m.sets[i].data
data(m::MultiData) = [s.data for s in m.sets]

list2multiData(lst::AbstractVector; names=nothing) = MultiData(lst; names=names)
multiData2list(m::MultiData) = data(m)

# ----------------------------------------------------------------------------
# Structure checks
# ----------------------------------------------------------------------------

_ncols(x) = x isa AbstractMatrix ? size(x, 2) : 1       # R's .permissiveDim
_nrows(x) = x isa AbstractMatrix ? size(x, 1) : length(x)

"""
    checkSets(data; checkStructure=false, useSets=nothing)
        -> (nSets, nGenes, nSamples, structureOK)

Dimensions of a [`MultiData`](@ref). Sets with differing numbers of columns are an error,
or `structureOK=false` with `checkStructure`. Sets outside `useSets` get 0 samples.
"""
function checkSets(data; checkStructure::Bool=false, useSets=nothing)
    if !(data isa MultiData)
        n = data isa Union{AbstractArray,Tuple} ? length(data) : 1
        n == 0 && throw(ArgumentError("No data given."))
        checkStructure || throw(ArgumentError("data is not a MultiData. Consider using fixDataStructure."))
        return (nSets=n, nGenes=0, nSamples=[0], structureOK=false)
    end
    n = length(data)
    n == 0 && throw(ArgumentError("No data given."))
    use = useSets === nothing ? (1:n) : useSets
    nGenes = _ncols(data[first(use)].data)
    nSamples = zeros(Int, n)
    ok = true
    for set in use
        if _ncols(data[set].data) != nGenes
            checkStructure || throw(ArgumentError("Incompatible number of genes in set $(first(use)) and $set."))
            ok = false
        end
        nSamples[set] = _nrows(data[set].data)
    end
    (nSets=n, nGenes=nGenes, nSamples=nSamples, structureOK=ok)
end

"Number of sets, after [`checkSets`](@ref) has accepted the structure."
nSets(multiData; kwargs...) = checkSets(multiData; kwargs...).nSets

"Whether `x` is a [`MultiData`](@ref); with `strict`, also non-empty with equal numbers of columns."
function isMultiData(x; strict::Bool=true)
    x isa MultiData || return false
    strict || return true
    !isempty(x.sets) && allequal(_ncols(s.data) for s in x.sets)
end

"Wrap a single matrix, or a vector of matrices, as a [`MultiData`](@ref)."
fixDataStructure(data::MultiData) = data
fixDataStructure(data::AbstractMatrix) = MultiData([data])
fixDataStructure(data::AbstractVector{<:AbstractMatrix}) = MultiData(data)

# ----------------------------------------------------------------------------
# Subsetting and names
# ----------------------------------------------------------------------------

_nonneg_indices(i::AbstractVector{Bool}, n, what) = length(i) == n ? findall(i) :
    throw(ArgumentError("logical '$what' must have length $n."))
function _nonneg_indices(i, n, what)
    all(k -> 1 <= k <= n, i) || throw(ArgumentError("'$what' must lie in 1:$n; use invert=true to exclude."))
    collect(Int, i)
end

# Rows and columns of a set, carrying its row and column names along.
function _subset(s::DataSet, rows, cols)
    a = Dict{Symbol,Any}()
    haskey(s.attrs, :rownames) && (a[:rownames] = s.attrs[:rownames][rows])
    haskey(s.attrs, :colnames) && (a[:colnames] = s.attrs[:colnames][cols])
    DataSet(s.data[rows, cols], a)
end

"""
    mtd_subset(multiData; rowIndex=nothing, colIndex=nothing, invert=false,
               permissive=false, drop=false)

Select rows (`rowIndex`: one index vector per set) and columns (`colIndex`: indices or
column names, shared by all sets). `invert` excludes the given entries instead.
`permissive` admits sets with different numbers of columns; `drop` turns one-row or
one-column results into vectors.

As in R, column *names* are looked up in the first set and the resulting positions reused
in the others, unless `permissive`; sets with differently ordered columns need
`permissive=true` or [`keepCommonProbes`](@ref) first.
"""
function mtd_subset(multiData::MultiData; rowIndex=nothing, colIndex=nothing, invert::Bool=false,
                    permissive::Bool=false, drop::Bool=false)
    length(multiData) == 0 && return multiData
    checkSets(multiData; checkStructure=permissive).structureOK || colIndex === nothing ||
        @warn "mtd_subset: applying column selection on data sets that do not have the same number of columns."
    rowIndex === nothing || length(rowIndex) == length(multiData) ||
        throw(ArgumentError("If given, 'rowIndex' must have one component per set."))
    named = colIndex isa AbstractVector{<:AbstractString}
    out = DataSet[]
    for (k, s) in enumerate(multiData)
        nr, nc = size(s.data)
        pick(idx, n, what) = idx === nothing ? collect(1:n) :
            (i = _nonneg_indices(idx, n, what); invert ? setdiff(1:n, i) : i)
        ci = named ? _match_colnames(multiData[permissive ? k : 1], colIndex, permissive ? k : 1) : colIndex
        d = _subset(s, pick(rowIndex === nothing ? nothing : rowIndex[k], nr, "rowIndex"), pick(ci, nc, "colIndex"))
        push!(out, drop && 1 in size(d.data) ? DataSet(vec(d.data)) : d)
    end
    MultiData(out, multiData.names)
end

function _match_colnames(s::DataSet, wanted, set)
    have = get(s.attrs, :colnames, String[])
    i = indexin(wanted, have)
    any(isnothing, i) && throw(ArgumentError(
        "Cannot match the following entries in 'colIndex' to column names in set $set: " *
        join(first(wanted[isnothing.(i)], 5), ", ")))
    Int.(i)
end

"Column names of the first set, or `nothing`."
mtd_colnames(multiData::MultiData) =
    length(multiData) == 0 ? nothing : get(multiData[1].attrs, :colnames, nothing)

_with_attr(s::DataSet, key, value) = DataSet(s.data, merge(s.attrs, Dict{Symbol,Any}(key => value)))

"Copy of `multiData` with the same column names in every set."
function mtd_setColnames(multiData::MultiData, colnames::AbstractVector{<:AbstractString})
    length(multiData) == 0 && return multiData
    length(colnames) == checkSets(multiData).nGenes || throw(ArgumentError("need one name per column."))
    mtd_setAttr(multiData, :colnames, [String.(colnames)])
end

"Copy of `multiData` with attribute `attribute` set from `valueList`, recycled over sets."
function mtd_setAttr(multiData::MultiData, attribute::Union{Symbol,AbstractString}, valueList)
    length(multiData) == 0 && return multiData
    checkSets(multiData)
    MultiData([_with_attr(s, Symbol(attribute), valueList[mod1(k, length(valueList))])
               for (k, s) in enumerate(multiData)], multiData.names)
end

"Stack all sets by rows, warning when their column names differ."
function mtd_rbindSelf(multiData::MultiData)
    checkSets(multiData)
    ref = mtd_colnames(multiData)
    for (k, s) in enumerate(multiData)
        cn = get(s.attrs, :colnames, nothing)
        cn === nothing || cn == ref || @warn "mtd_rbindSelf: column names of the first set and set $k do not agree."
    end
    reduce(vcat, data(multiData))
end

"""
    keepCommonProbes(multiExpr; orderBy=1)

Restrict every set to the columns named in all of them, in the order of set `orderBy`.
Every set needs column names. A repeated name yields every combination of its columns, as
in R's `merge`. (R errors on a single set; here it is returned unchanged.)
"""
function keepCommonProbes(multiExpr::MultiData; orderBy::Integer=1)
    checkSets(multiExpr)
    cn = [get(s.attrs, :colnames, nothing) for s in multiExpr]
    any(isnothing, cn) && throw(ArgumentError("every set needs column names; see mtd_setColnames."))
    length(multiExpr) == 1 && return multiExpr
    keys, index = String.(cn[orderBy]), Vector{Int}[]
    for names in cn
        x, y = Int[], Int[]
        for key in unique(keys), i in findall(==(key), keys), j in findall(==(key), names)
            push!(x, i)
            push!(y, j)
        end
        index = push!([v[x] for v in index], y)
        keys = keys[x]
    end
    MultiData([_subset(s, 1:size(s.data, 1), index[k]) for (k, s) in enumerate(multiExpr)], multiExpr.names)
end

# ----------------------------------------------------------------------------
# Applying functions over sets
# ----------------------------------------------------------------------------

# Which sets to compute, given earlier results and the sets to refresh.
function _calculate_indicator(n::Int, existing, update)
    calc = trues(n)
    existing === nothing && return calc
    m = length(existing)
    1 <= m <= n || throw(ArgumentError("existing results must cover between 1 and $n sets, not $m."))
    calc[1:m] .= false
    if update !== nothing
        all(in(1:n), update) || throw(ArgumentError("update indices must be between 1 and $n."))
        calc[collect(Int, update)] .= true
    end
    calc
end

function _mtd_collect(f, n, names, existing, update, base, simplify, returnList, verbose, indent, what)
    calc = _calculate_indicator(n, existing, update)
    sets = Vector{DataSet}(undef, n)
    for k in 1:n
        verbose > 0 && calc[k] && println("  "^indent, what, ": working on set ", k)
        sets[k] = !calc[k] ? existing[k] : base === nothing ? DataSet(f(k)) :
                  DataSet(f(k), copy(base[k].attrs))
    end
    out = MultiData(sets, names)
    simplify ? mtd_simplify(out) : returnList ? multiData2list(out) : out
end

"""
    mtd_apply(multiData, FUN, args...; mdaExistingResults=nothing, mdaUpdateIndex=nothing,
              mdaCopyNonData=false, mdaSimplify=false, returnList=false,
              mdaVerbose=0, mdaIndent=0, kwargs...)

`FUN(data, args...; kwargs...)` for each set, as a new [`MultiData`](@ref). With
`mdaExistingResults`, only sets beyond those results and sets in `mdaUpdateIndex` are
computed. `mdaCopyNonData` carries the input's attributes over. `mdaSimplify` returns an
array if possible ([`mtd_simplify`](@ref)); `returnList` a plain vector.
"""
function mtd_apply(multiData::MultiData, FUN, args...; mdaExistingResults=nothing, mdaUpdateIndex=nothing,
                   mdaCopyNonData::Bool=false, mdaSimplify::Bool=false, returnList::Bool=false,
                   mdaVerbose::Integer=0, mdaIndent::Integer=0, kwargs...)
    mdaSimplify && mdaCopyNonData && throw(ArgumentError("Non-data copying is not compatible with simplification."))
    _mtd_collect(k -> FUN(multiData[k].data, args...; kwargs...), length(multiData), multiData.names,
                 mdaExistingResults, mdaUpdateIndex, mdaCopyNonData ? multiData : nothing,
                 mdaSimplify, returnList, mdaVerbose, mdaIndent, "mtd_apply")
end

"""
    mtd_applyToSubset(multiData, FUN, args...; mdaRowIndex=nothing, mdaColIndex=nothing, ...)

[`mtd_apply`](@ref) on the given rows (one index vector per set) and columns of each set.
In WGCNA 1.74 this function always errors; the behaviour here is the documented one.
"""
function mtd_applyToSubset(multiData::MultiData, FUN, args...; mdaRowIndex=nothing, mdaColIndex=nothing,
                           mdaExistingResults=nothing, mdaUpdateIndex=nothing,
                           mdaCopyNonData::Bool=false, mdaSimplify::Bool=false, returnList::Bool=false,
                           mdaVerbose::Integer=0, mdaIndent::Integer=0, kwargs...)
    mdaSimplify && mdaCopyNonData && throw(ArgumentError("Non-data copying is not compatible with simplification."))
    sub = mtd_subset(multiData; rowIndex=mdaRowIndex, colIndex=mdaColIndex)
    _mtd_collect(k -> FUN(sub[k].data, args...; kwargs...), length(multiData), multiData.names,
                 mdaExistingResults, mdaUpdateIndex, mdaCopyNonData ? multiData : nothing,
                 mdaSimplify, returnList, mdaVerbose, mdaIndent, "mtd_applyToSubset")
end

"""
    mtd_mapply(FUN, args...; MoreArgs=(;), mdma_argIsMultiData=nothing,
               mdmaExistingResults=nothing, mdmaUpdateIndex=nothing, mdmaSimplify=false,
               returnList=false, mdma_doCollectGarbage=false, mdmaVerbose=0, mdmaIndent=0)

`FUN(a1[k], a2[k], ...; MoreArgs...)` for each `k`. Arguments that are
[`MultiData`](@ref) contribute the data of set `k`; all must have the same length.
"""
function mtd_mapply(FUN, args...; MoreArgs=(;), mdma_argIsMultiData=nothing, mdmaExistingResults=nothing,
                    mdmaUpdateIndex=nothing, mdmaSimplify::Bool=false, returnList::Bool=false,
                    mdma_doCollectGarbage::Bool=false, mdmaVerbose::Integer=0, mdmaIndent::Integer=0)
    isempty(args) && throw(ArgumentError("No arguments were specified."))
    allequal(length.(args)) || throw(ArgumentError(
        "All arguments to vectorize over must have the same length, not $(join(length.(args), ", ")). " *
        "Put scalar arguments into 'MoreArgs'."))
    isMD = something(mdma_argIsMultiData, map(a -> a isa MultiData, args))
    n = length(args[1])
    nm = args[1] isa MultiData ? args[1].names : ["Set_$k" for k in 1:n]
    function one(k)
        r = FUN((isMD[i] ? a[k].data : a[k] for (i, a) in enumerate(args))...; MoreArgs...)
        mdma_doCollectGarbage && collectGarbage()
        r
    end
    _mtd_collect(one, n, nm, mdmaExistingResults, mdmaUpdateIndex, nothing, mdmaSimplify, returnList,
                 mdmaVerbose, mdmaIndent, "mtd_mapply")
end

"""
    mtd_simplify(multiData)

Stack equally sized results along a new last dimension: scalars give a 1-by-sets matrix,
vectors a length-by-sets matrix, matrices a three-way array. Results of unequal size are
returned unchanged. Set names are not kept; they are `multiData.names`, in order.
"""
function mtd_simplify(multiData::MultiData)
    length(multiData) == 0 && return multiData
    parts = [d isa AbstractArray ? d : [d] for d in data(multiData)]
    allequal(size.(parts)) || return multiData
    cat(parts...; dims=ndims(parts[1]) + 1)
end

# ----------------------------------------------------------------------------
# p-aggregates (parallel across sets, elementwise)
# ----------------------------------------------------------------------------

function _as_matrices(x)
    if x isa MultiData
        return [s.data for s in x.sets]
    elseif x isa AbstractVector && !isempty(x) && x[1] isa AbstractMatrix
        return [Matrix{Float64}(m) for m in x]
    elseif x isa Tuple
        return [Matrix{Float64}(m) for m in x]
    else
        # assume varargs already collected
        return [Matrix{Float64}(m) for m in x]
    end
end

function pmean(xs...; weights=nothing)
    mats = nothing
    if length(xs) == 1 && xs[1] isa MultiData
        mats = data(xs[1])
    else
        mats = _as_matrices(xs)
    end
    nsets = length(mats)
    nsets == 0 && return Matrix{Float64}(undef, 0, 0)
    sz = size(mats[1])
    wts = weights === nothing ? ones(Float64, nsets) : Float64.(weights)
    length(wts) == nsets || throw(ArgumentError("weights length must equal number of sets"))
    out = similar(mats[1], Float64)
    for i in eachindex(out)
        s = 0.0; c = 0.0
        for (k, m) in enumerate(mats)
            v = m[i]
            if isfinite(v) && isfinite(wts[k])
                s += v * wts[k]
                c += wts[k]
            end
        end
        out[i] = c == 0 ? NaN : s / c
    end
    out
end

pmean_fromlist(dataList; weights=nothing) =
    dataList isa MultiData ? pmean(dataList; weights=weights) : pmean(dataList...; weights=weights)
const pmean_fromList = pmean_fromlist

"""
    pminWhich_fromList(dataList) -> (min, which)

Elementwise minimum over equally sized arrays, and the first set attaining it. Missing
values are skipped; entries missing everywhere give `NaN` in both.
"""
function pminWhich_fromList(dataList)
    xs = dataList isa MultiData ? data(dataList) : dataList
    isempty(xs) && throw(ArgumentError("No data given."))
    allequal(size.(xs)) || throw(ArgumentError("all arrays must have the same dimensions."))
    mn, wh = fill(NaN, size(xs[1])), fill(NaN, size(xs[1]))
    for (k, x) in enumerate(xs), i in eachindex(x)
        if !isnan(x[i]) && (isnan(mn[i]) || mn[i] > x[i])
            mn[i] = x[i]
            wh[i] = k
        end
    end
    (min=mn, which=wh)
end

function pquantile(prob, xs...; )
    mats = nothing
    if length(xs) == 1 && xs[1] isa MultiData
        mats = data(xs[1])
    else
        mats = _as_matrices(xs)
    end
    nsets = length(mats)
    nsets == 0 && return Matrix{Float64}(undef, 0, 0)
    sz = size(mats[1])
    out = similar(mats[1], Float64)
    for i in eachindex(out)
        vals = [m[i] for m in mats if isfinite(m[i])]
        out[i] = isempty(vals) ? NaN : WGCNA.quantile_type7(vals, Float64(prob))
    end
    out
end

pquantile_fromlist(dataList, prob) =
    dataList isa MultiData ? pquantile(prob, dataList) : pquantile(prob, dataList...)
const pquantile_fromList = pquantile_fromlist

pmedian(args...; ) = pquantile(0.5, args...)

# minWhichMin on a matrix
function minWhichMin(x::AbstractMatrix{<:Real}; byRow::Bool=false, dims::Int=1)
    M = Matrix{Float64}(x)
    nrows, ncols = size(M)
    if dims == 1
        nouter = byRow ? nrows : ncols
        ninner = byRow ? ncols : nrows
        outerStride = byRow ? 1 : nrows
        innerStride = byRow ? nrows : 1
        minv = Vector{Float64}(undef, nouter)
        whichv = Vector{Float64}(undef, nouter)
        for i in 0:(nouter-1)
            ind = i * outerStride + 1
            curmin = NaN
            curwhich = NaN
            for j in 0:(ninner-1)
                v = M[ind]
                if isnan(curmin) || (!isnan(v) && v < curmin)
                    curmin = v
                    curwhich = j + 1
                end
                ind += innerStride
            end
            minv[i+1] = curmin
            whichv[i+1] = curwhich
        end
        if byRow && ncols > 1
            # reshape min/which to first dims? keep as vector for simplicity
        end
        return (min=minv, which=whichv)
    else
        throw(ArgumentError("dims must be 1"))
    end
end
