"""
    DataSet

One set in a [`MultiData`](@ref): a data matrix plus a small attribute bag.
"""
struct DataSet
    data::Matrix{Float64}
    attrs::Dict{Symbol,Any}
end

DataSet(data::AbstractMatrix{<:Real}) = DataSet(Matrix{Float64}(data), Dict{Symbol,Any}())

"""
    MultiData

Julia representation of R's `multiData` S3 class: a named collection of
consistently-shaped data sets. Each set is a [`DataSet`](@ref).
"""
struct MultiData
    sets::Vector{DataSet}
    names::Vector{String}
end

function MultiData(mats::AbstractVector{<:AbstractMatrix{<:Real}};
                  names::Union{Nothing,AbstractVector{<:AbstractString}}=nothing)
    sets = [DataSet(m) for m in mats]
    if names === nothing
        names = ["Set_$i" for i in 1:length(mats)]
    else
        names = String.(names)
    end
    MultiData(sets, names)
end

MultiData(mats::AbstractMatrix{<:Real}...) = MultiData(collect(mats))

function MultiData(; kwargs...)
    # R: multiData(...) takes matrices as ...; names from argument names are
    # not recoverable in Julia, so accept (name=matrix) pairs.
    names = String.(keys(kwargs))
    mats = [v for v in values(kwargs)]
    MultiData(mats; names=names)
end

# Base interface
Base.length(m::MultiData) = length(m.sets)
Base.getindex(m::MultiData, i::Int) = m.sets[i]
Base.getindex(m::MultiData, i::AbstractVector{Int}) = MultiData([m.sets[j] for j in i], m.names[i])
Base.iterate(m::MultiData) = iterate(m.sets)
Base.iterate(m::MultiData, s) = iterate(m.sets, s)
Base.names(m::MultiData) = m.names

# Accessor helpers
data(m::MultiData, i::Int) = m.sets[i].data
data(m::MultiData) = [s.data for s in m.sets]

function list2multiData(lst::AbstractVector)
    MultiData([m for m in lst])
end

multiData2list(m::MultiData) = [s.data for s in m.sets]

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

pmean_fromlist(dataList; weights=nothing) = pmean(dataList; weights=weights)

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

pquantile_fromlist(dataList, prob) = pquantile(prob, dataList)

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