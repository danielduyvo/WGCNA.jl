# Categorical variables: detecting, coding as factors, and turning into indicators
# (R/Functions.R). Tables are `NamedTuple`s of columns, or matrices with `colNames`.

"""
    Factor(x; levels)

A categorical vector like R's `factor`: it reads as strings (or `missing`), and `levels` fixes the order of the
categories, sorted by default. `codes` has the position in `levels`, 0 for missing.
"""
struct Factor <: AbstractVector{Union{Missing,String}}
    codes::Vector{Int}
    levels::Vector{String}
end
function Factor(x::AbstractVector; levels=_levels(x))
    lev = _r_string.(collect(levels))
    position = Dict(l => i for (i, l) in enumerate(lev))
    Factor([_ismiss(v) ? 0 : get(position, _r_string(v), 0) for v in x], lev)
end
Base.size(f::Factor) = size(f.codes)
Base.getindex(f::Factor, i::Int) = f.codes[i] == 0 ? missing : f.levels[f.codes[i]]

_levels(x) = unique(_r_string.(sort(unique(v for v in x if !_ismiss(v)))))
_levels(x::Factor) = x.levels
# Everything that R does not call numeric, which includes logical values.
_is_text(x) = !(nonmissingtype(eltype(x)) <: Real) || nonmissingtype(eltype(x)) <: Bool

# Column names and columns of a table. Columns of a matrix of mixed type get their own types.
_table_columns(data::NamedTuple, colNames) = (string.(collect(keys(data))), collect(Any, values(data)))
function _table_columns(data::AbstractVecOrMat, colNames)
    M = data isa AbstractVector ? reshape(data, :, 1) : data
    narrow(c) = isconcretetype(eltype(M)) ? collect(c) : identity.(collect(c))
    names = colNames === nothing ? ["V$j" for j in axes(M, 2)] : string.(collect(colNames))
    length(names) == size(M, 2) || throw(ArgumentError("need one column name per column."))
    names, Any[narrow(c) for c in eachcol(M)]
end
_as_table(names, cols) = (; (Symbol(n) => c for (n, c) in zip(names, cols))...)

# as.numeric for text; NaN if it is not a number. R also reads "1e" as 1.
function _r_as_numeric(s::AbstractString)
    v = tryparse(Float64, strip(s))
    v === nothing && occursin(r"^\s*[+-]?(\d+\.?\d*|\.\d+)[eE][+-]?\s*$", s) && (v = tryparse(Float64, replace(strip(s), r"[eE][+-]?$" => "")))
    something(v, NaN)
end

"""
    convertNumericColumnsToNumeric(data; naStrings=("NA", "NULL", "NO DATA"), unFactor=true, colNames=nothing) -> NamedTuple

Turn columns of text that hold only numbers, `naStrings`, "NA", "NaN" or `missing` into `Float64`, and `Bool` into 0 and 1. Other columns are kept. A
[`Factor`](@ref) is treated as text if `unFactor`, and otherwise kept. R ignores `naStrings` other than the default.
"""
function convertNumericColumnsToNumeric(data; naStrings=("NA", "NULL", "NO DATA"), unFactor::Bool=true, colNames=nothing)
    names, cols = _table_columns(data, colNames)
    na = union(Set(("NA", "NaN")), string.(naStrings isa AbstractString ? (naStrings,) : naStrings))
    _as_table(names, map(cols) do c
        c isa Factor && !unFactor && return c
        _is_text(c) || return c
        nonmissingtype(eltype(c)) <: Bool && return _numbers(c)
        blank(v) = _ismiss(v) || string(v) in na
        x = [blank(v) ? NaN : _r_as_numeric(string(v)) for v in c]
        all(i -> blank(c[i]) || !isnan(x[i]), eachindex(x)) ? x : c isa Factor ? collect(c) : c
    end)
end

"""
    factorizeNonNumericColumns(data; colNames=nothing) -> NamedTuple

Turn columns that are not numeric, which includes `Bool`, into [`Factor`](@ref)s.
"""
function factorizeNonNumericColumns(data; colNames=nothing)
    names, cols = _table_columns(data, colNames)
    _as_table(names, [_is_text(c) && !(c isa Factor) ? Factor(c) : c for c in cols])
end

const _R_RESERVED = Set(["if", "else", "repeat", "while", "function", "for", "next", "break", "in", "TRUE", "FALSE", "NULL", "Inf", "NaN",
                         "NA", "NA_integer_", "NA_real_", "NA_character_", "NA_complex_"])
# R's make.names
function _make_names(s::AbstractString)
    occursin(r"^(\p{L}|\.(?!\d))", s) || (s = "X" * s)
    s = replace(s, r"[^\p{L}\p{N}._]" => ".")
    s in _R_RESERVED ? s * "." : s
end

"""
    binarizeCategoricalVariable(x; levelOrder=nothing, ignore=nothing, minCount=3, val1=0, val2=1, includePairwise=true,
        includeLevelVsAll=false, dropFirstLevelVsAll=false, dropUninformative=true, namePrefix="", levelSep=nothing, nameForAll="all",
        levelSep_pairwise=".vs.", levelSep_vsAll=".vs.", checkNames=false, includeLevelInformation=true)
        -> (data, names, includedLevels) or nothing

Indicator variables for the levels of `x` that occur at least `minCount` times and are not in `ignore`. `includePairwise` gives one for each pair
of levels: `val1` for the first, `val2` for the second, `NaN` for all others. `includeLevelVsAll` gives one per level: `val2` for that level, `val1`
for all others; `dropFirstLevelVsAll` (`true`, `false`, `"all"`, `"none"`, or `"binary"`, which means only if there are two levels) leaves out the
first. Levels are sorted, as in the C locale, unless `levelOrder` puts some first.

If there is nothing to return the result is `nothing`, or with `dropUninformative=false` a constant column. `includedLevels` has the two levels behind
each column. `checkNames` has no effect, as in R.
"""
function binarizeCategoricalVariable(x::AbstractVector; levelOrder=nothing, ignore=nothing, minCount::Real=3, val1::Real=0, val2::Real=1,
        includePairwise::Bool=true, includeLevelVsAll::Bool=false, dropFirstLevelVsAll=false, dropUninformative::Bool=true,
        namePrefix::AbstractString="", levelSep=nothing, nameForAll::AbstractString="all",
        levelSep_pairwise::AbstractString=something(levelSep, ".vs."),
        levelSep_vsAll::AbstractString=something(levelSep, nameForAll == "" ? "" : ".vs."), checkNames::Bool=false,
        includeLevelInformation::Bool=true)
    strings(v) = v === nothing ? String[] : _r_string.(v isa AbstractVector ? v : [v])
    s = [_ismiss(v) ? missing : _r_string(v) for v in x]
    drop = strings(ignore)
    levels = [l for l in _levels(x) if count(isequal(l), s) >= minCount && !(l in drop)]
    first_ = [l for l in unique(strings(levelOrder)) if l in levels]
    levels = vcat(first_, setdiff(levels, first_))
    n = length(levels)
    if !(dropFirstLevelVsAll isa Bool)
        w = [o for o in ("none", "binary", "all") if startswith(o, dropFirstLevelVsAll)]
        length(w) == 1 || throw(ArgumentError("If 'dropFirstLevelVsAll' is not logical, it must be one of 'none', 'binary', 'all'."))
        dropFirstLevelVsAll = w[1] == "all" || w[1] == "binary" && n == 2
    end
    cols, names, pairs_ = Vector{Float64}[], String[], Tuple{String,String}[]
    includePairwise && for i in 1:n, j in (i + 1):n
        push!(cols, [isequal(v, levels[i]) ? val1 : isequal(v, levels[j]) ? val2 : NaN for v in s])
        push!(names, string(namePrefix, levels[j], levelSep_pairwise, levels[i]))
        push!(pairs_, (levels[i], levels[j]))
    end
    includeLevelVsAll && for l in levels[(1 + dropFirstLevelVsAll):end]
        push!(cols, [ismissing(v) ? NaN : v == l ? val2 : val1 for v in s])
        push!(names, string(namePrefix, l, levelSep_vsAll, nameForAll))
        push!(pairs_, (nameForAll, l))
    end
    if isempty(cols)
        dropUninformative && return nothing
        return (data=fill(Float64(val2), length(x), 1), names=[n == 0 ? "NA" : levels[1]], includedLevels=nothing)
    end
    (data=reduce(hcat, cols), names=names, includedLevels=includeLevelInformation ? [p[k] for k in 1:2, p in pairs_] : nothing)
end

"""
    binarizeCategoricalColumns(data; convertColumns=nothing, considerColumns=nothing, maxOrdinalLevels=3, levelOrder=nothing, minCount=3,
        val1=0, val2=1, includePairwise=false, includeLevelVsAll=true, dropFirstLevelVsAll=true, dropUninformative=true, includePrefix=true,
        prefixSep=".", nameForAll="all", levelSep=nothing, levelSep_pairwise, levelSep_vsAll, checkNames=false,
        includeLevelInformation=false, colNames=nothing) -> (names, columns, includedLevels)

Replace the categorical columns of a table by indicators from [`binarizeCategoricalVariable`](@ref), and keep the others. `data` is a `NamedTuple` of
columns, or a matrix with `colNames`; the result has vectors of names and of columns.

Columns are converted if they are not numeric or have at most `maxOrdinalLevels` distinct values, counting missing as one, or as chosen by
`convertColumns`; `considerColumns` restricts the choice. Both take names, positions, or one `Bool` per column. Constant columns are dropped, or replaced by 1 if
`dropUninformative=false`. `levelOrder` has an entry per column, `nothing` for sorted levels. Repeated names get a
number, and `checkNames` makes them valid in R.
"""
function binarizeCategoricalColumns(data; convertColumns=nothing, considerColumns=nothing, maxOrdinalLevels::Real=3, levelOrder=nothing,
        minCount::Real=3, val1::Real=0, val2::Real=1, includePairwise::Bool=false, includeLevelVsAll::Bool=true, dropFirstLevelVsAll=true,
        dropUninformative::Bool=true, includePrefix::Bool=true, prefixSep::AbstractString=".", nameForAll::AbstractString="all",
        levelSep=nothing, levelSep_pairwise::AbstractString=something(levelSep, ".vs."),
        levelSep_vsAll::AbstractString=something(levelSep, nameForAll == "" ? "" : ".vs."), checkNames::Bool=false,
        includeLevelInformation::Bool=false, colNames=nothing)
    names, cols = _table_columns(data, colNames)
    function chosen(which, what)
        which isa AbstractVector{Bool} && length(which) == length(cols) && return collect(which)
        at = map(which isa AbstractVector ? which : [which]) do w
            i = w isa Union{AbstractString,Symbol} ? findfirst(==(string(w)), names) : w
            i isa Integer && !(i isa Bool) && i in eachindex(cols) || throw(ArgumentError("All entries in '$what' must correspond to columns or column names in 'data'."))
            i
        end
        [i in at for i in eachindex(cols)]
    end
    # Missing and NaN are one value here.
    distinct(c) = length(unique(_ismiss(v) ? missing : v isa AbstractFloat ? v + 0.0 : v for v in c))
    convert_ = convertColumns === nothing ? [_is_text(c) || distinct(c) <= maxOrdinalLevels for c in cols] : chosen(convertColumns, "convertColumns")
    considerColumns === nothing || (convert_ .&= chosen(considerColumns, "considerColumns"))
    outNames, out, info = String[], Any[], Matrix{String}[]
    for (i, c) in enumerate(cols)
        if !convert_[i]
            push!(outNames, names[i])
            push!(out, c)
        elseif distinct(v for v in c if !_ismiss(v)) <= 1
            dropUninformative && continue
            push!(outNames, string(names[i], ".", _ismiss(c[1]) ? "NA" : _r_string(c[1])))
            push!(out, ones(length(c)))
        else
            b = binarizeCategoricalVariable(c; minCount, val1, val2, namePrefix=includePrefix ? names[i] * prefixSep : "", levelSep_pairwise,
                levelSep_vsAll, nameForAll, includePairwise, includeLevelVsAll, dropFirstLevelVsAll, dropUninformative,
                levelOrder=levelOrder === nothing ? nothing : levelOrder[i], includeLevelInformation)
            b === nothing && continue
            append!(outNames, b.names)
            append!(out, collect.(eachcol(b.data)))
            b.includedLevels === nothing || push!(info, b.includedLevels)
        end
    end
    outNames = _make_unique(outNames)
    checkNames && (outNames = _make_unique(_make_names.(outNames)))
    (names=outNames, columns=out, includedLevels=isempty(info) ? nothing : reduce(hcat, info))
end

"""
    binarizeCategoricalColumns_forRegression(data; maxOrdinalLevels=3, convertColumns=nothing, considerColumns=nothing, levelOrder=nothing,
        val1=0, val2=1, includePrefix=true, prefixSep=".", checkNames=true, colNames=nothing)

[`binarizeCategoricalColumns`](@ref) for regression: an indicator for every level but the first, which is the baseline.
"""
binarizeCategoricalColumns_forRegression(data; checkNames::Bool=true, kwargs...) =
    _binarize_preset(data, kwargs; checkNames, includePairwise=false, includeLevelVsAll=true, dropFirstLevelVsAll=true)

"""
    binarizeCategoricalColumns_forPlots(data; maxOrdinalLevels=3, convertColumns=nothing, considerColumns=nothing, levelOrder=nothing,
        val1=0, val2=1, includePrefix=true, prefixSep=".", checkNames=true, colNames=nothing)

[`binarizeCategoricalColumns`](@ref) for plots: an indicator for every level, named after it.
"""
binarizeCategoricalColumns_forPlots(data; checkNames::Bool=true, kwargs...) =
    _binarize_preset(data, kwargs; checkNames, includePairwise=false, includeLevelVsAll=true, dropFirstLevelVsAll=false, nameForAll="")

"""
    binarizeCategoricalColumns_pairwise(data; maxOrdinalLevels=3, convertColumns=nothing, considerColumns=nothing, levelOrder=nothing,
        val1=0, val2=1, includePrefix=true, prefixSep=".", levelSep=".vs.", checkNames=false, colNames=nothing)

[`binarizeCategoricalColumns`](@ref) with an indicator for every pair of levels.
"""
binarizeCategoricalColumns_pairwise(data; checkNames::Bool=false, levelSep=".vs.", kwargs...) =
    _binarize_preset(data, kwargs; checkNames, levelSep, includePairwise=true, includeLevelVsAll=false, dropFirstLevelVsAll=false)

const _PRESET_OPTIONS = (:maxOrdinalLevels, :convertColumns, :considerColumns, :levelOrder, :val1, :val2, :includePrefix, :prefixSep, :colNames)
function _binarize_preset(data, given; preset...)
    for k in keys(given)
        k in _PRESET_OPTIONS || throw(ArgumentError("unsupported keyword argument \"$k\"."))
    end
    binarizeCategoricalColumns(data; given..., preset..., minCount=1)
end
