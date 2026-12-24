# Text and set helpers from R/Functions.R. Patterns are R regular expressions run by
# Julia's PCRE; the two agree except on POSIX corner cases (leftmost-longest alternation).

_r_string(x::Missing) = "NA"
_r_string(x::Bool) = x ? "TRUE" : "FALSE"
_r_string(x::Integer) = string(x)
_r_string(x::Real) = _r_num2str(x)
_r_string(x) = string(x)

"""
    spaste(args...; collapse=nothing)

R's `paste(..., sep="")`: concatenate, recycling shorter vectors and formatting numbers as R
does. All-scalar input gives a `String`, anything else a vector (or, with `collapse`, one
`String`).
"""
function spaste(args...; collapse::Union{Nothing,AbstractString}=nothing)
    vs = [a isa AbstractArray || a isa Tuple ? _r_string.(vec(collect(a))) : [_r_string(a)] for a in args]
    filter!(!isempty, vs)
    n = maximum(length, vs; init=0)
    out = String[join(v[mod1(i, length(v))] for v in vs) for i in 1:n]
    collapse === nothing || return join(out, collapse)
    any(a -> a isa AbstractArray || a isa Tuple, args) ? out : join(out)
end

"Put a comma and a space before a non-empty string; vectors elementwise."
prepComma(s::AbstractString) = isempty(s) ? String(s) : ", " * s
prepComma(s::AbstractArray) = prepComma.(s)

"""
    prependZeros(x; width=<longest>)
    prependZeros_int(x; width=<longest>)

Pad numbers or strings on the left with zeros to a common `width`. `prependZeros_int`
truncates to integers first. As in R, `prependZeros` counts only the integer part of a
fractional number when padding, and puts zeros before a minus sign.
"""
function prependZeros(x::AbstractVector; width::Union{Nothing,Integer}=nothing)
    s = _r_string.(x)
    counted = eltype(x) <: Real ? string.(trunc.(Int, x)) : s
    _prepend_zeros(s, length.(counted), something(width, maximum(length, s; init=0)))
end
prependZeros(x; kwargs...) = prependZeros([x]; kwargs...)[1]
function prependZeros_int(x::AbstractVector{<:Real}; width::Union{Nothing,Integer}=nothing)
    s = string.(trunc.(Int, x))
    _prepend_zeros(s, length.(s), something(width, maximum(length, s; init=0)))
end
prependZeros_int(x::Real; kwargs...) = prependZeros_int([x]; kwargs...)[1]
function _prepend_zeros(s, lengths, width)
    any(>(width), lengths) && throw(ArgumentError("Some entries of 'x' are too long."))
    String["0"^(width - l) * v for (v, l) in zip(s, lengths)]
end

"Union or intersection of all vectors in `setList`, in order of first appearance; `nothing` if empty."
multiUnion(setList) = _multi_set(union, setList)
"See [`multiUnion`](@ref)."
multiIntersect(setList) = _multi_set(intersect, setList)
_multi_set(op, l) = isempty(l) ? nothing : length(l) == 1 ? first(l) : reduce(op, l)

# --- pattern matching --------------------------------------------------------

function _pattern(p::AbstractString, fixed::Bool, ignore_case::Bool)
    fixed && ignore_case && throw(ArgumentError("ignore_case cannot be combined with fixed."))
    fixed ? p : Regex(p, ignore_case ? "i" : "")
end

# R replacement text: \1-\9 are groups, \ before anything else quotes it.
function _replacement(r::AbstractString, fixed::Bool)
    fixed && return r
    io = IOBuffer()
    quoted = false
    for c in r
        if quoted
            c in '1':'9' ? print(io, "\\g<", c, ">") : c == '\\' ? print(io, "\\\\") : print(io, c)
            quoted = false
        elseif c == '\\'
            quoted = true
        else
            print(io, c)
        end
    end
    SubstitutionString(String(take!(io)))
end

function _multi_sub(patterns, replacements, x, count, fixed, ignore_case)
    length(patterns) == length(replacements) ||
        throw(ArgumentError("Lengths of 'patterns' and 'replacements' must be the same."))
    for (p, r) in zip(patterns, replacements)
        re = _pattern(p, fixed, ignore_case)
        # R and PCRE step over empty matches differently when replacing all of them.
        count > 1 && !startswith(p, '^') && p != "\$" && occursin(re, "") &&
            throw(ArgumentError("multiGSub: pattern \"$p\" matches the empty string."))
        sub = _replacement(r, fixed)
        x = x isa AbstractString ? replace(x, re => sub; count=count) :
            [_ismiss(s) ? s : replace(s, re => sub; count=count) for s in x]
    end
    x
end

"""
    multiGSub(patterns, replacements, x; fixed=false, ignore_case=false)
    multiSub(patterns, replacements, x; fixed=false, ignore_case=false)

Apply several substitutions in turn to a string or a vector of strings: every match, or
with `multiSub` only the first. Replacements use R's `\\\\1` for groups.
"""
multiGSub(patterns, replacements, x; fixed::Bool=false, ignore_case::Bool=false) =
    _multi_sub(patterns, replacements, x, typemax(Int), fixed, ignore_case)
"See [`multiGSub`](@ref)."
multiSub(patterns, replacements, x; fixed::Bool=false, ignore_case::Bool=false) =
    _multi_sub(patterns, replacements, x, 1, fixed, ignore_case)

"""
    multiGrepl(patterns, x; fixed=false, ignore_case=false) -> Vector{Bool}

Which entries of `x` match at least one pattern.
"""
function multiGrepl(patterns, x::AbstractVector; fixed::Bool=false, ignore_case::Bool=false)
    res = [_pattern(p, fixed, ignore_case) for p in patterns]
    Bool[!_ismiss(s) && any(r -> occursin(r, s), res) for s in x]
end

"""
    multiGrep(patterns, x; sort=true, value=false, invert=false, fixed=false, ignore_case=false)

Indices (or with `value` the entries) of `x` matching any pattern, or with `invert`
matching none. `sort=false` orders them by the first pattern that matched.
"""
function multiGrep(patterns, x::AbstractVector; sort::Bool=true, value::Bool=false, invert::Bool=false,
                   fixed::Bool=false, ignore_case::Bool=false)
    hits = [findall(multiGrepl([p], x; fixed=fixed, ignore_case=ignore_case) .!= invert) for p in patterns]
    out = isempty(hits) ? Int[] : reduce(invert ? intersect : union, hits)
    sort && (out = Base.sort(out))
    value ? x[out] : out
end

"""
    shortenStrings(strings; maxLength=25, minLength=10, split=" ", fixed=true,
                   ellipsis="...", countEllipsisInLength=false)

Truncate strings longer than `maxLength` at the last `split` between `minLength` and
`maxLength`, or at `maxLength` when there is none, and append `ellipsis`. `split=nothing`
always cuts at `maxLength`. Arrays keep their shape.
"""
function shortenStrings(strings::AbstractArray; maxLength::Integer=25, minLength::Integer=10,
                        split::Union{Nothing,AbstractString}=" ", fixed::Bool=true,
                        ellipsis::AbstractString="...", countEllipsisInLength::Bool=false)
    if countEllipsisInLength
        maxLength -= length(ellipsis)
        minLength -= length(ellipsis)
    end
    re = split === nothing ? nothing : _pattern(split, fixed, false)
    map(strings) do s0
        s = _r_string(s0)
        length(s) <= maxLength && return s
        at = re === nothing ? Int[] : [length(s, 1, first(r)) for r in findall(re, s)]
        # gregexpr reports "no match" as position -1, which a negative minLength lets through.
        re !== nothing && isempty(at) && push!(at, -1)
        filter!(p -> minLength < p <= maxLength, at)
        first(s, max(0, (isempty(at) ? maxLength + 1 : maximum(at)) - 1)) * ellipsis
    end
end
shortenStrings(s::AbstractString; kwargs...) = shortenStrings([s]; kwargs...)[1]

# --- progress indicator ------------------------------------------------------

struct ProgressIndicator
    oldStr::String
    leadStr::String
    trailStr::String
end

"""
    initProgInd(leadStr="..", trailStr=""; quiet=!isinteractive())
    updateProgInd(newFrac, progInd; quiet=!isinteractive())

A percentage rewritten in place on the terminal. Both return the indicator to pass to the
next `updateProgInd`; nothing is drawn when `quiet`.
"""
function initProgInd(leadStr::AbstractString="..", trailStr::AbstractString=""; quiet::Bool=!isinteractive())
    print(" ")
    updateProgInd(0, ProgressIndicator(" ", leadStr, trailStr); quiet=quiet)
end
"See [`initProgInd`](@ref)."
function updateProgInd(newFrac::Real, progInd::ProgressIndicator; quiet::Bool=!isinteractive())
    new = string(progInd.leadStr, trunc(Int, newFrac * 100), "% ", progInd.trailStr)
    if new != progInd.oldStr && !quiet
        print("\b"^length(progInd.oldStr), new)
        flush(stdout)
    end
    ProgressIndicator(new, progInd.leadStr, progInd.trailStr)
end
