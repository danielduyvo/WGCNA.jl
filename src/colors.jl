# Color scales (R/Functions.R) and numbers2colors.

_power_seq(a, b, n, gamma) = _seq(a, b, n) .^ (1 / gamma)
_rgbs(r, g, b) = _rgb.(r, g, b)

"""
    greenBlackRed(n, gamma=1) -> Vector{String}

Colors from green through black to red. As in R, an even `n` gives `n + 1` colors.
"""
function greenBlackRed(n::Integer, gamma::Real=1)
    h = n ÷ 2
    _rgbs([zeros(h + 1); _power_seq(0, 1, h, gamma)], [_power_seq(1, 0, h, gamma); zeros(h + 1)], zeros(2h + 1))
end

"""
    greenWhiteRed(n, gamma=1; warn=true) -> Vector{String}

Colors from green through white to red. As in R, an even `n` gives `n + 1` colors. People with green-red
color blindness cannot read this scale, so it warns; [`blueWhiteRed`](@ref) is a better choice.
"""
function greenWhiteRed(n::Integer, gamma::Real=1; warn::Bool=true)
    warn && @warn "greenWhiteRed is not suitable for people with green-red color blindness. Consider blueWhiteRed."
    h = n ÷ 2
    up, down = _power_seq(0, 1, h, gamma), _power_seq(1, 0, h, gamma)
    _rgbs([up; ones(h + 1)], [ones(h + 1); down], [up; 1; down])
end

"""
    redWhiteGreen(n, gamma=1) -> Vector{String}

Colors from red through white to green. As in R, an even `n` gives `n + 1` colors.
"""
function redWhiteGreen(n::Integer, gamma::Real=1)
    h = n ÷ 2
    up, down = _power_seq(0, 1, h, gamma), _power_seq(1, 0, h, gamma)
    _rgbs([ones(h + 1); down], [up; ones(h + 1)], [up; 1; down])
end

"""
    blueWhiteRed(n, gamma=1; endSaturation=1, blueEnd, redEnd, middle=(1, 1, 1)) -> Vector{String}

`n` colors from blue through white to red. `gamma` changes how fast they fade, `endSaturation` (0 to 1) how strong
the ends are; the ends and the middle can also be given as (red, green, blue) between 0 and 1.
"""
function blueWhiteRed(n::Integer, gamma::Real=1; endSaturation::Real=1,
                      blueEnd=(0.05 + (1 - endSaturation) * 0.45, 0.55 + (1 - endSaturation) * 0.25, 1.0),
                      redEnd=(1.0, 0.2 + (1 - endSaturation) * 0.6, 0.6 * (1 - endSaturation)), middle=(1, 1, 1))
    0 <= endSaturation <= 1 || throw(ArgumentError("'endSaturation' must be between 0 and 1."))
    h = n ÷ 2
    up, down = if iseven(n)
        f = h == 1 ? [0.0] : ((0:(h - 1)) ./ (h - 1)) .^ (1 / gamma)
        f, reverse(f)
    else
        h == 0 ? ([1.0], Float64[]) : (((0:h) ./ h) .^ (1 / gamma), reverse(((0:(h - 1)) ./ h) .^ (1 / gamma)))
    end
    channel(c) = [blueEnd[c] .+ (middle[c] - blueEnd[c]) .* up; redEnd[c] .+ (middle[c] - redEnd[c]) .* down]
    _rgbs(channel(1), channel(2), channel(3))
end

"""
    numbers2colors(x; signed=nothing, centered=signed, lim=nothing, commonLim=false, colors=nothing,
                   naColor="grey") -> Matrix{String}

Colors for the numbers in each column of `x`. A `signed` scale (the default if `x` has both signs) runs from
blue through white to red, others from white to red. The scale of a column covers its range, symmetric around 0
if `signed` and `centered`; `commonLim` uses one scale for all columns, and `lim` gives it, as two numbers or a
row for each column. Missing values and constant columns get `naColor`.

Complexity: O(length(x)).
"""
function numbers2colors(x::AbstractVecOrMat; signed::Union{Nothing,Bool}=nothing, centered::Union{Nothing,Bool}=signed, lim=nothing,
                        commonLim::Bool=false, colors=nothing, naColor="grey")
    nonmissingtype(eltype(x)) <: Real || throw(ArgumentError("'x' must be numeric."))
    X = Float64[_ismiss(v) ? NaN : v for v in (x isa AbstractVector ? reshape(x, :, 1) : x)]
    nc = size(X, 2)
    signed = something(signed, any(<(0), X) && any(>(0), X))::Bool
    centered = something(centered, signed)
    colors = something(colors, signed ? blueWhiteRed(100) : blueWhiteRed(100)[51:100])
    L = _color_limits(X, lim, signed && centered, commonLim)
    all(isfinite, L) || throw(ArgumentError("'lim' must be finite."))
    any(L[j, 1] == L[j, 2] for j in 1:nc) && @warn "(some columns in) 'x' are constant. Their color will be the color of NA."
    out = fill(string(naColor), size(X))
    low, high = _fill_colors!(out, X, L, String[string(c) for c in colors])
    low && @warn "Some values of 'x' are below given minimum and will be truncated to the minimum."
    high && @warn "Some values of 'x' are above given maximum and will be truncated to the maximum."
    out
end

# Whether some values are below or above the limits.
function _fill_colors!(out, X::Matrix{Float64}, L::Matrix{Float64}, colors::Vector{String})
    n, low, high = length(colors), false, false
    for j in axes(X, 2)
        lo, hi = L[j, 1], L[j, 2]
        for i in axes(X, 1)
            v = X[i, j]
            isnan(v) && continue
            low |= v < lo
            high |= v > hi
            lo == hi && continue
            f = (clamp(v, min(lo, hi), max(lo, hi)) - lo) / (hi - lo)
            out[i, j] = colors[f == 1 ? n : trunc(Int, f * n) + 1]
        end
    end
    low, high
end

# The scale of each column, one row each.
function _color_limits(X, lim, symmetric::Bool, common::Bool)
    nc = size(X, 2)
    if lim === nothing
        L = Matrix{Float64}(undef, nc, 2)
        for j in 1:nc
            v = _nn(view(X, :, j))
            isempty(v) && throw(ArgumentError("column $j of 'x' has no values; give 'lim'."))
            lo, hi = extrema(v)
            L[j, :] .= symmetric ? (-max(abs(lo), abs(hi)), max(abs(lo), abs(hi))) : (lo, hi)
        end
        common && (L = repeat([minimum(L[:, 1]) maximum(L[:, 2])], nc))
    elseif lim isa AbstractMatrix
        size(lim, 2) == 2 || throw(ArgumentError("'lim' must be a vector of length 2 or a matrix with 2 columns."))
        size(lim, 1) == nc || throw(ArgumentError("Incompatible numbers of columns in 'x' and rows in 'lim'."))
        L = Float64.(lim)
    else
        length(lim) == 2 || throw(ArgumentError("'lim' must be a vector of length 2 or a matrix with 2 columns."))
        L = repeat(Float64[lim[1] lim[2]], nc)
    end
    L
end
