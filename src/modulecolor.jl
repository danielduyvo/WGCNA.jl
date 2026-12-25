# Module labels, colors, and the standard WGCNA palette.
#
# Ports of the label layer from WGCNA_R/R/Functions.R:
#   moduleColor.getMEprefix  (:19)
#   standardColors           (:714)
#   normalizeLabels          (:735)
#   labels2colors            (:765)
#   moduleNumber             (:831)
#   cutreeStatic             (Functions.R, "cutreeStatic")
#   cutreeStaticColor        (:2435)
#
# Numerical-equivalence contract
# ------------------------------
# These functions are discrete: outputs are integers or color names, so the
# contract is exact equality, not a tolerance. Ties in `normalizeLabels` follow
# R's `rank(..., ties.method = "first")`, i.e. larger groups take smaller numbers
# and equal-sized groups are ordered by ascending original label. Getting that
# tie rule wrong silently renumbers whole modules, so it is exercised directly
# in the oracle cases.

"""
    moduleColor_getMEprefix() -> String

Prefix used for module eigengene names. Mirrors WGCNA's `.moduleColorOptions\$MEprefix`
counterpart in R, which is the constant `"ME"` (there is no Julia-side option store
to consult).
"""
moduleColor_getMEprefix() = "ME"

"""
    standardColors(n = nothing) -> Vector{String}

The WGCNA standard color sequence: 435 names whose first entries are the familiar
module colors (`turquoise`, `blue`, `brown`, ...) followed by a fixed permutation
of R's color names.

`n === nothing` returns the whole vector; `1 <= n <= 435` returns its first `n`
entries; anything else is an error, matching R's
`stop("Invalid number of standard colors requested.")`.

The sequence is frozen in `stdcolors.jl` because it depends on R's build-time
color list rather than on user data. O(n) time and space for the copy.
"""
function standardColors(n = nothing)
    n === nothing && return copy(GLOBAL_STANDARD_COLORS)
    if n isa Integer && 1 <= n <= length(GLOBAL_STANDARD_COLORS)
        return GLOBAL_STANDARD_COLORS[1:n]
    end
    throw(ArgumentError("Invalid number of standard colors requested."))
end

"""
    normalizeLabels(labels; keepZero = true) -> Vector{Int}

Renumber integer labels so the largest group becomes `1`, the next largest `2`,
and so on — WGCNA's `normalizeLabels`.

With `keepZero = true` (the default) entries equal to `0` stay `0` and do not
participate in the ranking; with `keepZero = false` every entry participates and
`0` is treated as an ordinary label.

Tie rule: R uses `rank(-counts, ties.method = "first")`, so equally sized groups
are ranked in ascending label order. Preserving that is what keeps module
numbering stable across a port.

O(n log n) time (sort of the distinct labels), O(n) space.
"""
function normalizeLabels(labels::AbstractVector{<:Integer}; keepZero::Bool = true)
    n = length(labels)
    out = zeros(Int, n)
    idx = keepZero ? findall(!=(0), labels) : collect(1:n)
    isempty(idx) && return out

    vals = labels[idx]
    levels = sort!(unique(vals))
    counts = [count(==(l), vals) for l in levels]

    # rank by descending count, ties broken by ascending level position
    ord = sortperm(1:length(levels); by = i -> (-counts[i], i))
    rankof = Vector{Int}(undef, length(levels))
    for (r, i) in enumerate(ord)
        rankof[i] = r
    end

    levidx = Dict(l => i for (i, l) in enumerate(levels))
    @inbounds for (pos, j) in enumerate(idx)
        out[j] = rankof[levidx[vals[pos]]]
    end
    out
end

# Build the (possibly repeated) color sequence R constructs when there are more
# labels than base colors: colorSeq, then colorSeq.1 .. colorSeq.nRepeats.
#
# R's loop is `for (rep in 1:nRepeats)`, so it appends nRepeats suffix blocks.
# Only entries up to max(labels) are ever read, and max(labels) <= 435*nRepeats
# by construction, so the final block is never indexed -- appending one fewer
# block would give identical output. We mirror R's construction anyway so the
# two implementations stay easy to compare line by line.
function _extended_color_seq(colorSeq::AbstractVector{<:AbstractString}, nRepeats::Int)
    nRepeats == 1 && return colorSeq
    ext = copy(colorSeq)
    for rep in 1:nRepeats
        append!(ext, (c * "." * string(rep) for c in colorSeq))
    end
    ext
end

"""
    labels2colors(labels; zeroIsGrey = true, colorSeq = nothing,
                  naColor = "grey", commonColorCode = true) -> Array{String}

Convert numeric module labels (or arbitrary labels) to WGCNA color names.

For numeric `labels`, label `0` maps to `"grey"` and positive labels index into
`colorSeq` (default `standardColors()`). If there are more labels than colors,
the sequence repeats with `.1`, `.2`, ... suffixes exactly as R does. Missing
entries become `naColor`.

For non-numeric labels each distinct value is converted to a factor code first;
with `commonColorCode = true` (R's default) all elements share one factor, so a
value maps to the same color everywhere.

Dimensions of `labels` are preserved, so a matrix of labels yields a matrix of
colors. O(length(labels)) time and space.
"""
function labels2colors(labels::AbstractArray;
                       zeroIsGrey::Bool = true,
                       colorSeq = nothing,
                       naColor::AbstractString = "grey",
                       commonColorCode::Bool = true)
    cs = colorSeq === nothing ? standardColors() : collect(String, colorSeq)
    nLabels = _label_codes(labels, cs, commonColorCode)

    nmax = 0
    for v in nLabels
        !isnan(v) && (nmax = max(nmax, trunc(Int, v)))
    end

    nRepeats = nmax > length(cs) ? div(nmax - 1, length(cs)) + 1 : 1
    extColorSeq = _extended_color_seq(cs, nRepeats)

    any(<(0), nLabels) && throw(ArgumentError("labels must not be negative."))
    colors = fill(String("grey"), size(labels))
    @inbounds for i in eachindex(nLabels)
        v = nLabels[i]
        if isnan(v)
            colors[i] = naColor
        elseif v != 0
            k = trunc(Int, v)
            colors[i] = k <= length(extColorSeq) ? extColorSeq[k] : naColor
        end
        # v == 0 keeps the initial "grey"
    end
    colors
end

# Numeric labels pass through; other labels are factor-coded the way R does.
function _label_codes(labels::AbstractArray{<:Real}, cs, commonColorCode::Bool)
    eltype(labels) === Bool && return _label_codes(string.(labels), cs, commonColorCode)
    codes = Array{Float64}(undef, size(labels))
    @inbounds for i in eachindex(labels)
        x = labels[i]
        codes[i] = isnan(x) ? NaN : Float64(x)
    end
    codes
end

function _label_codes(labels::AbstractArray, cs, commonColorCode::Bool)
    _numeric_labels(labels) && return _label_codes(Float64.(coalesce.(labels, NaN)), cs, commonColorCode)
    codes = Array{Float64}(undef, size(labels))
    if commonColorCode
        vals = vec(collect(labels))
        levels = sort!(unique(l -> string(l), vals))
        levidx = Dict(string(l) => i for (i, l) in enumerate(levels))
        @inbounds for (k, i) in enumerate(eachindex(labels))
            x = vals[k]
            codes[i] = x === missing ? NaN : Float64(levidx[string(x)])
        end
    else
        # Per-column independent factor codes, matching R's non-common branch.
        for j in axes(labels, 2)
            vals = collect(view(labels, :, j))
            levels = sort!(unique(l -> string(l), vals))
            levidx = Dict(string(l) => i for (i, l) in enumerate(levels))
            @inbounds for i in axes(labels, 1)
                x = vals[i]
                codes[i, j] = x === missing ? NaN : Float64(levidx[string(x)])
            end
        end
    end
    codes
end

"""
    moduleNumber(dendro, cutHeight = 0.9, minSize = 50) -> Vector{Int}

Cut a dendrogram at `cutHeight` and zero out any cluster smaller than `minSize`.
`0` means unassigned.

Matches WGCNA's `moduleNumber`: `cutree(dendro, h = cutHeight)`, then clusters
whose size is below `minSize` are relabelled `0`. The surviving numbers are
*neither sorted nor sequential* — only the grouping and the `0`-for-grey
convention are guaranteed. O(n log n) from the cut.
"""
function moduleNumber(dendro::HclustResult; cutHeight::Real = 0.9, minSize::Integer = 50)
    branches = cutree(dendro; h = cutHeight)
    sizes = Dict{Int, Int}()
    for b in branches
        sizes[b] = get(sizes, b, 0) + 1
    end
    @inbounds for i in eachindex(branches)
        sizes[branches[i]] < minSize && (branches[i] = 0)
    end
    branches
end

"""
    cutreeStatic(dendro, cutHeight = 0.9, minSize = 50) -> Vector{Int}

Cut a dendrogram into static modules and renumber them largest-first. Equivalent
to `normalizeLabels(moduleNumber(...))`. O(n log n).
"""
cutreeStatic(dendro::HclustResult; cutHeight::Real = 0.9, minSize::Integer = 50) =
    normalizeLabels(moduleNumber(dendro; cutHeight = cutHeight, minSize = minSize))

"""
    cutreeStaticColor(dendro, cutHeight = 0.9, minSize = 50) -> Vector{String}

As [`cutreeStatic`](@ref), returned as WGCNA color names. O(n log n).
"""
cutreeStaticColor(dendro::HclustResult; cutHeight::Real = 0.9, minSize::Integer = 50) =
    labels2colors(cutreeStatic(dendro; cutHeight = cutHeight, minSize = minSize))
