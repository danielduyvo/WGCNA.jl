# Plots of trees, heatmaps and statistics (R/Functions.R, labeledHeatmap.R, heatmapWithLegend.R,
# plotDendrogram.R, labelPoints.R, smaFunctions.R and others). Every function takes `canvas`, a
# WGCNAPlot to draw on, and returns it with R's return value in its field `value`.

"""
    plotFigure(p::WGCNAPlot; page=1) -> Makie.Figure

A plot as a Makie figure. Load CairoMakie or GLMakie first.
"""
function plotFigure end

"""
    savePlot(file, p::WGCNAPlot)

Write a plot to a file of the type its name implies (pdf, svg or png). Load CairoMakie first. Several pages go to
files numbered `name-1.pdf`, `name-2.pdf` and so on. Returns the names of the files.
"""
function savePlot end

# The groups of g in the order of its levels: names, and the positions of each.
function _groups(g)
    names = _levels(g)
    index = Dict(l => i for (i, l) in enumerate(names))
    members = [Int[] for _ in names]
    for (i, v) in enumerate(g)
        _ismiss(v) || push!(members[index[_r_string(v)]], i)
    end
    used = findall(!isempty, members)
    names[used], members[used]
end

_sig2(v) = _r_string(_r_signif(Float64(v), 2))

# Kruskal-Wallis test of the values in several groups; missing values are dropped.
function _kruskal_p(groups)
    G = [w for w in (_nn(Float64.(g)) for g in groups) if !isempty(w)]
    length(G) < 2 && return NaN
    x = reduce(vcat, G)
    n, r, at, s = length(x), _rank_average(x), 0, 0.0
    for g in G
        s += sum(r[(at + 1):(at + length(g))])^2 / length(g)
        at += length(g)
    end
    ties = sum(c -> Float64(c)^3 - c, values(_counts(x)))
    h = (12s / (n * (n + 1)) - 3 * (n + 1)) / (1 - ties / (Float64(n)^3 - n))
    isnan(h) ? NaN : gamma_inc((length(G) - 1) / 2, max(h, 0.0) / 2)[2]
end

function _anova_p(groups)
    G = [w for w in (_nn(Float64.(g)) for g in groups) if !isempty(w)]
    n, k = sum(length, G; init=0), length(G)
    (k < 2 || n <= k) && return NaN
    m = sum(sum, G) / n
    between = sum(length(g) * (mean(g) - m)^2 for g in G)
    within = sum(sum(abs2, g .- mean(g)) for g in G)
    f = (between / (k - 1)) / (within / (n - k))
    isnan(f) ? NaN : isinf(f) ? 0.0 : beta_inc((n - k) / 2, (k - 1) / 2, (n - k) / (n - k + (k - 1) * f))[1]
end

# Fisher's exact test of a table with two rows, given its first row and its column totals.
# Tables with equal probability so far and equal rest are counted together.
function _fisher2_p(a::Vector{Int}, totals::Vector{Int}; limit=2_000_000)
    logchoose(n, k) = _lfact(n) - _lfact(k) - _lfact(n - k)
    row = sum(a)
    observed = sum(logchoose(t, k) for (t, k) in zip(totals, a))
    states = Dict((row, 0.0) => (0.0, 1.0))         # (left to place, rounded log) => (log, number of ways)
    rest = sum(totals)
    for t in totals
        rest -= t
        new = Dict{Tuple{Int,Float64},Tuple{Float64,Float64}}()
        for ((left, _), (l, ways)) in states, k in max(0, left - rest):min(t, left)
            v = l + logchoose(t, k)
            key = (left - k, round(v; digits=8))
            old = get(new, key, (v, 0.0))
            new[key] = (old[1], old[2] + ways)
        end
        length(new) > limit && return NaN
        states = new
    end
    total = logchoose(sum(totals), row)
    min(1.0, sum(ways * exp(l - total) for (l, ways) in values(states) if l <= observed + 1e-7; init=0.0))
end
_lfact(n::Int) = logfactorial(n)

# R's jitter().
function _jitter(x, factor, rng)
    lo, hi = _finite_range(x)
    z = hi - lo
    z == 0 && (z = abs(lo))
    z == 0 && (z = 1.0)
    u = unique(sort(round.(x; digits=3 - floor(Int, log10(z)))))
    d = length(u) > 1 ? minimum(diff(u)) : u[1] != 0 ? u[1] / 10 : z / 10
    a = factor / 5 * abs(d)
    x .+ [2a * r_runif(rng) - a for _ in x]
end

# Error bars ---------------------------------------------------------------------------------------

function _error_bars!(p, means, errors; two_side::Bool, horiz::Bool=false, matrix::Bool=means isa AbstractMatrix)
    n = length(means)
    x = matrix ? cumsum([mod1(i, size(means, 1)) == 1 ? 1.0 : 0.0 for i in 1:n]) .+ (0:(n - 1)) .+ 0.5 : 0.7 .+ 1.2 .* (0:(n - 1))
    w = 0.25 * maximum(x) / n
    seg(a, b, c, d) = horiz ? _segments!(p, b, a, d, c) : _segments!(p, a, b, c, d)
    for i in 1:n, s in (two_side ? (1, -1) : (1,))
        e = means[i] + s * errors[i]
        seg(x[i], means[i], x[i], e)
        seg(x[i] - w, e, x[i] + w, e)
    end
    p
end

"""
    addErrorBars(canvas, means, errors; two_side=false)

Add error bars to the bar plot last drawn on `canvas`. A matrix of means belongs to bars side by side.
"""
addErrorBars(canvas::WGCNAPlot, means::AbstractVecOrMat{<:Real}, errors::AbstractVecOrMat{<:Real}; two_side::Bool=false) =
    _error_bars!(canvas, means, errors; two_side)

"""
    addGrid(canvas; linesPerTick=nothing, linesPerTick_horiz=linesPerTick, linesPerTick_vert=linesPerTick,
            horiz=true, vert=false, col="grey30", lty=3)

Add grid lines to the plot last drawn on `canvas`, by default 5 for each interval between ticks, or 2 if there are 6 or more.
"""
function addGrid(canvas::WGCNAPlot; linesPerTick=nothing, linesPerTick_horiz=linesPerTick, linesPerTick_vert=linesPerTick,
                 horiz::Bool=true, vert::Bool=false, col="grey30", lty=3)
    function positions((a, b, n), lo, hi, per)
        step = (b - a) / (something(per, n < 6 ? 5 : 2) * n)
        [a + step * k for k in ceil(Int, (lo - a) / step):floor(Int, (hi - a) / step)]
    end
    u = canvas.usr
    horiz && foreach(y -> _abline!(canvas; h=y, col, lty), positions(canvas.yaxp, u[3], u[4], linesPerTick_horiz))
    vert && foreach(x -> _abline!(canvas; v=x, col, lty), positions(canvas.xaxp, u[1], u[2], linesPerTick_vert))
    canvas
end

"""
    addGuideLines(canvas, dendro; all=false, count=50, positions=nothing, col="grey30", lty=3, hang=0)

Add vertical lines below the leaves of the tree last drawn on `canvas`: at every leaf, at `count` even steps, or at
`positions`. `hang` is the space left below the leaves, as a share of the height of the plot.

Unlike R, `lty` is used, and with fewer leaves than lines each line ends at its own leaf.
"""
function addGuideLines(canvas::WGCNAPlot, dendro::HclustResult; all::Bool=false, count::Real=50, positions=nothing, col="grey30", lty=3,
                       hang::Real=0)
    n = length(dendro.order)
    at = all ? collect(1.0:n) : something(positions, (1:count) .* (n / count))
    height = zeros(n)
    for s in 1:(n - 1), k in 1:2
        dendro.merge[s, k] < 0 && (height[-dendro.merge[s, k]] = dendro.height[s])
    end
    lo, hi = canvas.usr[3], canvas.usr[4]
    leaf(i) = max(height[dendro.order[clamp(i, 1, n)]] - hang * (hi - lo), lo)
    for x in at
        # A whole position may come out a rounding error away from its leaf.
        y = min(leaf(floor(Int, x + 1e-9)), leaf(ceil(Int, x - 1e-9)))
        _lines!(canvas, [x, x], [lo, y]; col, lty)
    end
    canvas
end

"""
    sizeGrWindow(width, height) -> WGCNAPlot
    sizeGrWindow(canvas, width, height) -> WGCNAPlot

A page of the given size in inches; `canvas` itself if it already has that size.
"""
sizeGrWindow(width::Real, height::Real) = WGCNAPlot(width, height)
sizeGrWindow(canvas::WGCNAPlot, width::Real, height::Real) =
    canvas.width ≈ 72width && canvas.height ≈ 72height ? canvas : WGCNAPlot(width, height)

"""
    displayColors(colors=standardColors(); canvas=nothing) -> WGCNAPlot

A bar in each of the given colors.
"""
function displayColors(colors=standardColors(); canvas=nothing)
    p = _canvas(canvas)
    p.value = _barplot!(p, ones(length(colors)); col=colors, border=colors)
    p
end

# Labels -------------------------------------------------------------------------------------------

_effective_nchar(s, m) = length(s) + (m - 1) * count(c -> 'A' <= c <= 'Z', s)

function _r_strsplit(s, split, fixed)
    v = Base.split(s, fixed ? split : Regex(split))
    !isempty(v) && isempty(v[end]) && pop!(v)
    String.(v)
end

"""
    formatLabels(labels; maxCharPerLine=14, minCharPerLine=1, maxWidth=nothing, maxLines=Inf, cex=1, font=1,
                 split=" ", fixed=true, newsplit=split, keepSplitAtEOL=true, capitalMultiplier=1.4,
                 eol="\\n", ellipsis="...", canvas=nothing) -> Vector{String}

Break labels into lines of at most `maxCharPerLine` characters, where a capital counts as `capitalMultiplier`,
or of `maxWidth`: in the units of the plot last drawn on `canvas`, or in inches without one.
A label that needs more than `maxLines` ends in `ellipsis`. An empty label stays; R drops it, which shifts the others.
"""
function formatLabels(labels; maxCharPerLine::Real=14, minCharPerLine::Real=1, maxWidth=nothing, maxLines::Real=Inf, cex::Real=1,
                      font::Integer=1, split=" ", fixed::Bool=true, newsplit=split, keepSplitAtEOL::Bool=true, capitalMultiplier::Real=1.4,
                      eol="\n", ellipsis="...", canvas=nothing)
    minCharPerLine > maxCharPerLine && throw(ArgumentError("'minCharPerLine' cannot be bigger than 'maxCharPerLine'."))
    width(s) = canvas === nothing ? _text_width(s; cex, font) : _strwidth(canvas, s; cex, font)
    # As in R, the default multiplier applies to widths whatever `capitalMultiplier` says.
    chars(s) = _effective_nchar(s, 1.4)
    gap = maxWidth === nothing ? chars(newsplit) : width(newsplit)
    fits(line, word, last) = maxWidth === nothing ?
        chars(line) + gap + chars(word) <= maxCharPerLine - last * (gap + 2) :
        width(line * newsplit * word) <= maxWidth - (last ? gap + width(ellipsis) : 0.0)
    function wrap(text)
        out, line, n = "", "", 1
        isempty(text) && return ""
        for word in _r_strsplit(text, split, fixed)
            if length(line) <= minCharPerLine || fits(line, word, maxLines == n)
                out *= newsplit * word
                line *= newsplit * word
            elseif n < maxLines
                out *= (keepSplitAtEOL ? newsplit : "") * eol * word
                n += 1
                line = word
            else
                out *= newsplit * ellipsis
                break
            end
        end
        String(chop(out; head=min(length(newsplit), length(out)), tail=0))
    end
    [join(wrap.(_r_strsplit(string(l), eol, true)), eol) for l in labels]
end

"""
    labelPoints(canvas, x, y, labels; cex=0.7, offs=0.01, xpd=true, jiggle=0, protectEdges=true, doPlot=true,
                rng=1, col=1, font=1) -> (x, y, label)

Label points of the plot last drawn on `canvas`, each on the side away from its neighbours, and return the positions
of the labels. `offs` is the distance to the point in inches. `jiggle` moves labels at random by that share of
the range; `rng` is a seed or an [`RRNG`](@ref), where R uses its global stream.

Complexity: O(n^2) for `n` points.
"""
function labelPoints(canvas::WGCNAPlot, x::AbstractVector{<:Real}, y::AbstractVector{<:Real}, labels::AbstractVector; cex::Real=0.7,
                     offs::Real=0.01, xpd=true, jiggle::Real=0, protectEdges::Bool=true, doPlot::Bool=true, rng::Union{Integer,RRNG}=1,
                     col=1, font=1)
    n = length(labels)
    length(x) == n && length(y) == n || throw(ArgumentError("'x', 'y' and 'labels' must have the same length."))
    n == 0 && return (x=Float64[], y=Float64[], label=labels)
    r = _as_rrng(rng)
    box, (sx, sy) = canvas.usr, 1 ./ _per_inch(canvas)
    X, Y = Float64.(x) .* sx, Float64.(y) .* sy
    w = [_text_width(l; cex=cex * canvas.cex) for l in labels]
    h = [_text_height(l; cex=cex * canvas.cex) for l in labels]
    inside(t, half, lo, hi) = t - half < lo ? lo + half : t + half > hi ? hi - half : t
    if n == 1
        xt, yt = Float64(x[1]), Float64(y[1])
        if protectEdges
            xt = inside(xt, w[1] / 2 / sx, box[1], box[2])
            yt + (h[1] + offs) / sy > box[4] && (yt -= (h[1] + 2offs) / sy)
        end
        yt += (h[1] / 2 + offs) / sy
        doPlot && _text!(canvas, xt, yt, labels; adj=(0.5, 0.5), cex, xpd, col, font)
        return (x=[xt], y=[yt], label=labels)
    end
    jx, jy = X, Y
    if jiggle > 0
        shake(v) = (d = _finite_range(v); v .+ jiggle * (d[2] - d[1]) .* (r_runif(r, n) .- 0.5))
        jx, jy = shake(X), shake(Y)
    end
    xt, yt = similar(X), similar(Y)
    for k in 1:n
        ax = (w[k] + 2offs)^4
        dx, dy, total = 0.0, 0.01, 0.01             # upward if nothing is near
        for j in 1:n
            u, v = jx[k] - jx[j], jy[k] - jy[j]
            (isnan(u) || isnan(v) || (u == 0 && v == 0)) && continue
            g = exp(-u^4 / ax - v^4 / (h[j] + 2offs)^4)     # R takes the height of the other label
            d = sqrt(u^2 + v^2)
            dx += g * u / d
            dy += g * v / d
            total += g
        end
        dx, dy = dx / total, dy / total
        dx == 0 && dy == 0 && ((dx, dy) = (r_runif(r), r_runif(r)))
        ox, oy = w[k] / 2 + offs, h[k] / 2 + offs
        if abs(dx) / ox > abs(dy) / oy              # the label touches the point with its side
            dx, dy = ox * sign(dx), dy * ox / abs(dx)
        else
            dx, dy = dx * oy / abs(dy), oy * sign(dy)
        end
        xt[k], yt[k] = (X[k] + dx) / sx, (Y[k] + dy) / sy
        protectEdges || continue
        a, b = w[k] / 2 / sx, h[k] / 2 / sy
        xt[k] = inside(xt[k], a, box[1], box[2])
        over = abs(xt[k] - x[k]) < (w[k] / 2 + offs) / sx
        jump = (h[k] + 2offs) / sy
        yt[k] += yt[k] - b < box[3] ? (over ? jump : box[3] - yt[k] + b) : yt[k] + b > box[4] ? -jump : 0.0
    end
    doPlot && _text!(canvas, xt, yt, labels; adj=(0.5, 0.5), cex, xpd, col, font)
    (x=xt, y=yt, label=labels)
end

# Scatter plots ------------------------------------------------------------------------------------

# "main cor=0.5, p=0.01", and the least-squares line, which several plots show.
function _cor_label(x, y, corFnc, corOptions)
    c = _r_signif(Float64(only(_assoc_function(corFnc, corOptions)(_colmat(x), _colmat(y)))), 2)
    n = count(i -> isfinite(x[i]) && isfinite(y[i]), eachindex(x))
    c, n
end
_cor_name(f) = f isa Function ? string(nameof(f)) : string(f)
function _p_label(c, n)
    v = _r_signif(corPvalueStudent(c, n), 2)
    isfinite(v) && v < 1e-200 ? "<1e-200" : "=" * _r_string(v)
end
function _line_fit(x, y)
    ok = isfinite.(x) .& isfinite.(y)
    a, b = x[ok], y[ok]
    mx, my = mean(a), mean(b)
    slope = sum((a .- mx) .* (b .- my)) / sum(abs2, a .- mx)
    my - slope * mx, slope
end
_floats(v) = Float64[_ismiss(a) ? NaN : a isa AbstractString ? something(tryparse(Float64, a), NaN) : a for a in v]

"""
    verboseScatterplot(x, y; sample=nothing, corFnc="cor", corOptions=(;), main="", xlab="x", ylab="y", cex=1,
                       cex_axis=1.5, cex_lab=1.5, cex_main=1.5, abline=false, abline_color=1, abline_lty=1,
                       corLabel=corFnc, displayAsZero=1e-5, col=1, bg=0, pch=1, lmFnc=nothing, plotPriority=nothing,
                       showPValue=true, xlim=nothing, ylim=nothing, rng=1, canvas=nothing) -> WGCNAPlot

A scatter plot with the correlation and its p-value in the title. `sample` limits the points shown, not the
statistics: a number of random points, drawn with `rng`, or the points themselves; `value` holds those used. Points
with a higher `plotPriority` are drawn on top. `corLabel=nothing` leaves the title alone. `lmFnc(x, y)` may return the
(intercept, slope) of another line than that of least squares.
"""
function verboseScatterplot(x::AbstractVector, y::AbstractVector; sample=nothing, corFnc="cor", corOptions=(;), main="", xlab="x",
                            ylab="y", cex=1, cex_axis=1.5, cex_lab=1.5, cex_main=1.5, abline::Bool=false, abline_color=1, abline_lty=1,
                            corLabel=_cor_name(corFnc), displayAsZero::Real=1e-5, col=1, bg=0, pch=1, lmFnc=nothing, plotPriority=nothing,
                            showPValue::Bool=true, rng::Union{Integer,RRNG}=1, canvas=nothing, kwargs...)
    x, y = _floats(x), _floats(y)
    n = length(x)
    length(y) == n || throw(ArgumentError("'x' and 'y' must have the same length."))
    c, m = _cor_label(x, y, corFnc, corOptions)
    isfinite(c) && abs(c) < displayAsZero && (c = 0.0)
    title = corLabel === nothing ? main : string(main, " ", corLabel, "=", _r_string(c), isfinite(c) && showPValue ? ", p" * _p_label(c, m) : "")
    priority = plotPriority === nothing ? ones(n) : plotPriority
    length(priority) == n || throw(ArgumentError("When given, length of 'plotPriority' must equal length of 'x'."))
    sample isa Integer && (sample = r_sample(_as_rrng(rng), n, sample))
    shown = sample === nothing ? collect(1:n) : collect(Int, sample)
    shown = shown[sortperm([Float64(_ismiss(priority[i]) ? Inf : priority[i]) for i in shown]; alg=MergeSort)]
    pick(v) = [_nth(v, i) for i in shown]
    p = _canvas(canvas)
    _plot!(p, x[shown], y[shown]; main=title, xlab, ylab, cex_axis, cex_lab, cex_main, col=pick(col), bg=pick(bg), pch=pick(pch), cex=pick(cex), kwargs...)
    abline && _abline!(p, (lmFnc === nothing ? _line_fit(x, y) : lmFnc(x, y))...; col=abline_color, lty=abline_lty)
    p.value = sample
    p
end

"""
    verboseIplot(x, y; xlim=nothing, ylim=nothing, nBinsX=150, nBinsY=150, ztransf=identity, gamma=1, sample=nothing,
                 corFnc="cor", corOptions=(;), main="", xlab="x", ylab="y", cex_axis=1.5, cex_lab=1.5, cex_main=1.5,
                 abline=false, abline_color=1, abline_lty=1, corLabel=corFnc, showMSE=true, rng=1, canvas=nothing) -> WGCNAPlot

A scatter plot for many points, as a density of `nBinsX` by `nBinsY` cells, with the correlation and the mean squared
error of the regression line in the title. `ztransf` transforms the matrix of counts; `gamma` changes the color scale.
`sample` counts among the points without missing values.
"""
function verboseIplot(x::AbstractVector, y::AbstractVector; xlim=nothing, ylim=nothing, nBinsX::Integer=150, nBinsY::Integer=150,
                      ztransf=identity, gamma::Real=1, sample=nothing, corFnc="cor", corOptions=(;), main="", xlab="x", ylab="y",
                      cex_axis=1.5, cex_lab=1.5, cex_main=1.5, abline::Bool=false, abline_color=1, abline_lty=1,
                      corLabel=_cor_name(corFnc), showMSE::Bool=true, rng::Union{Integer,RRNG}=1, canvas=nothing)
    x, y = _floats(x), _floats(y)
    length(x) == length(y) || throw(ArgumentError("'x' and 'y' must have the same length."))
    ok = findall(i -> !isnan(x[i]) && !isnan(y[i]), eachindex(x))
    u, v = x[ok], y[ok]
    limits(w) = (r = extrema(w); (r[1] - 1e-10 * (r[2] - r[1]), r[2]))
    c, _ = _cor_label(x, y, corFnc, corOptions)
    a, b = _line_fit(x, y)
    title = corLabel === nothing ? main :
            string(main, " ", corLabel, "=", _r_string(c), showMSE ? " MSE = " * _r_string(round(mean(abs2, v .- a .- b .* u); digits=2)) : "")
    grid(lim, n) = [lim[1] + i * (lim[2] - lim[1]) / n for i in 0:n]
    gx, gy = grid(something(xlim, limits(u)), nBinsX), grid(something(ylim, limits(v)), nBinsY)
    sample isa Integer && (sample = r_sample(_as_rrng(rng), length(x), sample))
    if sample !== nothing
        keep = [i for i in sample if i <= length(u)]
        u, v = u[keep], v[keep]
    end
    counts = zeros(nBinsX, nBinsY)
    cell(g, w) = (k = searchsortedfirst(g, w) - 1; k < length(g) ? k : 0)       # (g[k], g[k+1]]
    for i in eachindex(u)
        k, l = cell(gx, u[i]), cell(gy, v[i])
        k > 0 && l > 0 && (counts[k, l] += 1)
    end
    ramp(s, e) = _power_seq(s, e, 10, gamma)
    colors = _rgbs([ramp(1, 0); ramp(0, 0); ramp(0, 1); ramp(1, 1); ramp(1, 0)], [ramp(1, 1); ramp(1, 1); ramp(1, 1); ramp(1, 0); ramp(0, 0)],
                   [ramp(1, 1); ramp(1, 0); zeros(30)])
    p = _canvas(canvas)
    mid(g) = 0.5 .* (g[2:end] .+ g[1:(end - 1)])
    _image!(p, mid(gx), mid(gy), Float64.(ztransf(counts)); col=colors, xextend=true, yextend=true, xlim=(gx[1], gx[end]), ylim=(gy[1], gy[end]),
            xlab, ylab, main=title, cex_axis, cex_lab, cex_main)
    abline && _abline!(p, a, b; col=abline_color, lty=abline_lty)
    p.value = sample
    p
end

"""
    scaleFreePlot(connectivity; nBreaks=10, truncated=false, removeFirst=false, main="", canvas=nothing) -> WGCNAPlot

The log-log plot of a connectivity distribution with its scale-free fit (black) and, if `truncated`, the truncated
exponential one (red). `value` holds `scaleFreeRsquared` (adjusted), `slope` and `TruncatedRsquared`, to two digits.
"""
function scaleFreePlot(connectivity::AbstractVector{<:Real}; nBreaks::Integer=10, truncated::Bool=false, removeFirst::Bool=false, main="",
                       cex_main=1.2, canvas=nothing, kwargs...)
    k = Float64.(connectivity)
    lo, hi = extrema(k)
    breaks = _seq(lo, hi, nBreaks + 1)
    cuts = copy(breaks)
    cuts[1], cuts[end] = lo - (hi - lo) / 1000, hi + (hi - lo) / 1000
    bin = [searchsortedfirst(cuts, v) - 1 for v in k]
    inside = [k[bin .== i] for i in 1:nBreaks]
    middle = (breaks[1:nBreaks] .+ breaks[2:end]) ./ 2
    dk = [isempty(v) || mean(v) == 0 ? middle[i] : mean(v) for (i, v) in enumerate(inside)]
    logk, logp = log10.(dk), log10.(length.(inside) ./ length(k) .+ 1e-9)
    removeFirst && (popfirst!(logk); popfirst!(logp))
    function fit(X)
        B = _lm_coef(X, reshape(logp, :, 1))[:, 1]
        used = findall(!isnan, B)
        f = X[:, used] * B[used]
        n, df = length(logp), length(logp) - length(used)
        r2 = sum(abs2, f .- mean(f)) / (sum(abs2, f .- mean(f)) + sum(abs2, logp .- f))
        f, B, round(1 - (1 - r2) * (n - 1) / df; digits=2)
    end
    one_ = ones(length(logk))
    line, B, r2 = fit([one_ logk])
    slope = round(B[2]; digits=2)
    value = (scaleFreeRsquared=r2, slope=slope)
    title = string(main, truncated ? "  scale free R^2= " : "  scale R^2= ", _r_string(r2), " , slope= ", _r_string(slope))
    if truncated
        curve, _, t = fit([one_ logk 10 .^ logk])
        value = (; value..., TruncatedRsquared=t)
        title *= " , trunc.R^2= " * _r_string(t)
    end
    p = _canvas(canvas)
    _plot!(p, logk, logp; xlab="log10(k)", ylab="log10(p(k))", main=title, cex_main, kwargs...)
    _lines!(p, logk, line)
    truncated && _lines!(p, logk, curve; col=2)
    p.value = value
    p
end

"""
    kMEcomparisonScatterplot(datExpr1, datExpr2, colorh; inA=nothing, inB=nothing, MEsA=nothing, MEsB=nothing,
                             nameA="A", nameB="B", plotAll=false, noGrey=true, maxPlot=1000, pch=19, fileName=nothing,
                             rng=1, canvas=nothing) -> WGCNAPlot

For each module, a page comparing the module memberships (kME) of genes in two data sets, or in the rows `inA` and `inB` of
`datExpr1` if `datExpr2` is `nothing`: of the module's genes, or with `plotAll` of up to `maxPlot` random ones. `value`
holds the memberships. Unlike R, which always writes a file, one is written only if `fileName` is given.
"""
function kMEcomparisonScatterplot(datExpr1::AbstractMatrix{<:Real}, datExpr2::Union{Nothing,AbstractMatrix{<:Real}}, colorh::AbstractVector;
                                  inA=nothing, inB=nothing, MEsA=nothing, MEsB=nothing, nameA="A", nameB="B", plotAll::Bool=false,
                                  noGrey::Bool=true, maxPlot::Integer=1000, pch=19, fileName=nothing, rng::Union{Integer,RRNG}=1,
                                  canvas=nothing, kwargs...)
    if datExpr2 === nothing
        inA === nothing || inB === nothing ? throw(ArgumentError("'inA' and 'inB' are needed without 'datExpr2'.")) : nothing
        A, B = Matrix{Float64}(datExpr1[inA, :]), Matrix{Float64}(datExpr1[inB, :])
    else
        A, B = Matrix{Float64}(datExpr1), Matrix{Float64}(datExpr2)
    end
    size(A, 2) == size(B, 2) == length(colorh) || throw(ArgumentError("Both sets of input data and color vector must all have same length."))
    colors = _r_string.(colorh)
    eigengenes(ME, X) = ME === nothing ? moduleEigengenes(X, colors; excludeGrey=noGrey) : ME
    (EA, names), (EB, _) = _me_table(eigengenes(MEsA, A)), _me_table(eigengenes(MEsB, B))
    kA, kB = _cor(A, Matrix{Float64}(EA)), _cor(B, Matrix{Float64}(EB))
    modules = [_strip2(s) for s in names]
    p = _canvas(canvas)
    genes = plotAll ? r_sample(_as_rrng(rng), length(colors), min(maxPlot, length(colors))) : Int[]
    for (i, m) in enumerate(modules)
        these = plotAll ? genes : findall(==(m), colors)
        verboseScatterplot(kA[these, i], kB[these, i]; main=m, xlab="kME values in $nameA", ylab="kME values in $nameB", pch,
                           col=m == "white" ? "black" : m, canvas=p, kwargs...)
    end
    p.value = (modules=modules, kMEA=kA, kMEB=kB)
    fileName === nothing || savePlot(fileName, p)
    p
end
_strip2(s) = String(chop(s; head=min(2, length(s)), tail=0))

# Bars and boxes -----------------------------------------------------------------------------------

"""
    plotModuleSignificance(geneSignificance, colors; boxplot=false, main="Gene significance across modules,",
                           ylab="Gene Significance", canvas=nothing) -> WGCNAPlot

Mean gene significance of each module with 95% confidence intervals, or a box plot, and the Kruskal-Wallis p-value.
`value` holds the modules, their means and standard errors, and the p-value.
"""
function plotModuleSignificance(geneSignificance::AbstractVector, colors::AbstractVector; boxplot::Bool=false,
                                main="Gene significance across modules,", ylab="Gene Significance", canvas=nothing, kwargs...)
    length(geneSignificance) == length(colors) || throw(ArgumentError("'geneSignificance' and 'colors' do not have the same lengths."))
    names, members = _groups(colors)
    G = [_floats(geneSignificance[m]) for m in members]
    pv = _kruskal_p(G)
    means, se = _mean_narm.(G), stdErr.(G)
    title = string(main, " p-value=", _sig2(pv))
    p = _canvas(canvas)
    if boxplot
        _boxplot!(p, G, names; notch=true, varwidth=true, col=names, ylab, main=title, kwargs...)
    else
        _barplot!(p, means; names, col=names, ylab, main=title, kwargs...)
        _error_bars!(p, means, 1.96 .* se; two_side=true)
    end
    p.value = (modules=names, means=means, stdErrors=se, p=pv)
    p
end

"""
    verboseBoxplot(x, g; main="", xlab="g", ylab="x", cex=1, cex_axis=1.5, cex_lab=1.5, cex_main=1.5, notch=true,
                   varwidth=true, addScatterplot=false, pt_cex=0.8, pch=21, pt_col="blue", pt_bg="skyblue",
                   randomSeed=31425, jitter=0.6, canvas=nothing) -> WGCNAPlot

A box plot of `x` in the groups `g` (see [`Factor`](@ref) to order them) with the Kruskal-Wallis p-value in the title.
`addScatterplot` adds the points, spread at random. `value` holds the statistics of the boxes.
"""
function verboseBoxplot(x::AbstractVector, g::AbstractVector; main="", xlab="g", ylab="x", cex=1, cex_axis=1.5, cex_lab=1.5, cex_main=1.5,
                        notch::Bool=true, varwidth::Bool=true, addScatterplot::Bool=false, pt_cex=0.8, pch=21, pt_col="blue",
                        pt_bg="skyblue", randomSeed::Union{Integer,RRNG}=31425, jitter::Real=0.6, canvas=nothing, kwargs...)
    x = _floats(x)
    length(x) == length(g) || throw(ArgumentError("'x' and 'g' must have the same length."))
    names, members = _groups(g)
    G = [x[m] for m in members]
    p = _canvas(canvas)
    p.value = _boxplot!(p, G, names; notch, varwidth, main="$main p = $(_sig2(_kruskal_p(G)))", xlab, ylab, cex, cex_axis, cex_lab, cex_main, kwargs...)
    addScatterplot && _group_points!(p, x, members, 1.0:length(members), false; pt_cex, pch, pt_col, pt_bg, randomSeed, jitter)
    p
end

# The points of each group around its position; returns where they are.
function _group_points!(p, x, members, at, horiz; pt_cex, pch, pt_col, pt_bg, randomSeed, jitter)
    members = [[i for i in m if !isnan(x[i])] for m in members]
    order = reduce(vcat, members)
    across = _jitter(reduce(vcat, [fill(Float64(at[k]), length(m)) for (k, m) in enumerate(members)]), jitter, _as_rrng(randomSeed))
    pick(v) = [_nth(v, i) for i in order]
    a, b = horiz ? (x[order], across) : (across, x[order])
    _points!(p, a, b; pch=pick(pch), col=pick(pt_col), bg=pick(pt_bg), cex=pick(pt_cex))
    a, b, order
end

"""
    verboseBarplot(x, g; main="", xlab="g", ylab="x", cex_axis=1.5, cex_lab=1.5, cex_main=1.5, color="grey",
                   numberStandardErrors=1, KruskalTest=true, AnovaTest=false, two_sided=true, addCellCounts=false,
                   horiz=false, ylim=nothing, addScatterplot=false, pt_cex=0.8, pch=21, pt_col="blue", pt_bg="skyblue",
                   randomSeed=31425, jitter=0.6, pointLabels=nothing, label_cex=0.8, label_offs=0.06, adjustYLim=true,
                   canvas=nothing) -> WGCNAPlot

The mean of `x` in each group `g` with standard errors. The title shows the p-value of a Kruskal-Wallis or ANOVA
test, or of Fisher's exact test if `x` has at most two values. `value` holds the positions of the bars, their
`height`, `stdErr` and the names of the groups.

Unlike R, `horiz=true` works: R applies the limits of the values, the line at 0 and the points to the wrong axis.
"""
function verboseBarplot(x::AbstractVector, g::AbstractVector; main="", xlab="g", ylab="x", cex_axis=1.5, cex_lab=1.5, cex_main=1.5,
                        color="grey", numberStandardErrors::Real=1, KruskalTest::Bool=true, AnovaTest::Bool=false, two_sided::Bool=true,
                        addCellCounts::Bool=false, horiz::Bool=false, ylim=nothing, addScatterplot::Bool=false, pt_cex=0.8, pch=21,
                        pt_col="blue", pt_bg="skyblue", randomSeed::Union{Integer,RRNG}=31425, jitter::Real=0.6, pointLabels=nothing,
                        label_cex::Real=0.8, label_offs::Real=0.06, adjustYLim::Bool=true, canvas=nothing)
    x = _floats(x)
    length(x) == length(g) || throw(ArgumentError("'x' and 'g' must have the same length."))
    names, members = _groups(g)
    G = [x[m] for m in members]
    means, se = _mean_narm.(G), stdErr.(G)
    if AnovaTest || KruskalTest
        values_ = sort(unique(_nn(x)))
        pv = length(unique(isnan(v) ? nothing : v for v in x)) > 2 ? (AnovaTest ? _anova_p(G) : _kruskal_p(G)) :
             length(values_) < 2 || length(G) < 2 ? NaN : _fisher2_p([count(==(values_[1]), v) for v in G], [length(_nn(v)) for v in G])
        main = "$main p = $(_sig2(pv))"
    end
    if ylim === nothing
        if addScatterplot && adjustYLim
            lo, hi = _finite_range(x)
            ylim = (lo - (hi - lo) / 50, hi + (hi - lo) / 50)
        else
            wide = maximum(_nn(se); init=0.0) * max(numberStandardErrors, 0)
            lo, hi = _finite_range(means)
            ylim = (min(lo - wide, 0.0), max(hi + wide, 0.0))
        end
    end
    p = _canvas(canvas)
    limits = horiz ? (; xlim=ylim) : (; ylim)
    at = _barplot!(p, means; names, main, col=color, xlab, ylab, cex_axis, cex_lab, cex_main, horiz, limits...)
    if addCellCounts
        side = horiz ? 2 : 1
        for (k, v) in enumerate(G)
            _margin_text!(p, string(length(_nn(v))), side, 0, horiz ? _py(p, at[k]) : _px(p, at[k]); perpendicular=true, cex=0.8 / p.cex, col="darkgrey")
        end
    end
    horiz ? _abline!(p; v=0) : _abline!(p; h=0)
    numberStandardErrors > 0 && _error_bars!(p, means, numberStandardErrors .* se; two_side=two_sided, horiz)
    if addScatterplot
        a, b, order = _group_points!(p, x, members, at, horiz; pt_cex, pch, pt_col, pt_bg, randomSeed, jitter)
        pointLabels === nothing || labelPoints(p, a, b, pointLabels[order]; offs=label_offs, cex=label_cex)
    end
    p.value = (at=at, height=means, stdErr=se, names=names)
    p
end

"""
    stratifiedBarplot(expAll, groups, split, subset; genes, scale="N", graph=true, las1=2, cex1=1.5, canvas=nothing)

Mean expression in each group within each split, for one gene or a set. `expAll` has samples in rows and the genes `genes` in
columns. `subset` names a gene, or a title followed by the genes to combine: their mean (`scale="N"`), after dividing by the
mean of each (`"A"`) or standardizing (`"Z"`); the most connected gene (`"H"`); or the module eigengene (`"M"`).

`value` holds the means and standard deviations (groups by splits), with Kruskal-Wallis p-values for each split and group.
With `graph=false` nothing is drawn.
"""
function stratifiedBarplot(expAll::AbstractMatrix{<:Real}, groups::AbstractVector, split::AbstractVector, subset; genes::AbstractVector,
                           scale::AbstractString="N", graph::Bool=true, las1::Integer=2, cex1::Real=1.5, canvas=nothing, kwargs...)
    n, m = size(expAll)
    length(groups) == length(split) == n || throw(ArgumentError("'groups' and 'split' need one entry per row of 'expAll'."))
    length(genes) == m || throw(ArgumentError("'genes' needs one entry per column of 'expAll'."))
    subset = subset isa AbstractVector ? string.(subset) : [string(subset)]
    title, wanted = subset[1], length(subset) > 1 ? subset[2:end] : subset
    keep = findall(!_ismiss, groups)
    X = Matrix{Float64}(expAll[keep, findall(in(Set(wanted)), string.(genes))])
    size(X, 2) > 0 || throw(ArgumentError("none of the genes in 'subset' was found."))
    gr, sp = _r_string.(groups[keep]), [_ismiss(s) ? "" : _r_string(s) for s in split[keep]]
    groupNames, splitNames = unique(gr), unique(s for s in sp if s != "")
    s = isempty(scale) ? "" : scale[1:1]
    v = if length(wanted) == 1
        X[:, 1]
    elseif s == "H"
        A = adjacency(X; type="signed", power=2)
        k = vec(sum(A; dims=2)) .- 1
        vec(mean(X[:, findall(==(maximum(k)), k)]; dims=2))
    elseif s == "M"
        moduleEigengenes(X, fill("blue", size(X, 2))).eigengenes[:, 1]
    else
        s == "A" && (X = X ./ mean(X; dims=1))
        s == "Z" && (X = _r_scale(X))
        vec(mean(X; dims=2))
    end
    cells = [v[(gr .== a) .& (sp .== b)] for a in groupNames, b in splitNames]
    means = [isempty(c) ? NaN : mean(c) for c in cells]
    sds = [length(c) < 2 ? NaN : sqrt(var(c)) for c in cells]
    value = (splitGroupMeans=means, splitGroupSDs=sds, splitPvals=[_kruskal_p(cells[:, j]) for j in axes(cells, 2)],
             groupPvals=[_kruskal_p(cells[i, :]) for i in axes(cells, 1)], groups=groupNames, splits=splitNames)
    p = _canvas(canvas)
    p.value = value
    graph || return p
    top = maximum(_nn(means .+ sds); init=maximum(_nn(means)))
    ylim = (min(0.0, minimum(_nn(means .- sds); init=0.0)), top * (1 + 0.08 * length(groupNames)))
    colors = _gray_colors(length(groupNames))
    at = _barplot!(p, means; beside=true, col=colors, main=title, ylim, axes=false, kwargs...)
    _legend!(p, groupNames, colors)
    middle = vec(mean(at; dims=1))
    _axis!(p, 1; at=middle, labels=splitNames, tick=false, las=las1, cex=cex1)
    _axis!(p, 2; las=las1, cex=cex1)
    _error_bars!(p, means, sds; two_side=true)
    p
end

# R's legend() with filled boxes in the upper right corner, as barplot() places it.
function _legend!(p, labels, fill)
    (cx, cy), (ix, iy), n = _cxy(p), _per_inch(p), length(labels)
    ymax = max(cy, maximum(_strheight(p, l) for l in labels))
    w = maximum(_strwidth(p, l) for l in labels) + 2cx + 0.8cx + 0.5cx
    h = n * ymax + cy
    left, top = p.usr[2] - 0.1ix - w, p.usr[4] - 0.1iy
    _rects!(p, left, top, left + w, top - h; border=1, xpd=nothing)
    x, y = left + cx, [top - 0.5ymax - (i - 0.5) * ymax for i in 1:n]
    _rects!(p, x, y .+ 0.25cy, x + 0.8cx, y .- 0.25cy; col=fill, border="black", xpd=nothing)
    _text!(p, x + 0.8cx + cx, y, labels; adj=(0.0, 0.5), xpd=nothing)
end

"""
    plotMultiHist(data; nBreaks=100, col=1:length(data), scaleBy="area", cumulative=false, main="", xlab="", ylab="",
                  xlim=nothing, ylim=nothing, lwd=1, lty=1, addGrid=false, canvas=nothing) -> WGCNAPlot

Histograms of several samples (a list of vectors, or one vector) as lines over common breaks. The counts are scaled to the same
`"area"` or `"max"`, or not (`"none"`); `cumulative` shows cumulative distributions. `value` holds the `x` and `y` of each line.
"""
function plotMultiHist(data; nBreaks::Integer=100, col=nothing, scaleBy::AbstractString="area", cumulative::Bool=false, main="", xlab="",
                       ylab="", xlim=nothing, ylim=nothing, lwd=1, lty=1, addGrid::Bool=false, canvas=nothing, kwargs...)
    data isa AbstractVector{<:Union{Missing,Real}} && (data = [data])
    scaleBy in ("area", "max", "none") || throw(ArgumentError("'scaleBy' must be \"area\", \"max\" or \"none\"."))
    D = [_nn(_floats(d)) for d in data]
    lo, hi = _finite_range(D...)
    breaks = _seq(lo, hi, nBreaks + 1)
    breaks[end] = hi + 0.001 * (hi - lo)
    y = map(D) do d
        n = Float64.(_hist_counts(d, breaks))
        cumulative ? cumsum(n) ./ sum(n) : scaleBy == "area" ? n ./ sum(n) : scaleBy == "max" ? n ./ maximum(n) : n
    end
    x = [0.5 .* (breaks[2:end] .+ breaks[1:nBreaks]) for _ in D]
    p = _canvas(canvas)
    _plot!(p, Float64[], Float64[]; type="n", xlim=(xlim === nothing ? _finite_range(x...) : xlim), ylim=(ylim === nothing ? _finite_range(y...) : ylim), main, xlab, ylab, kwargs...)
    addGrid && WGCNA.addGrid(p)
    foreach(i -> _lines!(p, x[i], y[i]; col=_nth(something(col, 1:length(D)), i), lwd=_nth(lwd, i), lty=_nth(lty, i)), eachindex(D))
    p.value = (x=x, y=y)
    p
end

# Trees with colors --------------------------------------------------------------------------------

# Rows of colors, and of text, across the current plot region; returns the rectangles of the colors.
function _color_rows!(p, order, colors; rowLabels, rowWidths, rowText, rowTextAlignment, rowTextIgnore, textPositions, addTextGuide,
                      cex_rowLabels, col_rowLabels, font_rowLabels, cex_rowText, startAt, align, separatorLine_col)
    colors isa AbstractVector && (colors = reshape(colors, :, 1))
    n, rows = size(colors)
    n * rows == 0 && return nothing
    length(order) == n || throw(ArgumentError("Length of colors vector not compatible with number of objects in 'order'."))
    rowTextAlignment in ("left", "center", "right") || throw(ArgumentError("'rowTextAlignment' must be \"left\", \"center\" or \"right\"."))
    align in ("center", "edge") || throw(ArgumentError("'align' must be \"center\" or \"edge\"."))
    centered = align == "center"
    names = rowLabels === nothing ? string.(1:rows) : rowLabels isa AbstractVector ? rowLabels : [rowLabels]
    x1, x2, y1, y2 = p.usr
    shrink = centered ? 0.04 / 1.08 : 0.0
    left, bottom = x1 + shrink * (x2 - x1), y1 + shrink * (y2 - y1)
    width, height = (1 - 2shrink) * (x2 - x1), (1 - 2shrink) * (y2 - y1)
    step = width / (n - centered + 2startAt)
    at(i) = left + (i - 1 - (centered ? 0.5 : 0.0) + startAt) * step

    texts = rowText === nothing ? nothing : rowText isa AbstractVector ? reshape(rowText, :, 1) : rowText
    below = texts === nothing ? Int[] : textPositions === nothing ? collect(1:rows) :
            textPositions isa AbstractVector{Bool} ? findall(textPositions) : collect(Int, textPositions)
    texts === nothing || size(texts, 1) == n && size(texts, 2) >= length(below) ||
        throw(ArgumentError("'rowText' needs a row for each object and a column for each of 'textPositions'."))
    total = rows + length(below)
    widths = if rowWidths === nothing
        fill(height / total, total)
    else
        length(rowWidths) == total || throw(ArgumentError("Length of 'rowWidths' must equal the total number of rows."))
        height .* rowWidths ./ sum(rowWidths)
    end
    tops = bottom + height .- [0; cumsum(widths)]                  # of the rows counted from above, and the last bottom
    cw = _strwidth(p, "W") / 2
    rectangles, row = NamedTuple[], 1
    fits = map(enumerate(below)) do (k, j)
        tall = maximum(_text_height(t; cex=cex_rowText * p.cex) for t in view(texts, :, k) if !_ismiss(t); init=0.0)
        fit = floor(Int, widths[j + count(<(j), below) + 1] / (tall / _pin(p)[2] * height / (y2 - y1)) / 1.7)
        fit < 1 && throw(ArgumentError("Rows are too narrow to fit text. Consider decreasing cex_rowText."))
        fit
    end
    edges = clamp.(at.(1:(n + 1)), x1, x2)
    for j in 1:rows
        yt, yb = tops[row], tops[row + 1]
        _cells!(p, edges, [yb, yt], reshape([_ismiss(c) ? "grey" : _color(c) for c in colors[order, j]], n, 1); xpd=true)
        push!(rectangles, (xl=edges[1:n], yb=fill(yb, n), xr=edges[2:end], yt=fill(yt, n)))
        _text!(p, edges[1] - cw, (yb + yt) / 2, _nth(names, j); adj=(1.0, 0.5), cex=_nth(cex_rowLabels, j), col=_nth(col_rowLabels, j),
               font=_nth(font_rowLabels, j), xpd=true)
        row += 1
        k = findfirst(==(j), below)
        k === nothing && continue
        _row_text!(p, texts[order, k], at, edges, tops[row], tops[row + 1], fits[k], fits[end]; rowTextAlignment, rowTextIgnore,
                   addTextGuide, cex=cex_rowText)
        row += 1
    end
    if !(separatorLine_col === nothing || _ismiss(separatorLine_col))
        for y in reverse(tops)
            _lines!(p, [edges[1], edges[end]], [y, y]; col=separatorLine_col)
        end
    end
    rectangles
end

# Each label once, next to its longest run, in one of `fit` lines. As in R the lines start at a height given by the last row of text.
function _row_text!(p, text, at, edges, yt, yb, fit, lastfit; rowTextAlignment, rowTextIgnore, addTextGuide, cex)
    n = length(text)
    ignore = rowTextIgnore === nothing ? () : rowTextIgnore isa AbstractVector ? rowTextIgnore : (rowTextIgnore,)
    levels = sort(unique(t for t in text if !_ismiss(t) && !(t in ignore)))
    isempty(levels) && return p
    where_ = map(levels) do l
        best, start, len = 0, 0, 0
        for i in 1:n
            same = isequal(text[i], l)
            len = same ? len + 1 : 0
            len > best && ((best, start) = (len, i - len + 1))
        end
        stop = start + best - 1
        rowTextAlignment == "left" ? Float64(start) : rowTextAlignment == "center" ? (start + stop) / 2 + 0.5 : stop + 1.0
    end
    steps = (rowTextAlignment == "left" ? (1:fit) : (fit:-1:1)) ./ (fit + 1)
    ranks = trunc.(Int, _rank_average(where_))
    x = clamp.(at.(where_), p.usr[1], p.usr[2])
    y = [yb + (yt - yb) * (steps[mod1(r, fit)] + 1 / (2lastfit + 2)) for r in ranks]
    addTextGuide && foreach(i -> _lines!(p, [x[i], x[i]], [y[i], yt]; col="darkgrey", lty=3), eachindex(x))
    h = rowTextAlignment == "left" ? 0.0 : rowTextAlignment == "center" ? 0.5 : 1.0
    _text!(p, x, y, levels; adj=(h, 1.0), cex, xpd=true)
end

"""
    plotOrderedColors(order, colors; main="", rowLabels=nothing, rowWidths=nothing, rowText=nothing, rowTextAlignment="left",
                      rowTextIgnore=nothing, textPositions=nothing, addTextGuide=true, cex_rowLabels=1, col_rowLabels=1,
                      font_rowLabels=1, cex_rowText=0.8, startAt=0, align="center", separatorLine_col="black",
                      canvas=nothing) -> WGCNAPlot

Rows of colors, one for each column of `colors`, with the objects in the given `order`. `rowText` has a column of labels for each
row in `textPositions` (all by default), written once below the longest run of the label. `value` holds
`colorRectangles`, the position of each color.
"""
function plotOrderedColors(order, colors; main="", rowLabels=nothing, rowWidths=nothing, rowText=nothing, rowTextAlignment="left",
                           rowTextIgnore=nothing, textPositions=nothing, addTextGuide::Bool=true, cex_rowLabels=1, col_rowLabels=1,
                           font_rowLabels=1, cex_rowText=0.8, startAt::Real=0, align="center", separatorLine_col="black", canvas=nothing)
    p = _canvas(canvas)
    _barplot!(p, [1.0]; col="white", border=nothing, space=0, axes=false, main)
    p.value = (; colorRectangles=_color_rows!(p, order, colors; rowLabels, rowWidths, rowText, rowTextAlignment, rowTextIgnore, textPositions,
                                              addTextGuide, cex_rowLabels, col_rowLabels, font_rowLabels, cex_rowText, startAt, align, separatorLine_col))
    p
end

"""
    plotColorUnderTree(dendro, colors; kwargs...) -> WGCNAPlot

[`plotOrderedColors`](@ref) in the order of a tree, to go below its plot. Takes the same options except `main`, `startAt` and `align`.
"""
plotColorUnderTree(dendro::HclustResult, colors; kwargs...) = plotOrderedColors(dendro.order, colors; kwargs...)

"""
    plotDendroAndColors(dendro, colors, groupLabels=nothing; rowText=nothing, rowTextAlignment="left", rowTextIgnore=nothing,
                        textPositions=nothing, setLayout=true, autoColorHeight=true, colorHeight=0.2, colorHeightBase=0.2,
                        colorHeightMax=0.6, rowWidths=nothing, dendroLabels=nothing, addGuide=false, guideAll=false,
                        guideCount=50, guideHang=0.2, addTextGuide=false, cex_colorLabels=0.8, cex_dendroLabels=0.9,
                        cex_rowText=0.8, marAll=(1, 5, 3, 1), saveMar=true, abHeight=nothing, abCol="red",
                        main="Cluster Dendrogram", canvas=nothing) -> WGCNAPlot

A tree with rows of colors below it, one for each column of `colors`. `dendroLabels=false` hides the names of the leaves. `addGuide`
draws lines from the leaves to the colors, and `abHeight` a line at a cut height. Further options go to the tree: `hang`,
`xlab`, `ylab`, `sub`, `cex_axis`, `cex_lab` and `cex_main`.
"""
function plotDendroAndColors(dendro::HclustResult, colors, groupLabels=nothing; rowText=nothing, rowTextAlignment="left", rowTextIgnore=nothing,
                             textPositions=nothing, setLayout::Bool=true, autoColorHeight::Bool=true, colorHeight::Real=0.2,
                             colorHeightBase::Real=0.2, colorHeightMax::Real=0.6, rowWidths=nothing, dendroLabels=nothing,
                             addGuide::Bool=false, guideAll::Bool=false, guideCount=50, guideHang::Real=0.2, addTextGuide::Bool=false,
                             cex_colorLabels=0.8, cex_dendroLabels=0.9, cex_rowText=0.8, marAll=(1, 5, 3, 1), saveMar::Bool=true,
                             abHeight=nothing, abCol="red", canvas=nothing, kwargs...)
    p = _canvas(canvas)
    old = p.mar
    n = colors isa AbstractMatrix ? size(colors, 2) : Int(length(colors) > 0)
    rowText === nothing || (n += textPositions === nothing ? n : length(textPositions))
    autoColorHeight && (colorHeight = colorHeightBase + (colorHeightMax - colorHeightBase) * (1 - exp(-(n - 1) / 6)))
    setLayout && _layout!(p, reshape(1:2, 2, 1); heights=[1 - colorHeight, colorHeight])
    p.mar = (0, marAll[2], marAll[3], marAll[4])
    _plot_tree!(p, dendro; labels=dendroLabels, cex=cex_dendroLabels, kwargs...)
    addGuide && addGuideLines(p, dendro; count=guideAll ? length(dendro.order) : something(guideCount, 50), hang=guideHang)
    abHeight === nothing || _abline!(p; h=abHeight, col=abCol)
    p.mar = (marAll[1], marAll[2], 0, marAll[4])
    plotColorUnderTree(dendro, colors; rowLabels=groupLabels, cex_rowLabels=cex_colorLabels, rowText, rowTextAlignment, rowTextIgnore,
                       textPositions, cex_rowText, rowWidths, addTextGuide, canvas=p)
    saveMar && (p.mar = old)
    p
end

"""
    plotClusterTreeSamples(datExpr, y=nothing; traitLabels=nothing, yLabels=nothing, main, setLayout=true, autoColorHeight=true,
                           colorHeight=0.3, dendroLabels=nothing, addGuide=false, guideAll=true, guideCount=nothing,
                           guideHang=0.2, cex_traitLabels=0.8, cex_dendroLabels=0.9, marAll=(1, 5, 3, 1), saveMar=true,
                           abHeight=nothing, abCol="red", canvas=nothing) -> WGCNAPlot

The average-linkage tree of the samples (rows of `datExpr`), with the traits `y` below it if given: integers count through the
colors of R's palette, and other numbers are split at their median. `value` holds the tree.
"""
function plotClusterTreeSamples(datExpr::AbstractMatrix{<:Real}, y=nothing; traitLabels=nothing, yLabels=nothing,
                                main=y === nothing ? "Sample dendrogram" : "Sample dendrogram and trait indicator", setLayout::Bool=true,
                                autoColorHeight::Bool=true, colorHeight::Real=0.3, dendroLabels=nothing, addGuide::Bool=false,
                                guideAll::Bool=true, guideCount=nothing, guideHang::Real=0.2, cex_traitLabels=0.8, cex_dendroLabels=0.9,
                                marAll=(1, 5, 3, 1), saveMar::Bool=true, abHeight=nothing, abCol="red", canvas=nothing, kwargs...)
    hc = hclust(dist(permutedims(Matrix{Float64}(datExpr))); method="average")
    p = _canvas(canvas)
    if y === nothing
        old = p.mar
        p.mar = Tuple(marAll)
        _plot_tree!(p, hc; main, labels=dendroLabels, cex=cex_dendroLabels)
        saveMar && (p.mar = old)
    else
        Y = y isa AbstractVector ? reshape(y, :, 1) : y
        size(Y, 1) == size(datExpr, 1) || throw(ArgumentError("The number of rows of 'datExpr' does not match the number of samples of the trait."))
        whole = nonmissingtype(eltype(Y)) <: Integer
        Z = _floats(Y isa Matrix ? vec(Y) : vec(collect(Y)))
        Z = whole ? Z .- min(0.0, minimum(_nn(Z))) .+ 1 : [isnan(v) ? NaN : (v >= median(_nn(Z))) + 1.0 for v in Z]
        colors = [isnan(v) ? missing : Int(v) for v in reshape(Z, size(Y))]
        names = something(traitLabels, y isa AbstractVector ? ["y"] : ["V$i" for i in axes(Y, 2)])
        plotDendroAndColors(hc, colors, names; rowText=yLabels, setLayout, autoColorHeight, colorHeight, addGuide, guideAll, guideCount, guideHang,
                            cex_colorLabels=cex_traitLabels, cex_dendroLabels, marAll, saveMar, abHeight, abCol, main, dendroLabels, canvas=p, kwargs...)
    end
    p.value = hc
    p
end

# Heatmaps -----------------------------------------------------------------------------------------

# Tick values for a legend: steps of 1, 2 or 5.
function _auto_ticks(lo, hi)
    lo, hi = minmax(lo, hi)
    lo == hi && return [hi]
    t, mult = (hi - lo) / (7 - 1e-6), 1.0
    while t < 0.5
        t *= 10
        mult *= 10
    end
    while t >= 5
        t /= 10
        mult /= 10
    end
    step = (1, 2, 5)[count(<(t), (1, 2, 5)) + 1] / mult
    low = ceil(Int, lo / step)
    [step * k for k in low:(low + 7) if step * k <= hi]
end

function _color_legend!(p, xmin, xmax, ymin, ymax; colors, lim, tick, cex_axis, label, cex_label, angle, tickValues=nothing)
    (ix, iy) = _per_inch(p)
    aspect = ix / iy                                                # user x per user y, for the same length
    gap, m = 0.5 * _strwidth(p, "M"), _strwidth(p, "M")
    values_ = something(tickValues, _auto_ticks(lim...))
    y = [(v - lim[1]) / (lim[2] - lim[1]) * (ymax - ymin) + ymin for v in values_]
    foreach(v -> _lines!(p, [xmax, xmax + tick], [v, v]; xpd=true), y)
    names = _r_string.(values_)
    flat = angle == -90
    _text!(p, xmax + tick + gap, y, names; adj=flat ? (0.0, 0.5) : (0.5, 1.0), cex=cex_axis, xpd=true, srt=90 + angle)
    wide = flat ? maximum(s -> _strwidth(p, s), names) : maximum(s -> _strheight(p, s), names) * aspect
    n = length(colors)
    _cells!(p, [xmin, xmax], ymin .+ (ymax - ymin) .* (0:n) ./ n, reshape(1:n, 1, n), colors; xpd=true)
    _lines!(p, [xmin, xmax, xmax, xmin, xmin], [ymin, ymin, ymax, ymax, ymin]; xpd=true)
    isempty(string(label)) || _text!(p, xmax + tick + gap + wide + 0.6m, (ymin + ymax) / 2, label; cex=cex_label, srt=90, xpd=true, adj=(0.5, 1.0))
    p
end

# A matrix as colored cells with a color scale to its right (R/heatmapWithLegend.R).
function _heatmap_with_legend!(p, data; colorMatrix, colors, naColor, zlim, cex_legendAxis, plotLegend, keepLegendSpace, legendLabel, cex_legendLabel,
                               signed::Bool=false, reverseRows::Bool=true, legendShrink=0.94, legendPosition=0.5,
                               legendSpace=0.5 + (isempty(string(legendLabel)) ? 0.0 : 1.5 * _text_height("M"; cex=cex_legendLabel * p.cex)),
                               legendWidth=0.13, legendGap=0.09, maxLegendSize=4, legendLengthGap=0.15, frame::Bool=true, tickLen=0.09,
                               tickLabelAngle=0, main="", cex_main=1.2, xlab="", ylab="", cex_axis=nothing)
    nr, nc = size(data)
    zlim === nothing && (zlim = _finite_range(data); signed && (zlim = (-1, 1) .* maximum(abs, zlim)))
    _barplot!(p, [1.0]; col="white", border="white", axes=false, main, cex_main, xlab, ylab)
    ix, iy = _per_inch(p)
    x1, x2, y1, y2 = p.usr
    space, wide, gap = (keepLegendSpace || plotLegend) .* (legendSpace, legendWidth, legendGap) .* ix
    xmax = x2 - space
    xmax > x1 || throw(ArgumentError("'legendSpace' is too large, not enough space for the heatmap."))
    ex, ey = x1 .+ (xmax - x1) .* (0:nc) ./ nc, y1 .+ (y2 - y1) .* (0:nr) ./ nr
    C = colorMatrix === nothing ? numbers2colors(data; signed, colors, lim=collect(zlim), naColor=something(naColor, "transparent")) :
        reshape(string.(colorMatrix), nr, nc)
    reverseRows && (C = reverse(C; dims=1))
    _cells!(p, ex, ey, permutedims(C))
    frame && _lines!(p, [x1, xmax, xmax, x1, x1], [y1, y1, y2, y2, y1])
    if plotLegend
        tall = min(legendShrink * (y2 - y1), maxLegendSize * iy)
        margin = min(legendLengthGap * iy, 0.5 * (y2 - y1) * (1 - legendShrink))
        bottom = y1 + margin + legendPosition * (y2 - y1 - 2margin - tall)
        _color_legend!(p, x2 - space + gap, x2 - space + gap + wide, bottom, bottom + tall; colors, lim=zlim, tick=tickLen * ix,
                       cex_axis=something(cex_legendAxis, 1), label=legendLabel, cex_label=cex_legendLabel, angle=tickLabelAngle)
    end
    mid(e) = (e[1:(end - 1)] .+ e[2:end]) ./ 2
    (xMid=mid(ex), yMid=reverseRows ? reverse(mid(ey)) : mid(ey), box=(x1, xmax, y1, y2), xLeft=ex[1:nc], xRight=ex[2:end], yTop=ey[2:end],
     yBot=ey[1:nr], colorMatrix=C)
end

_side(s, choices, name) = (k = findall(c -> startswith(c, s), collect(choices)); length(k) == 1 && !isempty(s) ? k[1] :
                           throw(ArgumentError("'$name' must be (a unique abbreviation of) \"$(choices[1])\" or \"$(choices[2])\".")))

"""
    labeledHeatmap(Matrix, xLabels, yLabels=nothing; kwargs...) -> WGCNAPlot

A heatmap with labeled rows and columns. Labels such as `"MEblue"`, whose text after two letters is a color of R, are shown
as blocks of that color, next to `xSymbols` and `ySymbols` if given; others are written out. `yLabels` default to `xLabels` for a square
matrix. `value` holds the position of each row and column (`xMid`, `yMid`, `xLeft`, `xRight`, `yTop`, `yBot`, `box`) and the `colorMatrix`.

Main options, with R's names (dots become underscores): `colors`, `zlim`, `naColor`, `colorMatrix`, `textMatrix`, `cex_text`,
`textAdj`, `main`, `cex_lab`, `cex_lab_x`, `cex_lab_y`, `colors_lab_x`, `font_lab_x`, `bg_lab_x` (and `_y`), `x_adj_lab_y`, `xLabelsPosition`,
`xLabelsAngle`, `xLabelsAdj`, `yLabelsPosition`, `xColorWidth`, `xColorOffset` (and `y`), `colorLabels`, `checkColorsValid`, `invertColors`,
`setStdMargins`, `plotLegend`, `keepLegendSpace`, `legendLabel`, `cex_legendLabel`, `showRows`, `showCols`, and lines between columns and rows:
`verticalSeparator_x`, `horizontalSeparator_y`, or every `_interval`, with `_col`, `_lty`, `_lwd` and `_ext`, the share of the
margin they extend into. Sizes of the legend are in inches: `legendSpace`, `legendWidth`, `legendGap`, `legendShrink`, `maxLegendSize`.

Unlike R, `ySymbols` on the right are next to their colors, and `bg_lab_y` follows `showRows`.
"""
function labeledHeatmap(Matrix::AbstractMatrix{<:Real}, xLabels::AbstractVector, yLabels=nothing; xSymbols=nothing, ySymbols=nothing,
        colorLabels=nothing, xColorLabels::Bool=false, yColorLabels::Bool=false, checkColorsValid::Bool=true, invertColors::Bool=false,
        setStdMargins::Bool=true, xLabelsPosition="bottom", xLabelsAngle::Real=45, xLabelsAdj=1, yLabelsPosition="left", xColorWidth=nothing,
        yColorWidth=nothing, xColorOffset=nothing, yColorOffset=nothing, colorMatrix=nothing, colors=nothing, naColor="grey", textMatrix=nothing,
        cex_text=nothing, textAdj=(0.5, 0.5), cex_lab=nothing, cex_lab_x=cex_lab, cex_lab_y=cex_lab, colors_lab_x=1, colors_lab_y=1,
        font_lab_x=1, font_lab_y=1, bg_lab_x=nothing, bg_lab_y=nothing, x_adj_lab_y=1, plotLegend::Bool=true, keepLegendSpace::Bool=plotLegend,
        legendLabel="", cex_legendLabel=1, verticalSeparator_x=nothing, verticalSeparator_col=1, verticalSeparator_lty=1, verticalSeparator_lwd=1,
        verticalSeparator_ext=0, verticalSeparator_interval::Integer=0, horizontalSeparator_y=nothing, horizontalSeparator_col=1,
        horizontalSeparator_lty=1, horizontalSeparator_lwd=1, horizontalSeparator_ext=0, horizontalSeparator_interval::Integer=0,
        showRows=nothing, showCols=nothing, zlim=nothing, canvas=nothing, kwargs...)
    colorLabels === nothing || (xColorLabels = yColorLabels = colorLabels)
    nr, nc = size(Matrix)
    yLabels === nothing && nr == nc && (yLabels = xLabels)
    length(xLabels) == nc || throw(ArgumentError("Length of 'xLabels' must equal the number of columns in 'Matrix.'"))
    yLabels !== nothing && length(yLabels) == nr || throw(ArgumentError("Length of 'yLabels' must equal the number of rows in 'Matrix.'"))
    xSymbols === nothing || length(xSymbols) == nc || throw(ArgumentError("When 'xSymbols' are given, their length must equal the number of columns in 'Matrix.'"))
    ySymbols === nothing || length(ySymbols) == nr || throw(ArgumentError("When 'ySymbols' are given, their length must equal the number of rows in 'Matrix.'"))
    rows, cols = something(showRows, 1:nr), something(showCols, 1:nc)
    isempty(cols) && throw(ArgumentError("'showCols' is empty."))
    isempty(rows) && throw(ArgumentError("'showRows' is empty."))
    atTop = _side(xLabelsPosition, ("bottom", "top"), "xLabelsPosition") == 2
    atRight = _side(yLabelsPosition, ("left", "right"), "yLabelsPosition") == 2
    valid(labels) = [!checkColorsValid || _is_color(_strip2(string(l))) for l in labels]
    xValid, yValid = valid(xLabels), valid(yLabels)
    p = _canvas(canvas)
    setStdMargins && (p.mar = (xColorLabels && yColorLabels ? (2, 2, 3, 5) : (7, 7, 3, 5)) .+ 0.2)
    colors = something(colors, _heat_colors(30))
    invertColors && (colors = reverse(colors))
    cm = colorMatrix === nothing ? nothing : reshape(collect(colorMatrix), length(rows), length(cols))
    P = _heatmap_with_legend!(p, Matrix[rows, cols]; colorMatrix=cm, colors, naColor, zlim, cex_legendAxis=cex_lab, plotLegend, keepLegendSpace, legendLabel,
                              cex_legendLabel, kwargs...)
    xmin, xmax, ymin, ymax = P.box
    w, h, (ix, iy) = _strwidth(p, "M"), _strheight(p, "M"), _per_inch(p)
    pick(v, idx) = [_nth(v, i) for i in idx]
    xw, yw = something(xColorWidth, 2h), something(yColorWidth, 2w)
    # Distance of the labels from the heatmap, with room for the color blocks if there are any.
    offx = Float64.(pick(something(xColorOffset, h / 3), cols)) .+ any(xValid) * xw
    offy = Float64.(pick(something(yColorOffset, w / 3), rows)) .+ any(yValid) * yw
    down = h * cosd(xLabelsAngle)
    vx, vy = xValid[cols], yValid[rows]
    margin(side) = p.mar[side] * _LINE * p.cex / 72
    y0, out = atTop ? (ymax, 1) : (ymin, -1)
    # Text runs along the angle, so what reaches into the margin leans with it.
    reach = margin(atTop ? 3 : 1) * iy .- offx
    angle = xLabelsAngle == 0 ? 90 : xLabelsAngle
    lean = out .* reach ./ tand(angle) .* (ix / iy)
    rise = reach .* sign(sind(angle))

    if bg_lab_x !== nothing
        bg = pick(bg_lab_x, cols)
        for c in eachindex(cols)
            a, b, y = P.xLeft[c], P.xRight[c], y0 + out * (offx[c] + down)
            _polygon!(p, [a, a, a + lean[c], b + lean[c], b, b], [y0, y, y + out * rise[c], y + out * rise[c], y, y0]; col=bg[c], border=bg[c], xpd=true)
        end
    end
    if bg_lab_y !== nothing
        bg = reverse(pick(bg_lab_y, rows))
        a, b = atRight ? (xmax, xmax + margin(4) * ix) : (xmin - margin(2) * ix, xmin)
        foreach(r -> _rects!(p, a, P.yBot[r], b, P.yTop[r]; col=bg[r], border=bg[r], xpd=true), eachindex(rows))
    end

    xcol, xfont, xcex = pick(colors_lab_x, cols), pick(font_lab_x, cols), something(cex_lab_x, 1)
    xText(c, y, s) = _text!(p, P.xMid[c], y, s; adj=xLabelsAdj, srt=xLabelsAngle, col=xcol[c], font=xfont[c], cex=xcex, xpd=true)
    foreach(c -> xText(c, y0 + out * (offx[c] + down), string(xLabels[cols[c]])), findall(!, vx))
    half = (P.xRight[1] - P.xLeft[1]) / 2
    for c in findall(vx)
        base, s = y0 + out * offx[c], _strip2(string(xLabels[cols[c]]))
        _rects!(p, P.xMid[c] - half, base, P.xMid[c] + half, base - out * xw; col=s, border=s, xpd=true)
    end
    # R moves symbols down at the top as well, onto the colors.
    xSymbols === nothing || foreach(c -> xText(c, y0 + out * (offx[c] + down + w / 3), string(xSymbols[cols[c]])), findall(vx))

    adj, ycol, yfont, ycex = pick(x_adj_lab_y, rows), pick(colors_lab_y, rows), pick(font_lab_y, rows), something(cex_lab_y, 1)
    # Room in the margin beside the plot, in which the labels are justified.
    room = margin(atRight ? 4 : 2) * ix * (xmax - xmin) / (p.usr[2] - p.usr[1])
    function yText(r, s)
        d = w / 3 + (room - 2w / 3 - vy[r] * yw) * (1 - adj[r]) + offy[r]
        x, a = atRight ? (xmax + d, 1 - adj[r]) : (xmin - d, adj[r])
        _text!(p, x, P.yMid[r], s; adj=(a, 0.5), col=ycol[r], font=yfont[r], cex=ycex, xpd=true)
    end
    foreach(r -> yText(r, string(yLabels[rows[r]])), findall(!, vy))
    half = (P.yTop[1] - P.yBot[1]) / 2
    for r in findall(vy)
        a, s = atRight ? xmax + offy[r] - yw : xmin - offy[r], _strip2(string(yLabels[rows[r]]))
        _rects!(p, a, P.yMid[r] - half, a + yw, P.yMid[r] + half; col=s, border=s, xpd=true)
    end
    ySymbols === nothing || foreach(r -> yText(r, string(ySymbols[rows[r]])), findall(vy))

    # Lines are given by the column or row they follow. Returns those shown, as (which line, position among the shown).
    function separators(at, interval, shown, n, name)
        if at !== nothing && !isempty(at)
            all(a -> 0 <= a <= n, at) || throw(ArgumentError("If given, '$name' must all be between 0 and the number of columns or rows."))
            ext = 1 in shown ? [0; shown] : collect(shown)
            return [(k, findfirst(==(a), ext) - (1 in shown)) for (k, a) in enumerate(at) if a in ext]
        end
        interval > 0 ? [(k, k * interval) for k in 1:(length(shown) ÷ interval)] : Tuple{Int,Int}[]
    end
    for (l, (k, c)) in enumerate(separators(verticalSeparator_x, verticalSeparator_interval, cols, nc, "verticalSeparator_x"))
        x = c > 0 ? P.xRight[c] : P.xLeft[1]
        style = (col=_nth(verticalSeparator_col, k), lty=_nth(verticalSeparator_lty, k), lwd=_nth(verticalSeparator_lwd, k))
        e, i = _nth(verticalSeparator_ext, k), max(c, 1)
        y = y0 + out * (offx[i] + down)
        _lines!(p, [x, x], [ymin, ymax]; style...)
        _lines!(p, [x, x, x + e * lean[i]], [y0, y, y + out * e * rise[i]]; style..., xpd=true)
    end
    for (k, r) in separators(horizontalSeparator_y, horizontalSeparator_interval, rows, nr, "horizontalSeparator_y")
        y = r > 0 ? P.yBot[length(rows) - r + 1] : P.yTop[end]
        e = _nth(horizontalSeparator_ext, k)
        a, b = atRight ? (xmin, xmax + e * margin(4) * ix) : (xmin - e * margin(2) * ix, xmax)
        _lines!(p, [a, b], [y, y]; col=_nth(horizontalSeparator_col, k), lty=_nth(horizontalSeparator_lty, k), lwd=_nth(horizontalSeparator_lwd, k), xpd=true)
    end

    if textMatrix !== nothing
        T = textMatrix isa AbstractMatrix ? textMatrix : length(textMatrix) == nr * nc ? reshape(textMatrix, nr, nc) : textMatrix
        size(T) == (nr, nc) || throw(ArgumentError("textMatrix was given, but has dimensions incompatible with Matrix."))
        for r in eachindex(rows), c in eachindex(cols)
            t = T[rows[r], cols[c]]
            _ismiss(t) || _text!(p, P.xMid[c], P.yMid[r], _r_string(t); xpd=true, cex=something(cex_text, p.cex), adj=textAdj)
        end
    end
    p.value = P
    p
end

"""
    labeledHeatmap_multiPage(Matrix, xLabels, yLabels=nothing; rowsPerPage=nothing, maxRowsPerPage=20, colsPerPage=nothing,
                             maxColsPerPage=10, addPageNumberToMain=true, zlim=nothing, signed=true, main="", kwargs...)

[`labeledHeatmap`](@ref) of a large matrix over several plots with one color scale. `rowsPerPage` and `colsPerPage` list the rows and columns of
each; by default they are divided evenly. `value` holds the positions for each plot.
"""
function labeledHeatmap_multiPage(Matrix::AbstractMatrix{<:Real}, xLabels::AbstractVector, yLabels=nothing; rowsPerPage=nothing,
                                  maxRowsPerPage::Integer=20, colsPerPage=nothing, maxColsPerPage::Integer=10, addPageNumberToMain::Bool=true,
                                  zlim=nothing, signed::Bool=true, main="", canvas=nothing, kwargs...)
    nr, nc = size(Matrix)
    rowsPerPage = something(rowsPerPage, allocateJobs(nr, cld(nr, maxRowsPerPage)))
    colsPerPage = something(colsPerPage, allocateJobs(nc, cld(nc, maxColsPerPage)))
    zlim === nothing && (zlim = _finite_range(Matrix); signed && (zlim = (-1, 1) .* maximum(abs, zlim)))
    p = _canvas(canvas)
    n = length(rowsPerPage) * length(colsPerPage)
    p.value = map(enumerate((r, c) for c in colsPerPage for r in rowsPerPage)) do (k, (r, c))
        labeledHeatmap(Matrix, xLabels, yLabels; zlim, main=addPageNumberToMain && n > 1 ? "$main(page $k)" : main, showRows=r, showCols=c, canvas=p,
                       kwargs...).value
    end
    p
end

"""
    labeledBarplot(Matrix, labels; colorLabels=false, colored=true, setStdMargins=true, stdErrors=nothing, cex_lab=1,
                   xLabelsAngle=45, main="", ylim=nothing, canvas=nothing) -> WGCNAPlot

Bars (stacked for a matrix) for labels such as `"MEblue"`, in the color each names. `colorLabels` shows color labels as blocks of color instead of
text. `value` holds the middle of each bar. Unlike R, `labels` need no color if `colored=false`.
"""
function labeledBarplot(Matrix::AbstractVecOrMat{<:Real}, labels::AbstractVector; colorLabels::Bool=false, colored::Bool=true,
                        setStdMargins::Bool=true, stdErrors=nothing, cex_lab=nothing, xLabelsAngle::Real=45, canvas=nothing, kwargs...)
    p = _canvas(canvas)
    setStdMargins && (p.mar = (3, 3, 2, 2) .+ 0.2)
    labels = string.(labels)
    n = Matrix isa AbstractVector ? length(Matrix) : size(Matrix, 2)
    length(labels) == n || throw(ArgumentError("'labels' must have one entry for each bar."))
    names = _strip2.(labels)
    valid = _is_color.(names)
    mid = _barplot!(p, Matrix; col=colored ? ifelse.(valid, names, "grey") : "grey", axes=false, kwargs...)
    stdErrors === nothing || _error_bars!(p, Matrix isa AbstractVector ? Matrix : vec(sum(Matrix; dims=1)), 1.96 .* stdErrors; two_side=true)
    x1, x2, y1, y2 = p.usr
    space = n > 1 ? (mid[end] - mid[1]) / (n - 1) : x2 - x1
    text(at, y, s) = _text!(p, at, y, s; adj=1, srt=xLabelsAngle, cex=something(cex_lab, 1), xpd=true)
    if colorLabels
        any(.!valid) && text(mid[.!valid], y1 - 0.02, labels[.!valid])
        top = y1 - (y2 - y1) / 30
        any(valid) && _rects!(p, mid[valid] .- space / 2.1, top - 2 / 2.1 * (y2 - y1) / n, mid[valid] .+ space / 2.1, top; col=names[valid], border=names[valid], xpd=true)
    else
        text([(i - 0.5) * space for i in 1:n], y1 - 0.02 * (y2 - y1), labels)
    end
    _axis!(p, 2)
    p.value = mid
    p
end

# A tree in the plot region of a heatmap, along its rows (`horiz`) or columns. `hang === nothing` puts the leaves at 0.
function _tree_beside!(p, hc, order; horiz::Bool, hang)
    n, h = length(order), hc.height
    top, low = maximum(h), minimum(h)
    drop = hang === nothing ? 0.0 : hang * (top - low)
    base = hang === nothing ? 0.0 : low - drop
    across = hang === nothing ? (0.5, n + 0.5) : (n + 1) / 2 .+ (-0.5, 0.5) .* (n / 1.08)
    extend = hang !== nothing
    horiz ? _plot!(p, Float64[], Float64[]; type="n", xlim=(top, base), ylim=across, axes=false, yextend=extend) :
            _plot!(p, Float64[], Float64[]; type="n", xlim=across, ylim=(base, top), axes=false, xextend=extend)
    leaf, x = invperm(order), zeros(n - 1)
    for s in 1:(n - 1)
        node(k) = k < 0 ? (Float64(leaf[-k]), hang === nothing ? 0.0 : h[s] - drop) : (x[k], h[k])
        (a, ya), (b, yb) = node(hc.merge[s, 1]), node(hc.merge[s, 2])
        x[s] = (a + b) / 2
        u, v = [a, a, b, b], [ya, h[s], h[s], yb]
        horiz ? _lines!(p, v, u) : _lines!(p, u, v)
    end
    p
end

"""
    TOMplot(dissim, dendro, Colors=nothing, ColorsLeft=Colors; terrainColors=false, setLayout=true, main=nothing,
            col=nothing, zlim=nothing, canvas=nothing) -> WGCNAPlot

A heatmap of a dissimilarity in the order of the tree `dendro`, with the tree and the module colors above and to the left.

Complexity: O(n^2) for `n` genes; the drawing holds 4 bytes for each pair.
"""
function TOMplot(dissim::AbstractMatrix{<:Real}, dendro::HclustResult, Colors=nothing, ColorsLeft=Colors; terrainColors::Bool=false,
                 setLayout::Bool=true, main=nothing, col=nothing, zlim=nothing, margins=(1.2, 1.2), canvas=nothing)
    n = size(dissim, 1)
    top = something(Colors, fill("white", n))
    left = something(ColorsLeft, top)
    p = _canvas(canvas)
    if length(top) < 2
        @warn "You have only 1 or 2 genes in TOMplot. No plot will be produced"
        return p
    end
    length(top) == length(left) || throw(ArgumentError("number of (top) color labels does not equal number of left color labels."))
    n == size(dissim, 2) == length(top) == length(dendro.order) || throw(ArgumentError("number of color labels does not equal number of nodes in dissim."))
    # Heights only move by a constant and a factor, which the axes undo.
    order = dendro.order
    setLayout && _layout!(p, [0 0 5; 0 0 2; 4 1 3]; widths=[1, 0.2, 4], heights=[main === nothing ? 1.0 : 1.5, 0.2, 4], respect=true)
    low, right = margins
    p.mar = (low, 0, 0, 0.5)
    _image!(p, [0.0], _seq(0, 1, n), reshape(1.0:n, 1, n); col=_r_colors(left[reverse(order)]), axes=false)
    p.mar = (0.5, 0, 0, right)
    _image!(p, _seq(0, 1, n), [0.0], reshape(1.0:n, n, 1); col=_r_colors(top[order]), axes=false)
    p.mar = (low, 0, 0, right)
    _image!(p, 1.0:n, 1.0:n, permutedims(view(dissim, reverse(order), order)); col=something(col, terrainColors ? _terrain_colors(100) : _IMAGE_COLORS),
            zlim, axes=false)
    p.mar = (low, 0, 0, 0)
    _tree_beside!(p, dendro, reverse(order); horiz=true, hang=0.1)
    p.mar = (0, 0, main === nothing ? 0 : 1.8, right)
    _tree_beside!(p, dendro, order; horiz=false, hang=0.1)
    main === nothing || _title!(p; main, cex_main=1.44)
    p.value = order
    p
end
_r_colors(v) = _r_string.(v)

"""
    plotNetworkHeatmap(datExpr, plotGenes; geneNames, weights=nothing, useTOM=true, power=6, networkType="unsigned",
                       main="Heatmap of the network", canvas=nothing) -> WGCNAPlot

A heatmap of the network between the genes `plotGenes`, names among `geneNames` (which defaults to column numbers), with
their tree. It shows 1 - TOM, or 1 - adjacency with `useTOM=false`. `value` holds the genes in the order drawn.
"""
function plotNetworkHeatmap(datExpr::AbstractMatrix{<:Real}, plotGenes::AbstractVector; geneNames=1:size(datExpr, 2), weights=nothing,
                            useTOM::Bool=true, power::Real=6, networkType::AbstractString="unsigned", main="Heatmap of the network", canvas=nothing)
    length(geneNames) == size(datExpr, 2) || throw(ArgumentError("'geneNames' needs one entry per column of 'datExpr'."))
    found = [findfirst(==(g), geneNames) for g in plotGenes]
    genes = Int[i for i in found if i !== nothing]
    names = string.(geneNames[genes])
    length(genes) == length(plotGenes) || @warn "Not all gene names were recognized. Only the following genes were recognized: $(join(names, ", "))"
    p = _canvas(canvas)
    if length(genes) < 3
        @warn "Since you have fewer than 3 genes, the network will not be visualized. Please input more genes."
        p.value = names
        return p
    end
    w = weights === nothing ? (;) : (; weights=Matrix{Float64}(weights[:, genes]))
    A = adjacency(Matrix{Float64}(datExpr[:, genes]); power, type=networkType, w...)
    D = 1 .- (useTOM ? TOMsimilarity(A) : A)
    for i in axes(D, 1)
        D[i, i] = 0.0
    end
    hc = hclust(D; method="average")
    for i in axes(D, 1)
        D[i, i] = NaN
    end
    n, order = length(genes), hc.order
    _layout!(p, [0 3; 2 1]; widths=[1, 4], heights=[1.2, 4], respect=true)
    cex = 0.2 + 1 / log10(n)
    p.mar = (5, 0, 0, 5)
    _image!(p, 1.0:n, 1.0:n, permutedims(D[reverse(order), order]); axes=false)
    _axis!(p, 1; at=1:n, labels=names[order], tick=false, las=2, line=-0.5, cex)
    _axis!(p, 4; at=1:n, labels=names[reverse(order)], tick=false, las=2, line=-0.5, cex)
    p.mar = (5, 0, 0, 0)
    _tree_beside!(p, hc, reverse(order); horiz=true, hang=nothing)
    p.mar = (0, 0, 1, 5)
    _tree_beside!(p, hc, order; horiz=false, hang=nothing)
    isempty(main) || _title!(p; main, cex_main=1.8, xpd=nothing)
    p.value = names[order]
    p
end

# An image without axes but with a name for each row and column, as plotCor and plotMat draw.
function _red_green_image!(p, Z; nrgcols, title, zlim, xnames, ynames, xcols, ycols)
    nx, ny = size(Z)
    _image!(p, 1.0:nx, 1.0:ny, Z; col=rgcolors_func(nrgcols), axes=false, zlim)
    for (side, names, cols, at) in ((2, ynames, ycols, ny:-1:1), (3, xnames, xcols, 1:nx))
        if names === false
            _axis!(p, side; at, labels=[], las=2)
            continue
        end
        length(names) == length(at) || throw(ArgumentError("one label is needed for each row and column."))
        cols = cols isa AbstractVector ? cols : [cols]
        length(cols) in (1, length(at)) || throw(ArgumentError("give one color for all labels, or one for each."))
        for c in unique(cols)
            k = length(cols) == 1 ? eachindex(at) : findall(isequal(c), cols)
            _axis!(p, side; at=at[k], labels=string.(names[k]), las=2, cex=0.6, col=c)
        end
    end
    _margin_text!(p, title, 3, 3, (p.plt[1] + p.plt[2]) / 2)
    _box!(p)
end

"""
    plotCor(x; new=false, nrgcols=50, labels=false, labcols=1, title="", zlim=nothing, canvas=nothing) -> WGCNAPlot

A red (high) and green (low) image of a correlation matrix, or with `new` of the correlations between the columns of `x`.
`labels` name the columns in the colors `labcols`.
"""
function plotCor(x::AbstractMatrix{<:Real}; new::Bool=false, nrgcols::Integer=50, labels=false, labcols=1, title="", zlim=nothing, canvas=nothing)
    p = _canvas(canvas)
    C = new ? _cor(Matrix{Float64}(x)) : Matrix{Float64}(x)
    size(C, 1) == size(C, 2) || throw(ArgumentError("'x' must be a correlation matrix unless 'new' is true."))
    _red_green_image!(p, reverse(C; dims=2); nrgcols, title, zlim, xnames=labels, ynames=labels, xcols=labcols, ycols=labcols)
    p
end

"""
    plotMat(x; nrgcols=50, rlabels=false, clabels=false, rcols=1, ccols=1, title="", zlim=nothing, canvas=nothing) -> WGCNAPlot

A red (high) and green (low) image of a matrix, with optional names of rows and columns in the colors `rcols` and `ccols`.
"""
function plotMat(x::AbstractMatrix{<:Real}; nrgcols::Integer=50, rlabels=false, clabels=false, rcols=1, ccols=1, title="", zlim=nothing, canvas=nothing)
    p = _canvas(canvas)
    _red_green_image!(p, permutedims(reverse(Matrix{Float64}(x); dims=1)); nrgcols, title, zlim, xnames=clabels, ynames=rlabels, xcols=ccols, ycols=rcols)
    p
end

# Eigengenes ---------------------------------------------------------------------------------------

"""
    plotMEpairs(datME, y=nothing; names=nothing, main="Relationship between module eigengenes", clusterMEs=true, canvas=nothing) -> WGCNAPlot

Module eigengenes, and a trait `y` first if given, against each other: scatter plots with a smooth line above the diagonal,
absolute correlations below it, histograms on it. `clusterMEs` puts similar eigengenes next to each other. `value` holds the names in
the order drawn. Missing values are left out of the correlations, where R fails.
"""
function plotMEpairs(datME, y=nothing; names=nothing, main="Relationship between module eigengenes", clusterMEs::Bool=true, canvas=nothing)
    E, given = datME isa ModuleEigengenes ? _me_table(datME) : (_colmat(datME), nothing)
    X = Matrix{Float64}(E)
    k = size(X, 2)
    names = string.(something(names, given, ["ME$i" for i in 1:k]))
    length(names) == k || throw(ArgumentError("'names' needs one entry for each eigengene."))
    p = _canvas(canvas)
    if k == 1 && y === nothing
        breaks, counts = _histogram(X[:, 1])
        _plot!(p, Float64[], Float64[]; type="n", xlim=extrema(breaks), ylim=(0, maximum(counts)), frame=false, main="Histogram of $(names[1])",
               xlab=names[1], ylab="Frequency")
        _rects!(p, breaks[1:(end - 1)], 0.0, breaks[2:end], counts; col="lightgray")
        p.value = names
        return p
    end
    if clusterMEs && k > 1 && size(X, 1) > 1
        o = hclust(permutedims((1 .- _cor(X)) ./ 2); method="average").order
        X, names = X[:, o], names[o]
    end
    if y !== nothing
        length(y) == size(X, 1) || throw(ArgumentError("The length of the outcome vector 'y' does not match the number of rows of 'datME'."))
        X, names = [_floats(y) X], ["y"; names]
    end
    n = size(X, 2)
    p.cex = _grid_cex(n, n)
    u = _LINE * p.cex                               # outer margins of 4 lines, 6 at the top
    w, h = (p.width - 8u) / n, (p.height - 10u) / n
    p.figures = [(4u + (j - 1) * w, 4u + j * w, 4u + (n - i) * h, 4u + (n - i + 1) * h) for j in 1:n for i in 1:n]
    _restart!(p)
    old, p.mar = p.mar, (0.5, 0.5, 0.5, 0.5)
    cex_name = 0.0
    for j in 1:n, i in 1:n
        a, b = X[:, j], X[:, i]
        _plot!(p, a, b; type="n", axes=false)
        _box!(p)
        i == 1 && iseven(j) && _axis!(p, 3)
        i == n && isodd(j) && _axis!(p, 1)
        j == 1 && iseven(i) && _axis!(p, 2)
        j == n && isodd(i) && _axis!(p, 4)
        if i == j
            usr = p.usr
            p.usr = (usr[1], usr[2], 0.0, 1.5)
            breaks, counts = _histogram(a)
            _rects!(p, breaks[1:(end - 1)], 0.0, breaks[2:end], counts ./ maximum(counts); col="cyan")
            p.usr = (0.0, 1.0, 0.0, 1.0)
            cex_name == 0 && (cex_name = max(0.8, min(2.0, 0.9 / maximum(s -> _strwidth(p, s), names))))
            _text!(p, 0.5, 0.5 + 1 / 3, names[i]; cex=cex_name)
        elseif i < j
            _points!(p, a, b)
            ok = isfinite.(a) .& isfinite.(b)
            _lines!(p, _lowess(a[ok], b[ok])...; col=2)
        else
            p.usr = (0.0, 1.0, 0.0, 1.0)
            r = abs(only(_cor(_colmat(a), _colmat(b))))
            if isnan(r)
                _text!(p, 0.5, 0.5, "NA")
            else
                size_ = max(r, 0.2)
                _text!(p, 0.5, 0.5, @sprintf("%.2f", round(r; digits=2)); cex=0.8 / _strwidth(p, @sprintf("%.2f", size_)) * size_)
            end
        end
    end
    isempty(main) || _put_text!(p, p.width / 2, p.height - 6u + 3.2u, main; adj=(0.5, 0.0), cex=1.2 / p.cex, font=2, xpd=nothing)
    p.mar = old
    p.value = names
    p
end

"""
    plotEigengeneNetworks(multiME, setLabels; kwargs...) -> WGCNAPlot

Eigengene networks of one or several sets: their trees, heatmaps of the eigengene adjacencies on the diagonal, how well each two sets agree below it
(heatmap) and above it (mean for each module, `D` for all). `multiME` is a [`MultiData`](@ref) of eigengenes with column names, the result of
[`multiSetMEs`](@ref), a [`ModuleEigengenes`](@ref), or a matrix with `names`.

Options as in R: `letterSubPlots`, `Letters`, `excludeGrey=true`, `greyLabel="grey"`, `plotDendrograms=true`, `plotHeatmaps=true`, `setMargins=true`,
`marDendro`, `marHeatmap`, `colorLabels=true`, `signed=true`, `heatmapColors`, `plotAdjacency=true`, `printAdjacency=false`, `cex_adjacency=0.9`,
`coloredBarplot=true`, `barplotMeans=true`, `barplotErrors=false`, `plotPreservation="standard"` (or `"hyperbolic"`, `"both"`), `zlimPreservation=(0, 1)`,
`printPreservation=false`, `cex_preservation=0.9`. Others go to [`labeledHeatmap`](@ref).

Unlike R, `printPreservation` writes 0.05 as `.05`, not `.5`, and `marDendro` is optional.
"""
function plotEigengeneNetworks(multiME, setLabels; names=nothing, letterSubPlots::Bool=false, Letters=nothing, excludeGrey::Bool=true, greyLabel="grey",
        plotDendrograms::Bool=true, plotHeatmaps::Bool=true, setMargins::Bool=true, marDendro=nothing, marHeatmap=nothing, colorLabels::Bool=true,
        signed::Bool=true, heatmapColors=nothing, plotAdjacency::Bool=true, printAdjacency::Bool=false, cex_adjacency=0.9, coloredBarplot::Bool=true,
        barplotMeans::Bool=true, barplotErrors::Bool=false, plotPreservation="standard", zlimPreservation=(0, 1), printPreservation::Bool=false,
        cex_preservation=0.9, canvas=nothing, kwargs...)
    setLabels = setLabels isa AbstractVector ? setLabels : [setLabels]
    sets = multiME isa MultiData ? [(s.data, get(s.attrs, :colnames, nothing)) for s in multiME] :
           multiME isa AbstractVector{ModuleEigengenes} ? _me_table.(multiME) :
           multiME isa ModuleEigengenes ? [_me_table(multiME)] : [(multiME, names)]
    n = length(sets)
    length(setLabels) == n || throw(ArgumentError("'setLabels' needs one entry for each set."))
    all(s -> s[2] !== nothing, sets) || throw(ArgumentError("the eigengenes need column names."))
    plotDendrograms || plotHeatmaps || throw(ArgumentError("Nothing to plot: neither dendrograms nor heatmaps requested."))
    kind = findfirst(t -> !isempty(plotPreservation) && startswith(t, plotPreservation), ("standard", "hyperbolic", "both"))
    kind === nothing && throw(ArgumentError("Invalid 'plotPreservation'. Available choices are standard, hyperbolic, both."))
    colors = something(heatmapColors, signed ? blueWhiteRed(50) : _heat_colors(30))
    letters = string(something(Letters, join('A':'Z')))
    letter(i) = i <= length(letters) ? letters[i:i] : ""
    grey(s) = _strip2(string(s)) == _r_string(greyLabel)
    if excludeGrey
        sets = [(E[:, .!grey.(m)], m[.!grey.(m)]) for (E, m) in sets]
    end
    C = [_cor(Matrix{Float64}(E)) for (E, _) in sets]
    labels = [string.(m) for (_, m) in sets]
    p = _canvas(canvas)
    cex, old = p.cex, p.mar
    _mfrow!(p, plotDendrograms + n * plotHeatmaps, n)
    p.cex = cex
    if plotDendrograms
        for s in 1:n
            marDendro === nothing || (p.mar = Tuple(marDendro))
            use = findall(!grey, labels[s])
            _plot_tree!(p, hclust(1 .- C[s][use, use]; method="average"); main=letterSubPlots ? "$(letter(s)). $(setLabels[s])" : setLabels[s],
                        ylab="", labels=labels[s][use])
        end
    end
    plotHeatmaps || return (p.mar = old; p.value = C; p)
    for i in 1:n, j in 1:n
        lead(t) = letterSubPlots ? letter(i * n + j) * ".   " * t : " " * t
        setMargins && (p.mar = marHeatmap !== nothing ? Tuple(marHeatmap) : (colorLabels ? (1, 2, 3, 4) : (6, 7, 3, 5)) .+ 0.2)
        common = (; colorLabels, setStdMargins=false, canvas=p, kwargs...)
        if i == j
            A = !signed ? abs.(C[i]) : plotAdjacency ? (1 .+ C[i]) ./ 2 : C[i]
            shown = signed && plotAdjacency ? A : C[i]              # an unsigned network prints its correlations
            text = printAdjacency ? _sig2.(shown) .* " \n " .* _r_string.(_r_signif.(corPvalueFisher.(clamp.(C[i], -1, 1), size(sets[i][1], 1)), 1)) : nothing
            labeledHeatmap(A, labels[j]; main=lead(setLabels[j]), zlim=(signed && !plotAdjacency ? -1 : 0, 1), colors, textMatrix=text,
                           cex_text=cex_adjacency, common...)
            continue
        end
        size(C[i]) == size(C[j]) || throw(ArgumentError("all sets need the same eigengenes."))
        plain, hyper = (C[j] .- C[i]) ./ 2, tanh.((C[j] .- C[i]) ./ (abs.(C[j]) .+ abs.(C[i])) .^ 2)
        if i > j
            D = kind == 1 ? plain : kind == 2 ? hyper : [a < b ? hyper[a, b] : plain[a, b] for a in axes(plain, 1), b in axes(plain, 2)]
            D = 1 .- abs.(D)
            title = lead(("Preservation", "Hyperbolic preservation", "Hyperbolic preservation (UT)\nStandard preservation (LT)")[kind])
            text = printPreservation ? [v == 1 ? "1" : "." * lpad(trunc(Int, 100v), 2, '0') for v in D] : nothing
            any(v -> v < zlimPreservation[1] || v > zlimPreservation[2], D) && @warn "plotEigengeneNetworks: Correlation preservation data out of zlim range."
            labeledHeatmap(D, labels[j]; main=title, zlim=zlimPreservation, colors=signed ? colors[max(length(colors) ÷ 2, 1):end] : colors, textMatrix=text,
                           cex_text=cex_preservation, common...)
        else
            D = 1 .- abs.(kind == 2 ? hyper : plain)
            k = size(D, 1)
            foreach(a -> D[a, a] = 0.0, 1:k)
            upper = [D[a, b] for b in 1:k for a in 1:(b - 1)]
            bars = (; colorLabels, colored=coloredBarplot, setStdMargins=false, canvas=p)
            if barplotMeans
                m = vec(sum(D; dims=1)) ./ (k - 1)
                e = barplotErrors ? sqrt.((vec(sum(abs2, D; dims=1)) ./ (k - 1) .- m .^ 2) ./ (k - 2)) : nothing
                labeledBarplot(m, labels[j]; main=lead("D= $(_sig2(mean(upper)))"), ylim=(0, 1), stdErrors=e, bars...)
            else
                labeledBarplot(D, labels[j]; main=lead("$(kind == 2 ? "Hyperbolic:" : "Preservation:") sum =  $(_r_string(_r_signif(sum(upper), 3)))"),
                               ylim=(0, k), bars...)
            end
        end
    end
    p.mar = old
    p.value = C
    p
end

"""
    interpolationPlots(mp; setNames=nothing, canvas=nothing) -> WGCNAPlot

How well the interpolation of [`modulePreservation`](@ref) with `useInterpolation=true` fits its permutations. `mp` is its result.
For each two sets and each statistic, a page for the mean and one for the standard deviation shows the values for the artificial
modules with the fitted curve, and the fitted against the observed values. R has an option for these plots, but never reaches them.
"""
function interpolationPlots(mp; setNames=nothing, canvas=nothing)
    details = mp.permutationDetails
    any(details.interpolationUsed) || throw(ArgumentError("no comparison in 'mp' used interpolation."))
    p = _canvas(something(canvas, WGCNAPlot(12, 6)))
    _mfrow!(p, 1, 2)
    p.mar = (5, 5, 4, 1)
    for i in axes(details.interpolationUsed, 2), t in axes(details.interpolationUsed, 1)
        details.interpolationUsed[t, i] || continue
        Q = details.permutedStatistics[i][t]
        rows = findall(m -> something(tryparse(Int, m), 0) > 0, Q.modules)      # neither grey nor gold
        size_ = log.(Q.moduleSizes[rows])
        order = sortperm(size_)
        pair = setNames === nothing ? "reference $i vs test $t" : "$(setNames[i]) vs $(setNames[t])"
        for s in 1:_N_REG
            V = [_nn(Q.regStats[r, s, :]) for r in rows]
            m, sd = _mean_narm.(V), _sd_narm.(V)
            (any(isnan, m) || any(isnan, sd)) && continue
            name = string(Q.statNames[s])
            _LOG_MEAN[s] && (m = log.(max.(m, 1e-5)))
            for (what, v, df, e) in (("mean", m, _DF_MEAN[s], sd ./ sqrt(size(Q.regStats, 3))), ("SD", log.(max.(sd, 1e-10)), 2, nothing))
                length(unique(v)) > 1 || continue
                fitted = _natural_spline_fit(size_, v, df).(size_)
                logged = what == "SD" || _LOG_MEAN[s] ? "log " : ""
                common = (; canvas=p, cex_axis=1, cex_lab=1, cex_main=1.2, main="$what $name\n$pair\n")
                limits = e === nothing ? (;) : (; ylim=_finite_range(v .- e, v .+ e))
                verboseScatterplot(size_, v; xlab="Log module size", ylab="$(logged)permutation $what", common..., limits...)
                e === nothing || _segments!(p, size_, v .- e, size_, v .+ e)
                _lines!(p, size_[order], fitted[order]; col="red")
                verboseScatterplot(v, fitted; xlab="Observed $(logged)permutation $what", ylab="Predicted $(logged)permutation $what", common...)
                _abline!(p, 0, 1; col="green")
            end
        end
    end
    p
end
