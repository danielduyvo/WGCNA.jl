# The part of R's base graphics that WGCNA's plots use. Functions here turn R-style calls into
# shapes with positions on the page, in points (1/72 inch) from the lower left corner, following
# R's rules for margins, axes and text. Nothing here draws; ext/WGCNAMakieExt.jl does.

const _DATA_DIR = joinpath(@__DIR__, "..", "data")
_data_rows(file) = (path = joinpath(_DATA_DIR, file); include_dependency(path);
                    [split(l, '\t') for l in eachline(path) if !startswith(l, "#")])

const _R_COLORS = Dict{String,String}(String(n) => String(h) for (n, h) in _data_rows("rcolors.tsv"))
const _R_PALETTE = ["#000000", "#DF536B", "#61D04F", "#2297E6", "#28E2E5", "#CD0BBC", "#F5C710", "#9E9E9E"]

# Character code => (width, ascent, descent, the same in bold), in thousandths of the font size.
const _HELVETICA = Dict{Char,NTuple{6,Int}}(Char(parse(Int, r[1])) => Tuple(parse.(Int, r[2:7])) for r in _data_rows("helvetica.tsv"))
const _NO_METRIC = (556, 718, 0, 556, 718, 0)

_hex(v) = uppercase(string(floor(Int, 255v + 0.5), base=16, pad=2))
_rgb(r, g, b) = string("#", _hex(r), _hex(g), _hex(b))

function _hsv(h, s, v)
    i, f = floor(Int, 6h), 6h - floor(6h)
    p, q, t = v * (1 - s), v * (1 - s * f), v * (1 - s * (1 - f))
    _rgb(((v, t, p), (q, v, p), (p, v, t), (p, q, v), (t, p, v), (v, p, q))[mod(i, 6) + 1]...)
end

"""
A color as `"#RRGGBB"` or `"transparent"`, from anything R accepts: a name of `colors()`, a hex
string, or a number, which counts through the palette (0 is transparent).
"""
function _color(c)
    (c === nothing || _ismiss(c)) && return "transparent"
    c isa Real && return c == 0 ? "transparent" : _R_PALETTE[mod1(Int(c), length(_R_PALETTE))]
    s = string(c)
    s in ("transparent", "NA") && return "transparent"
    startswith(s, "#") && return length(s) == 9 && endswith(s, "00") ? "transparent" : uppercase(s)
    haskey(_R_COLORS, s) && return _R_COLORS[s]
    k = tryparse(Int, s)
    k === nothing && throw(ArgumentError("unknown color \"$s\"."))
    _color(k)
end
_is_color(s) = haskey(_R_COLORS, s)

"""
One drawn item: `kind` is `:lines`, `:rect` (two corners), `:polygon`, `:text`, `:point` or
`:cells` (a grid of colors between the edges `x` and `y`, `cells` indexing `palette`; 0 is empty).
Positions, sizes and line widths are in points. Text starts on its baseline, shifted left by
`hadj` times its width. `clip` is the visible part of the page (left, right, bottom, top).
"""
Base.@kwdef struct PlotShape
    kind::Symbol
    x::Vector{Float64}
    y::Vector{Float64}
    col::String = "transparent"
    fill::String = "transparent"
    lwd::Float64 = 0.75
    lty::String = "solid"
    label::String = ""
    size::Float64 = 12.0
    angle::Float64 = 0.0
    hadj::Float64 = 0.0
    bold::Bool = false
    pch::Any = 1
    cells::Matrix{Int32} = Matrix{Int32}(undef, 0, 0)
    palette::Vector{String} = String[]
    clip::NTuple{4,Float64}
end

const _Box = NTuple{4,Float64}          # left, right, bottom, top

"""
    WGCNAPlot(width=7, height=7; mfrow=(1, 1), mar=(5.1, 4.1, 4.1, 2.1), cex=nothing)

A page to plot on, in inches. Every plotting function makes one unless given one as `canvas`,
and returns it. `mfrow` places successive plots in a grid by rows, `mar` holds the margins
(bottom, left, top, right) in lines of text, and `cex` scales text; it defaults to R's choice for the grid.

The result can be shown, once CairoMakie or GLMakie is loaded, with [`plotFigure`](@ref) or by itself in a notebook,
and saved with [`savePlot`](@ref). `value` holds what the R function returns, and `pages` the shapes drawn on each page.
"""
mutable struct WGCNAPlot
    width::Float64                      # points, as all lengths below
    height::Float64
    pages::Vector{Vector{PlotShape}}
    value::Any
    cex::Float64
    mar::_Box                           # bottom, left, top, right, in lines
    figures::Vector{_Box}               # one per plot on a page
    current::Int                        # index in `figures`; 0 before the first plot
    fig::_Box
    plt::_Box
    usr::_Box                           # user coordinates at the edges of `plt`
    xaxp::NTuple{3,Float64}             # first tick, last tick, intervals
    yaxp::NTuple{3,Float64}
end

function WGCNAPlot(width::Real=7, height::Real=7; mfrow=(1, 1), mar=(5.1, 4.1, 4.1, 2.1), cex=nothing)
    width > 0 && height > 0 || throw(ArgumentError("a plot needs a positive width and height."))
    w, h = 72.0width, 72.0height
    p = WGCNAPlot(w, h, [PlotShape[]], nothing, 1.0, mar, [(0.0, w, 0.0, h)], 0, (0.0, w, 0.0, h),
                  (0.0, w, 0.0, h), (0.0, 1.0, 0.0, 1.0), (0.0, 1.0, 5.0), (0.0, 1.0, 5.0))
    _mfrow!(p, mfrow...)
    cex === nothing || (p.cex = cex)
    _mar!(p, mar)
end

Base.show(io::IO, p::WGCNAPlot) =
    print(io, "WGCNAPlot(", p.width / 72, " x ", p.height / 72, " in, ", length(p.pages), " page", length(p.pages) == 1 ? "" : "s", ")")

_canvas(p::WGCNAPlot) = p
_canvas(::Nothing) = WGCNAPlot()

const _LINE = 14.4                      # height of a margin line at cex 1

# Layout ------------------------------------------------------------------------------------------

function _mar!(p::WGCNAPlot, mar)
    p.mar = Float64.(Tuple(mar))
    _set_plt!(p)
end
function _set_plt!(p)
    m, (l, r, b, t), u = p.mar, p.fig, _LINE * p.cex
    p.plt = (l + m[2] * u, r - m[4] * u, b + m[1] * u, t - m[3] * u)
    p
end

_grid_cex(nr, nc) = nr > 2 || nc > 2 ? 0.66 : nr == 2 && nc == 2 ? 0.83 : 1.0

function _mfrow!(p::WGCNAPlot, nr::Integer, nc::Integer)
    _layout!(p, permutedims(reshape(1:(nr * nc), nc, nr)))
end

"R's `layout()`: `mat` numbers the plots; `respect` keeps the proportions of widths to heights."
function _layout!(p::WGCNAPlot, mat::AbstractMatrix{<:Integer}; widths=ones(size(mat, 2)), heights=ones(size(mat, 1)), respect::Bool=false)
    sx, sy = p.width / sum(widths), p.height / sum(heights)
    respect && (sx = sy = min(sx, sy))
    w, h = widths .* sx, heights .* sy
    x = (p.width - sum(w)) / 2 .+ [0; cumsum(w)]
    y = (p.height + sum(h)) / 2 .- [0; cumsum(h)]
    p.figures = map(1:maximum(mat)) do k
        c = findall(==(k), mat)
        (x[minimum(i[2] for i in c)], x[maximum(i[2] for i in c) + 1], y[maximum(i[1] for i in c) + 1], y[minimum(i[1] for i in c)])
    end
    _restart!(p)
    p.cex = _grid_cex(size(mat)...)
    p
end

# The next plot is the first of the layout, on a new page unless the current one is empty.
_restart!(p) = (p.current = isempty(p.pages[end]) ? 0 : length(p.figures); p)

"Move to the next plot of the layout, on a new page if the current one is full."
function _new!(p::WGCNAPlot)
    if p.current >= length(p.figures)
        p.current = 0
        push!(p.pages, PlotShape[])
    end
    p.current += 1
    p.fig = p.figures[p.current]
    _set_plt!(p)
    p.plt[1] < p.plt[2] && p.plt[3] < p.plt[4] || throw(ArgumentError("figure margins too large for the plot; use a larger canvas."))
    p.usr = (0.0, 1.0, 0.0, 1.0)
    p.xaxp = p.yaxp = (0.0, 1.0, 5.0)
    p
end

# Limits and ticks of one axis; `extend` adds 4% at both ends.
function _scale_axis(lim, extend::Bool)
    lo, hi = Float64.(Tuple(lim))
    isfinite(lo) && isfinite(hi) || throw(ArgumentError("plot limits must be finite."))
    top = max(abs(lo), abs(hi))
    if top == 0
        lo, hi = -1.0, 1.0
    elseif abs(hi - lo) < top * 16 * eps()
        top *= lo == hi ? 0.4 : 0.01
        lo, hi = lo - top, hi + top
    end
    if extend
        d = 0.04 * (hi - lo)
        lo, hi = lo - d, hi + d
    end
    (lo, hi), _axis_pretty(min(lo, hi), max(lo, hi), lo > hi)
end
function _axis_pretty(lo, hi, reversed=false)
    _, _, n, unit, ns, nu = R_pretty(lo, hi, 5, 1, 0.25, 0.8, 1.7, 1.125, 2, 0)
    fuzz = 1e-10 * unit
    if nu >= ns + 1
        k = 0
        ns * unit < lo - fuzz && (ns += 1; k += 1)
        nu > ns + 1 && nu * unit > hi + fuzz && (nu -= 1; k += 1)
        k > 0 && (n = nu - ns)
    end
    reversed ? (nu * unit, ns * unit, Float64(n)) : (ns * unit, nu * unit, Float64(n))
end

"R's `plot.window()`."
function _window!(p::WGCNAPlot, xlim, ylim; xextend::Bool=true, yextend::Bool=true)
    (x1, x2), p.xaxp = _scale_axis(xlim, xextend)
    (y1, y2), p.yaxp = _scale_axis(ylim, yextend)
    p.usr = (x1, x2, y1, y2)
    p
end

_px(p, x) = p.plt[1] + (x - p.usr[1]) / (p.usr[2] - p.usr[1]) * (p.plt[2] - p.plt[1])
_py(p, y) = p.plt[3] + (y - p.usr[3]) / (p.usr[4] - p.usr[3]) * (p.plt[4] - p.plt[3])
_pin(p) = ((p.plt[2] - p.plt[1]) / 72, (p.plt[4] - p.plt[3]) / 72)
# User units per inch, and the size of a character in user units (R's par("cxy")).
_per_inch(p) = ((p.usr[2] - p.usr[1]) / _pin(p)[1], (p.usr[4] - p.usr[3]) / _pin(p)[2])
_cxy(p) = (0.15, 0.2) .* p.cex .* _per_inch(p)

# Text --------------------------------------------------------------------------------------------

_point_size(cex) = floor(12cex + 0.5)   # R's PDF device uses whole sizes
_metric(c) = get(_HELVETICA, c, _NO_METRIC)
_line_width(s, size, bold) = sum(c -> _metric(c)[bold ? 4 : 1], s; init=0) * size / 1000
_is_bold(font) = font in (2, 4)

"Width and height of text in inches, in Helvetica at 12 points times `cex` (R's `strwidth`)."
_text_width(s; cex=1, font=1) = maximum(l -> _line_width(l, _point_size(cex), _is_bold(font)), split(string(s), '\n')) / 72
_text_height(s; cex=1) = (count(==('\n'), string(s)) * _LINE * cex + 0.718 * _point_size(cex)) / 72
_strwidth(p, s; cex=1, font=1) = _text_width(s; cex=cex * p.cex, font) * _per_inch(p)[1]
_strheight(p, s; cex=1) = _text_height(s; cex=cex * p.cex) * _per_inch(p)[2]

# Drawing -----------------------------------------------------------------------------------------

# What xpd=FALSE, TRUE and NA (here `nothing`) leave visible.
_clip(p, xpd) = xpd === nothing ? (0.0, p.width, 0.0, p.height) : xpd ? p.fig : p.plt
_draw!(p, xpd; kw...) = (push!(p.pages[end], PlotShape(; clip=_clip(p, xpd), kw...)); p)
_nth(v::AbstractArray, i) = v[mod1(i, length(v))]
_nth(v::Tuple, i) = v[mod1(i, length(v))]
_nth(v, i) = v
_lty(l) = l isa Integer ? ("solid", "dashed", "dotted", "dotdash", "longdash", "twodash")[mod1(l, 6)] : string(l)
_line_style(lwd, lty) = (lwd=0.75 * lwd, lty=_lty(lty))

# Lines break at missing values.
function _lines!(p, x, y; col=1, lwd=1, lty=1, xpd=false)
    start = 0
    for i in 1:(length(x) + 1)
        ok = i <= length(x) && isfinite(x[i]) && isfinite(y[i])
        ok && start == 0 && (start = i)
        if !ok && start > 0
            i - start > 1 && _draw!(p, xpd; kind=:lines, x=_px.(Ref(p), x[start:(i - 1)]), y=_py.(Ref(p), y[start:(i - 1)]),
                                    col=_color(col), _line_style(lwd, lty)...)
            start = 0
        end
    end
    p
end
function _segments!(p, x0, y0, x1, y1; kw...)
    for i in 1:max(length(x0), length(y0), length(x1), length(y1))
        _lines!(p, [_nth(x0, i), _nth(x1, i)], [_nth(y0, i), _nth(y1, i)]; kw...)
    end
    p
end
_abline!(p; h=nothing, v=nothing, kw...) = h !== nothing ? _lines!(p, [p.usr[1], p.usr[2]], [h, h]; kw...) :
                                                           _lines!(p, [v, v], [p.usr[3], p.usr[4]]; kw...)
# The line y = a + b x across the plot region.
_abline!(p, a::Real, b::Real; kw...) = _lines!(p, [p.usr[1], p.usr[2]], a .+ b .* [p.usr[1], p.usr[2]]; kw...)

function _rects!(p, x0, y0, x1, y1; col=nothing, border=1, lwd=1, lty=1, xpd=false)
    for i in 1:max(length(x0), length(y0), length(x1), length(y1))
        x, y = [_nth(x0, i), _nth(x1, i)], [_nth(y0, i), _nth(y1, i)]
        all(isfinite, x) && all(isfinite, y) || continue
        _draw!(p, xpd; kind=:rect, x=_px.(Ref(p), x), y=_py.(Ref(p), y), fill=_color(_nth(col, i)), col=_color(_nth(border, i)),
               _line_style(lwd, lty)...)
    end
    p
end
_polygon!(p, x, y; col=nothing, border=1, lwd=1, lty=1, xpd=false) =
    _draw!(p, xpd; kind=:polygon, x=_px.(Ref(p), x), y=_py.(Ref(p), y), fill=_color(col), col=_color(border), _line_style(lwd, lty)...)

"A grid of colors; `cells[i, j]` indexes `palette` and lies between `x[i]`, `x[i+1]` and `y[j]`, `y[j+1]`."
_cells!(p, x, y, cells::AbstractMatrix{<:Integer}, palette; xpd=false) =
    _draw!(p, xpd; kind=:cells, x=_px.(Ref(p), x), y=_py.(Ref(p), y), cells=Matrix{Int32}(cells), palette=_color.(palette))
function _cells!(p, x, y, colors::AbstractMatrix; kw...)
    palette = unique(vec(colors))
    index = Dict(c => i for (i, c) in enumerate(palette))
    _cells!(p, x, y, [index[c] for c in colors], palette; kw...)
end

function _points!(p, x, y; pch=1, col=1, bg=nothing, cex=1, lwd=1, xpd=false)
    for i in eachindex(x, y)
        isfinite(x[i]) && isfinite(y[i]) || continue
        k = _nth(pch, i)
        c = _color(_nth(col, i))
        fill = !(k isa Integer) ? "transparent" : 15 <= k <= 20 ? c : 21 <= k <= 25 ? _color(_nth(bg, i)) : "transparent"
        _draw!(p, xpd; kind=:point, x=[_px(p, x[i])], y=[_py(p, y[i])], pch=k, col=c, fill, size=7.2 * _nth(cex, i) * p.cex,
               lwd=0.75 * lwd)
    end
    p
end

# Text at a position on the page. `adj[2] === nothing` centers exactly on the letters used.
function _put_text!(p, x, y, label; adj=(0.5, nothing), cex=1, srt=0, col=1, font=1, xpd=false)
    lines = split(string(label), '\n')
    n, size, bold = length(lines), _point_size(cex * p.cex), _is_bold(font)
    s, c = sincosd(srt)
    for (i, l) in enumerate(lines)
        isempty(l) && continue
        up = n == 1 ? 0.0 : ((1 - something(adj[2], 0.5)) * (n - 1) - (i - 1)) * _LINE * cex * p.cex
        down = if adj[2] !== nothing
            adj[2] * 0.718 * size
        elseif n > 1
            0.3333 * 0.718 * size
        else
            m = _metric.(collect(l))
            0.5 * (maximum(k -> k[bold ? 5 : 2], m) - maximum(k -> k[bold ? 6 : 3], m)) * size / 1000
        end
        _draw!(p, xpd; kind=:text, x=[x - (up - down) * s], y=[y + (up - down) * c], label=String(l), size, angle=Float64(srt),
               hadj=adj[1], bold, col=_color(col))
    end
    p
end

"R's `text()`; `adj` is a number, or a pair for both directions."
function _text!(p, x, y, labels; adj=(0.5, nothing), cex=1, srt=0, col=1, font=1, xpd=false)
    labels isa AbstractVector || (labels = [labels])
    a = adj isa Real ? (adj, nothing) : adj
    for i in 1:max(length(x), length(y), length(labels))
        xi, yi, l = _nth(x, i), _nth(y, i), _nth(labels, i)
        (isfinite(xi) && isfinite(yi) && !_ismiss(l)) || continue
        _put_text!(p, _px(p, xi), _py(p, yi), l; adj=a, cex=_nth(cex, i), srt, col=_nth(col, i), font=_nth(font, i), xpd)
    end
    p
end

# Text in a margin, `line` lines from the plot region and at `at` (points) along it. `perpendicular` is R's las=2.
function _margin_text!(p, s, side, line, at; perpendicular::Bool=false, hadj=nothing, vadj=nothing, cex=1, col=1, font=1, xpd=nothing)
    u = _LINE * p.cex
    bias = perpendicular ? 0.0 : side in (1, 4) ? 0.8 : 0.2
    d = (line + bias) * u
    x, y = side == 1 ? (at, p.plt[3] - d) : side == 2 ? (p.plt[1] - d, at) : side == 3 ? (at, p.plt[4] + d) : (p.plt[2] + d, at)
    angle = isodd(side) == perpendicular ? 90 : 0
    h = something(hadj, perpendicular ? (side <= 2 ? 1.0 : 0.0) : 0.5)
    _put_text!(p, x, y, s; adj=(h, something(vadj, perpendicular ? 0.5 : 0.0)), cex, srt=angle, col, font, xpd)
end

# Numbers with a common number of digits, at most 7 significant, as R labels axes.
function _tick_labels(at)
    v = Float64.(at)
    digits = map(v) do a
        a == 0 && return (0, 0, 0)
        m, e = split(@sprintf("%.6e", abs(a)), 'e')
        k, ex = length(rstrip(rstrip(m, '0'), '.')), parse(Int, e)
        sig = k > 1 ? k - 1 : 1
        (max(0, sig - 1 - ex), sig - 1, ex)
    end
    decimals, mantissa = maximum(first, digits), maximum(d -> d[2], digits)
    fixed = Printf.format.(Ref(Printf.Format("%.$(decimals)f")), v)
    sci = map(v) do a
        m, e = split(Printf.format(Printf.Format("%.$(mantissa)e"), a), 'e')
        string(m, "e", e[1], lpad(abs(parse(Int, e)), 2, '0'))
    end
    maximum(length, fixed) <= maximum(length, sci) ? fixed : sci
end

function _axis_ticks(p, side)
    first, last, n = isodd(side) ? p.xaxp : p.yaxp
    r = last - first
    [abs(a) < 1e-10 * abs(r) ? 0.0 : a for a in (first + i / n * r for i in 0:Int(n))]
end

"R's `axis()`. `labels=nothing` shows the numbers, `[]` none."
function _axis!(p, side; at=nothing, labels=nothing, tick::Bool=true, line=0.0, las=0, cex=1, col=1, lwd=1)
    at = at === nothing ? _axis_ticks(p, side) : collect(Float64, at)
    lo, hi = isodd(side) ? minmax(p.usr[1], p.usr[2]) : minmax(p.usr[3], p.usr[4])
    labels === nothing && !isempty(at) && (labels = _tick_labels(at))
    fuzz = 1e-7 * (hi - lo)
    keep = findall(a -> lo - fuzz <= a <= hi + fuzz, at)
    isempty(keep) && return p
    u = _LINE * p.cex
    pos = isodd(side) ? _px.(Ref(p), at) : _py.(Ref(p), at)
    if tick
        edge = side == 1 ? p.plt[3] - line * u : side == 2 ? p.plt[1] - line * u : side == 3 ? p.plt[4] + line * u : p.plt[2] + line * u
        out = edge + (side <= 2 ? -0.5u : 0.5u)
        draw(a, b) = isodd(side) ? _draw!(p, nothing; kind=:lines, x=a, y=b, col="#000000", _line_style(lwd, 1)...) :
                                   _draw!(p, nothing; kind=:lines, x=b, y=a, col="#000000", _line_style(lwd, 1)...)
        ends = clamp.(extrema(pos), extrema(isodd(side) ? p.plt[1:2] : p.plt[3:4])...)
        ends[1] < ends[2] && draw([ends...], [edge, edge])
        foreach(i -> draw([pos[i], pos[i]], [edge, out]), keep)
    end
    isempty(labels) && return p
    across = las == 2 || (las == 1 && !isodd(side))
    size, last = _point_size(cex * p.cex), -Inf
    gap = _line_width("m", size, false) * (across ? 0.25 : 1)
    for i in sort(keep; by=i -> pos[i])
        s = _nth(labels, i)
        _ismiss(s) && continue
        half = across ? 0.718 * size / 2 : _line_width(string(s), size, false) / 2
        pos[i] - half - last < gap && continue      # no room next to the previous label
        _margin_text!(p, string(s), side, line + 1, pos[i]; perpendicular=across, cex, col)
        last = pos[i] + half
    end
    p
end

function _box!(p; col=1)
    l, r, b, t = p.plt
    _draw!(p, nothing; kind=:polygon, x=[l, r, r, l], y=[b, b, t, t], col=_color(col))
end

"R's `title()`."
function _title!(p; main="", sub="", xlab="", ylab="", cex_main=1.2, cex_lab=1, font_main=2, xpd=true)
    mx, my = (p.plt[1] + p.plt[2]) / 2, (p.plt[3] + p.plt[4]) / 2
    isempty(main) || _put_text!(p, mx, p.plt[4] + 0.5 * p.mar[3] * _LINE * p.cex, main; adj=(0.5, 0.5), cex=cex_main, font=font_main, xpd)
    isempty(sub) || _margin_text!(p, sub, 1, 4, mx; xpd=true)
    isempty(xlab) || _margin_text!(p, xlab, 1, 3, mx; cex=cex_lab, xpd=true)
    isempty(ylab) || _margin_text!(p, ylab, 2, 3, my; cex=cex_lab, xpd=true)
    p
end

function _finite_range(v...)
    lo, hi = Inf, -Inf
    for u in v
        a, b = _finite_extrema(u)
        lo, hi = min(lo, a), max(hi, b)
    end
    lo <= hi || throw(ArgumentError("nothing to plot: no finite values."))
    lo, hi
end
function _finite_extrema(u)
    lo, hi = Inf, -Inf
    for a in u
        x = Float64(a)
        isfinite(x) && (lo = min(lo, x); hi = max(hi, x))
    end
    lo, hi
end

"R's `plot()` for points (`type=\"p\"`) or an empty frame (`\"n\"`)."
function _plot!(p, x, y; type="p", xlim=nothing, ylim=nothing, main="", xlab="", ylab="", axes::Bool=true, xaxis::Bool=axes, yaxis::Bool=axes,
                frame::Bool=axes, xextend::Bool=true, yextend::Bool=true, cex=1, cex_axis=1, cex_lab=1, cex_main=1.2, pch=1, col=1, bg=nothing)
    _new!(p)
    _window!(p, (xlim === nothing ? _finite_range(x) : xlim), (ylim === nothing ? _finite_range(y) : ylim); xextend, yextend)
    type == "p" && _points!(p, x, y; pch, col, bg, cex)
    xaxis && _axis!(p, 1; cex=cex_axis)
    yaxis && _axis!(p, 2; cex=cex_axis)
    frame && _box!(p)
    _title!(p; main, xlab, ylab, cex_main, cex_lab)
end

"""
R's `barplot()`; returns the middle of each bar. A matrix is stacked by column, or side by side with `beside`.
"""
function _barplot!(p, height::AbstractVecOrMat; space=nothing, names=String[], beside::Bool=false, horiz::Bool=false, col=nothing, border=1,
                   main="", xlab="", ylab="", xlim=nothing, ylim=nothing, axes::Bool=true, cex_axis=1, cex_names=1, cex_lab=1, cex_main=1.2)
    vector = height isa AbstractVector
    H = vector ? reshape(Float64.(height), :, 1) : Float64.(height)
    nr, nc = size(H)
    beside |= vector
    n = beside ? nr * nc : nc
    gaps = space !== nothing ? fill(space, n) : beside && !vector ? repeat([1.0; zeros(nr - 1)], nc) : fill(0.2, n)
    right = cumsum(gaps .+ 1)
    left, mid = right .- 1, right .- 0.5
    col = something(col, vector ? "grey" : _gray_colors(nr))
    S = beside ? H : [zeros(1, nc); cumsum(H; dims=1)]
    values = _finite_range(-0.01 .* S, S)
    across = (minimum(left), maximum(right))
    _new!(p)
    horiz ? _window!(p, something(xlim, values), something(ylim, across); xextend=false) :
            _window!(p, something(xlim, across), something(ylim, values); yextend=false)
    bar(a, b, i, k) = horiz ? _rects!(p, a, left[i], b, right[i]; col=_nth(col, k), border=_nth(border, k), xpd=true) :
                              _rects!(p, left[i], a, right[i], b; col=_nth(col, k), border=_nth(border, k), xpd=true)
    if beside
        foreach(i -> bar(0.0, H[i], i, i), 1:n)
    else
        foreach(j -> foreach(i -> bar(S[i, j], S[i + 1, j], j, i), 1:nr), 1:nc)
    end
    at = length(names) == n ? mid : isempty(names) ? Float64[] : [sum(mid[(1 + (j - 1) * nr):(j * nr)]) / nr for j in 1:nc]
    isempty(names) || _axis!(p, horiz ? 2 : 1; at, labels=names, tick=false, cex=cex_names)
    _title!(p; main, xlab, ylab, cex_main, cex_lab)
    axes && _axis!(p, horiz ? 1 : 2; cex=cex_axis)
    beside && !vector ? reshape(mid, nr, nc) : mid
end

# Palettes ----------------------------------------------------------------------------------------

_seq(a, b, n) = n == 0 ? Float64[] : n == 1 ? [Float64(a)] : [[a + i * ((b - a) / (n - 1)) for i in 0:(n - 2)]; Float64(b)]
_gray_colors(n) = [_rgb(g, g, g) for g in _seq(0.3^2.2, 0.9^2.2, n) .^ (1 / 2.2)]
function _heat_colors(n)
    j = n ÷ 4
    [[_hsv(h, 1, 1) for h in _seq(0, 1 / 6, n - j)]; [_hsv(1 / 6, s, 1) for s in _seq(1 - 1 / 2j, 1 / 2j, j)]]
end
function _terrain_colors(n)
    k = n ÷ 2
    ramp(h1, h2, s1, s2, v1, v2, m) = _hsv.(_seq(h1, h2, m), _seq(s1, s2, m), _seq(v1, v2, m))
    [ramp(4 / 12, 2 / 12, 1, 1, 0.65, 0.9, k); ramp(2 / 12, 0, 1, 0, 0.9, 0.95, n - k + 1)[2:end]]
end
# The default colors of R's image(): hcl.colors(12, "YlOrRd", rev = TRUE).
const _IMAGE_COLORS = split("#FFFFC8 #FFF4B7 #FBE49A #F8D074 #F7BA3C #F5A100 #F28400 #ED6200 #E13C00 #C32200 #A20706 #7D0025")

"R's `image()`: `z[i, j]` is drawn at `x[i]`, `y[j]`, which are evenly spaced."
function _image!(p, x, y, z::AbstractMatrix; col=_IMAGE_COLORS, zlim=nothing, xlim=nothing, ylim=nothing, xextend::Bool=false,
                 yextend::Bool=false, main="", xlab="", ylab="", axes::Bool=true, cex_axis=1, cex_lab=1, cex_main=1.2)
    edges(v) = length(v) > 1 ? (d = diff(v) ./ 2; [v[1] - d[1]; v[1:(end - 1)] .+ d; v[end] + d[end]]) : v
    ex, ey = edges(x), edges(y)
    lo, hi = zlim === nothing ? _finite_range(z) : Float64.(Tuple(zlim))
    lo == hi && ((lo, hi) = lo == 0 ? (-1.0, 1.0) : (lo - 0.4 * abs(lo), lo + 0.4 * abs(lo)))
    _plot!(p, Float64[], Float64[]; type="n", xlim=something(xlim, extrema(ex)), ylim=something(ylim, extrema(ey)), xextend, yextend,
           main, xlab, ylab, axes, cex_axis, cex_lab, cex_main)
    length(ex) == 1 && (ex = [p.usr[1], p.usr[2]])
    length(ey) == 1 && (ey = [p.usr[3], p.usr[4]])
    _cells!(p, ex, ey, _color_index.(z, lo, hi, length(col)), col)
end
function _color_index(v, lo, hi, n)
    isfinite(v) || return 0
    k = floor((n - 1e-5) * ((v - lo) / (hi - lo)) + 1e-7)
    0 <= k < n ? Int(k) + 1 : 0
end

# Statistics plots --------------------------------------------------------------------------------

"Tukey's five numbers, the notch and the outliers of a sample (R's `boxplot.stats`)."
function _box_stats(x)
    v = sort(_nn(Float64.(x)))
    n = length(v)
    n == 0 && return (stats=fill(NaN, 5), n=0, conf=(NaN, NaN), out=Float64[])
    d = floor((n + 3) / 2) / 2
    s = [0.5 * (v[floor(Int, k)] + v[ceil(Int, k)]) for k in (1, d, (n + 1) / 2, n + 1 - d, n)]
    iqr = s[4] - s[2]
    out = isnan(iqr) ? .!isfinite.(v) : (v .< s[2] - 1.5iqr) .| (v .> s[4] + 1.5iqr)
    if any(out)
        s[1], s[5] = extrema(v[.!out])
    end
    keep = [a for a in Float64.(x) if !isnan(a) && (isnan(iqr) ? !isfinite(a) : a < s[2] - 1.5iqr || a > s[4] + 1.5iqr)]
    (stats=s, n=n, conf=(s[3] - 1.58iqr / sqrt(n), s[3] + 1.58iqr / sqrt(n)), out=keep)
end

"R's `boxplot()` of a list of samples; returns their statistics."
function _boxplot!(p, groups, names; notch::Bool=false, varwidth::Bool=false, col="lightgray", main="", xlab="", ylab="", ylim=nothing,
                   cex=1, cex_axis=1, cex_lab=1, cex_main=1.2)
    B = _box_stats.(groups)
    n = length(B)
    _new!(p)
    _window!(p, (0.5, n + 0.5), something(ylim, _finite_range((b.stats for b in B)..., (b.out for b in B)..., (notch ? b.conf : () for b in B)...)))
    wide = maximum(b.n for b in B)
    for (i, b) in enumerate(B)
        any(isnan, b.stats) && continue
        w = 0.4 * (varwidth ? sqrt(b.n / wide) : n == 1 ? 0.5 : 1.0)
        s, (c1, c2) = b.stats, b.conf
        if notch
            s[2] <= c1 && c2 <= s[4] || @warn "Some notches went outside the hinges of the box." maxlog = 1
            x = i .+ w .* [-1, 1, 1, 0.5, 1, 1, -1, -1, -0.5, -1]
            y = [s[2], s[2], c1, s[3], c2, s[4], s[4], c2, s[3], c1]
        else
            x, y = i .+ w .* [-1, 1, 1, -1], [s[2], s[2], s[4], s[4]]
        end
        m = notch ? 0.5w : w
        _polygon!(p, x, y; col=_nth(col, i), border=nothing)
        _segments!(p, i - m, s[3], i + m, s[3]; lwd=3)
        _segments!(p, i, [s[1], s[5]], i, [s[2], s[4]]; lty="dashed")
        _segments!(p, i - 0.5w, [s[1], s[5]], i + 0.5w, [s[1], s[5]])
        _polygon!(p, x, y)
        _points!(p, fill(i, length(b.out)), b.out; cex)
    end
    n > 1 && _axis!(p, 1; at=1:n, labels=names, cex=cex_axis)
    _axis!(p, 2; cex=cex_axis)
    _title!(p; main, xlab, ylab, cex_main, cex_lab)
    _box!(p)
    (stats=reduce(hcat, (b.stats for b in B)), n=[b.n for b in B], conf=reduce(hcat, (collect(b.conf) for b in B)),
     out=reduce(vcat, (b.out for b in B)), group=reduce(vcat, (fill(i, length(b.out)) for (i, b) in enumerate(B))), names=names)
end

function _pretty(x, n; min_n=n ÷ 3)
    lo, hi = extrema(x)
    _, _, _, unit, ns, nu = R_pretty(lo, hi, n, min_n, 0.75, 1.5, 2.75, 2.0^-20, 0, 0)
    [round(i * unit; sigdigits=14) for i in ns:nu]
end
"Breaks and counts of R's `hist()` with its default number of classes."
function _histogram(x)
    v = filter(isfinite, Float64.(x))
    breaks = _pretty(v, ceil(Int, log2(length(v)) + 1); min_n=1)
    breaks, _hist_counts(v, breaks)
end

"R's `lowess()`: a robust locally linear smoother. Returns sorted `x` and the fit."
function _lowess(x, y; f=2 / 3, iter::Integer=3)
    o = sortperm(x; alg=MergeSort)
    x, y, n = Float64.(x[o]), Float64.(y[o]), length(x)
    n < 2 && return x, y
    delta = 0.01 * (x[n] - x[1])
    ns = clamp(floor(Int, f * n + 1e-7), 2, n)
    ys, rw = zeros(n), ones(n)
    function fit(xs, left, right, robust)           # fitted value at xs, or nothing
        range = x[n] - x[1]
        h = max(xs - x[left], x[right] - xs)
        w, a, j = zeros(n), 0.0, left
        while j <= n
            r = abs(x[j] - xs)
            if r <= 0.999h
                w[j] = r <= 0.001h ? 1.0 : (1 - (r / h)^3)^3
                robust && (w[j] *= rw[j])
                a += w[j]
            elseif x[j] > xs
                break
            end
            j += 1
        end
        a <= 0 && return nothing
        k = left:(j - 1)
        w[k] ./= a
        if h > 0
            a = sum(w[i] * x[i] for i in k)
            b, c = xs - a, sum(w[i] * (x[i] - a)^2 for i in k)
            if sqrt(c) > 0.001 * range
                b /= c
                for i in k
                    w[i] *= b * (x[i] - a) + 1
                end
            end
        end
        sum(w[i] * y[i] for i in k)
    end
    for it in 0:iter
        left, right, last, i = 1, ns, 0, 1
        while true
            if right < n && x[i] - x[left] > x[right + 1] - x[i]
                left += 1
                right += 1
                continue
            end
            v = fit(x[i], left, right, it > 0)
            ys[i] = something(v, y[i])
            if last < i - 1
                d = x[i] - x[last]
                for j in (last + 1):(i - 1)
                    t = (x[j] - x[last]) / d
                    ys[j] = t * ys[i] + (1 - t) * ys[last]
                end
            end
            last = i
            cut = x[last] + delta
            i = last + 1
            while i <= n
                x[i] > cut && break
                if x[i] == x[last]
                    ys[i] = ys[last]
                    last = i
                end
                i += 1
            end
            i = max(last + 1, i - 1)
            last >= n && break
        end
        it == iter && break
        res = y .- ys
        scale = sum(abs, res) / n
        r = sort(abs.(res))
        m1 = n ÷ 2
        cmad = isodd(n) ? 6 * r[m1 + 1] : 3 * (r[n - m1] + r[m1 + 1])
        cmad < 1e-7 * scale && break
        for i in 1:n
            a = abs(res[i])
            rw[i] = a <= 0.001cmad ? 1.0 : a > 0.999cmad ? 0.0 : (1 - (a / cmad)^2)^2
        end
    end
    x, ys
end

# Trees -------------------------------------------------------------------------------------------

_tree_labels(hc, labels) = labels === false ? fill("", length(hc.order)) : labels !== nothing ? string.(labels) :
                           isempty(hc.labels) ? string.(eachindex(hc.order)) : hc.labels

"R's `plot()` of a clustering tree."
function _plot_tree!(p, hc::HclustResult; labels=nothing, hang=0.1, main="Cluster Dendrogram", sub="", xlab="", ylab="Height", cex=1,
                     cex_axis=1, cex_lab=1, cex_main=1.2, axes::Bool=true)
    n, M, h = length(hc.order), hc.merge, hc.height
    names = _tree_labels(hc, labels)
    length(names) == n || throw(ArgumentError("a tree needs one label per leaf."))
    _new!(p)
    m = _text_width("m"; cex=cex * p.cex)
    width = [_text_width(s; cex=cex * p.cex) + m for s in names]
    top, low = maximum(h), minimum(h)
    drop = zeros(n)                                 # from the top of the tree, as a share of its height
    span = top
    if hang >= 0
        span = (1 + hang) * (top - low)
        for s in 1:(n - 1), k in 1:2
            M[s, k] < 0 && (drop[-M[s, k]] = (top - h[s]) / span)
        end
    else
        fill!(drop, 1.0)
    end
    pin = _pin(p)[2]
    worst = argmax(drop .* pin .+ width)
    pin > width[worst] || throw(ArgumentError("the plot is too small for the labels of the tree."))
    _window!(p, (1, n), (top - pin / (pin - width[worst]) * span, top))
    hung = hang * (top - low)
    offset = m * _per_inch(p)[2]
    leaf = invperm(hc.order)
    x = zeros(n - 1)
    # Same order of drawing as in R: from the top, left before right, a branch before its parent.
    stack = [(n - 1, false)]
    function side(k, height)
        k > 0 && return x[k], h[k]
        y = hang >= 0 ? height - hung : 0.0
        _text!(p, leaf[-k], y - offset, names[-k]; adj=(1.0, 0.3), srt=90, cex, xpd=true)
        Float64(leaf[-k]), y
    end
    while !isempty(stack)
        s, visited = pop!(stack)
        a, b = M[s, 1], M[s, 2]
        if !visited
            push!(stack, (s, true))
            b > 0 && push!(stack, (b, false))
            a > 0 && push!(stack, (a, false))
        else
            (xl, yl), (xr, yr) = side(a, h[s]), side(b, h[s])
            _lines!(p, [xl, xl, xr, xr], [yl, h[s], h[s], yr]; xpd=true)
            x[s] = (xl + xr) / 2
        end
    end
    axes && _axis!(p, 2; at=_pretty(h, 5), cex=cex_axis)
    _title!(p; main, sub, xlab, ylab, cex_main, cex_lab)
end
