# Draws a WGCNAPlot with Makie. All positions are computed in src/graphics.jl and src/plots.jl.
module WGCNAMakieExt

using WGCNA: WGCNA, WGCNAPlot, PlotShape
import Makie
using Makie: Point2f, Rect2f

_color(c) = c == "transparent" ? Makie.RGBAf(0, 0, 0, 0) : Makie.to_color(c)

# R's dash patterns, in units of the line width, as the positions where Makie switches the pen.
const PATTERNS = Dict("dashed" => (4, 4), "dotted" => (1, 3), "dotdash" => (1, 3, 4, 3), "longdash" => (7, 3), "twodash" => (2, 2, 6, 2))
_style(lty) = haskey(PATTERNS, lty) ? Makie.Linestyle([0.0; cumsum(collect(Float64, PATTERNS[lty]))]) : nothing

const MARKERS = Dict(0 => :rect, 15 => :rect, 22 => :rect, 2 => :utriangle, 17 => :utriangle, 24 => :utriangle, 6 => :dtriangle, 25 => :dtriangle,
                     5 => :diamond, 18 => :diamond, 23 => :diamond, 3 => :cross, 4 => :xcross)
_marker(pch) = pch isa Integer ? get(MARKERS, pch, :circle) : first(string(pch))

# Shapes that can be drawn together: neighbours that differ only in position.
_like(a::PlotShape, b::PlotShape) = a.kind == b.kind && a.kind in (:lines, :rect, :point) &&
    all(f -> isequal(getfield(a, f), getfield(b, f)), (:col, :fill, :lwd, :lty, :size, :pch, :clip))

function _draw!(scene, group)
    s = group[1]
    if s.kind == :lines
        points = Point2f[]
        for g in group
            append!(points, Point2f.(g.x, g.y))
            push!(points, Point2f(NaN))
        end
        Makie.lines!(scene, points; color=_color(s.col), linewidth=s.lwd, linestyle=_style(s.lty))
    elseif s.kind == :rect
        rects = [Rect2f(minimum(g.x), minimum(g.y), abs(g.x[2] - g.x[1]), abs(g.y[2] - g.y[1])) for g in group]
        Makie.poly!(scene, rects; color=_color(s.fill), strokecolor=_color(s.col), strokewidth=s.col == "transparent" ? 0 : s.lwd)
    elseif s.kind == :polygon
        Makie.poly!(scene, Point2f.(s.x, s.y); color=_color(s.fill), strokecolor=_color(s.col), strokewidth=s.col == "transparent" ? 0 : s.lwd)
    elseif s.kind == :cells
        palette = [Makie.RGBAf(0, 0, 0, 0); Makie.RGBAf.(_color.(s.palette))]
        Makie.heatmap!(scene, s.x, s.y, [palette[k + 1] for k in s.cells]; interpolate=false)
    elseif s.kind == :point
        # The size of a circle is 0.75 of the size of a symbol, as in R; pch 20 is smaller.
        size = 0.75 * s.size * (s.pch == 20 ? 2 / 3 : s.pch isa Integer ? 1 : 4 / 3)
        Makie.scatter!(scene, [Point2f(g.x[1], g.y[1]) for g in group]; marker=_marker(s.pch), markersize=size,
                       color=_color(s.pch isa Integer && !(s.pch in (3, 4)) ? s.fill : s.col), strokecolor=_color(s.col), strokewidth=s.pch in (3, 4) ? 0 : s.lwd)
    elseif s.kind == :text
        Makie.text!(scene, Point2f(s.x[1], s.y[1]); text=s.label, fontsize=s.size, rotation=deg2rad(s.angle), align=(s.hadj, :baseline),
                    color=_color(s.col), font=s.bold ? :bold : :regular)
    end
end

function WGCNA.plotFigure(p::WGCNAPlot; page::Integer=1)
    1 <= page <= length(p.pages) || throw(ArgumentError("the plot has $(length(p.pages)) pages."))
    fig = Makie.Figure(; size=(p.width, p.height), figure_padding=0, backgroundcolor=:white)
    scenes = Dict{NTuple{4,Float64},Any}()
    i, shapes = 1, p.pages[page]
    while i <= length(shapes)
        s = shapes[i]
        j = i
        while j < length(shapes) && _like(s, shapes[j + 1])
            j += 1
        end
        _draw!(_clipped(fig, s.clip, p), view(shapes, i:j))
        i = j + 1
    end
    fig
end

# A new scene for each run of shapes keeps the order in which they cover each other.
function _clipped(fig, clip, p)
    clip == (0.0, p.width, 0.0, p.height) && return _child(fig, 0, 0, p.width, p.height, 0, 0)
    l, b = floor(clip[1]), floor(clip[3])
    _child(fig, l, b, ceil(clip[2]) - l, ceil(clip[4]) - b, l, b)
end
function _child(fig, l, b, w, h, x, y)
    s = Makie.Scene(fig.scene; viewport=Makie.Rect2i(l, b, w, h), clear=false)
    Makie.cam2d!(s)
    Makie.update_cam!(s, Rect2f(x, y, w, h))
    s
end

function WGCNA.savePlot(file::AbstractString, p::WGCNAPlot)
    base, ext = splitext(file)
    n = length(p.pages)
    names = n == 1 ? [String(file)] : ["$base-$i$ext" for i in 1:n]
    vector = lowercase(ext) in (".pdf", ".svg", ".eps")
    for (i, name) in enumerate(names)
        fig = WGCNA.plotFigure(p; page=i)
        vector ? Makie.save(name, fig; pt_per_unit=1) : Makie.save(name, fig; px_per_unit=3)
    end
    names
end

Base.show(io::IO, m::MIME"image/png", p::WGCNAPlot) = show(io, m, WGCNA.plotFigure(p; page=length(p.pages)))
Base.show(io::IO, m::MIME"image/svg+xml", p::WGCNAPlot) = show(io, m, WGCNA.plotFigure(p; page=length(p.pages)))

end
