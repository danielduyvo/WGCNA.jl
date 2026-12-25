using WGCNA, Test, Logging
isdefined(@__MODULE__, :EquivHarness) || include(joinpath(@__DIR__, "harness.jl"))
using .EquivHarness: loadcases, matches

const C = loadcases("plots")
const I = C["in"]
const W = WGCNA
quietly(f) = with_logger(f, NullLogger())
unesc(s) = replace(s, "\\n" => "\n")
text(k) = Union{Missing,String}[v == "NA" ? missing : unesc(v) for v in I[k]]
function same(case, k, got; kw...)
    ok = matches(got, C[case][k]; kw...)
    ok || println("    in $case $k")
    @test ok
end

# Both drawings as lists of items: what cannot differ, then the numbers, which may by rounding.
struct Item
    what::Tuple
    numbers::Vector{Float64}
end
reals(s) = [parse(Float64, v) for v in split(s)]
clip_numbers(s) = s == "all" ? Float64[] : reals(s)
# The same shape twice in the same place looks no different, nor does a corner given twice.
corners(xy) = [xy[k] for i in 1:2:length(xy) if i == 1 || abs(xy[i] - xy[i - 2]) > 0.02 || abs(xy[i + 1] - xy[i - 1]) > 0.02 for k in (i, i + 1)]
once(items) = unique(i -> (i.what, round.(i.numbers; digits=1)), items)
# Lines are compared segment by segment, whichever way they were drawn, and in halves for a branch of a tree (plot.dendrogram draws those).
function segments(i)
    i.what[2] == "L" || return [i]
    xy = i.numbers[2:(end - i.what[6])]
    ends = [((xy[k], xy[k + 1]), (xy[k + 2], xy[k + 3])) for k in 1:2:(length(xy) - 3)]
    length(ends) == 3 && (m = ((ends[2][1] .+ ends[2][2]) ./ 2); ends = [ends[1], (ends[2][1], m), (m, ends[2][2]), ends[3]])
    [Item((i.what[1:6]..., 4), [i.numbers[1]; minmax(a, b)[1]...; minmax(a, b)[2]...; i.numbers[(end - i.what[6] + 1):end]]) for (a, b) in ends]
end
segments(v::Vector) = isempty(v) ? v : reduce(vcat, segments.(v))
function r_item(op)
    f = split(op, ';')
    page = parse(Int, f[1])
    if f[2] == "T"
        size, cosine = reals(f[5] * " " * f[6]) |> v -> (hypot(v...), v)
        clip = clip_numbers(f[7])
        return Item((page, "T", f[3], f[4] == "3", f[9], length(clip)), [size; cosine ./ size; reals(f[8]); clip])
    end
    clip = clip_numbers(f[7])
    kind, col, fill, xy = String(f[2]), f[3], f[4], reals(f[8])
    if kind == "R"
        xy = [min(xy[1], xy[1] + xy[3]), min(xy[2], xy[2] + xy[4]), abs(xy[3]), abs(xy[4])]
        # A border in the color of the area only closes gaps between neighbours; Julia draws cells without.
        col == fill && (col = "none")
    end
    kind == "P" && (xy = corners(xy))
    lwd, dash = col == "none" ? (0.0, "") : (parse(Float64, f[5]), join(round.(reals(f[6]); digits=1), " "))
    Item((page, kind, col, fill, dash, length(clip), length(xy)), [lwd; xy; clip])
end
const DASHES = Dict("solid" => (), "dashed" => (4, 4), "dotted" => (1, 3), "dotdash" => (1, 3, 4, 3), "longdash" => (7, 3), "twodash" => (2, 2, 6, 2))
function j_items(p)
    items = Item[]
    none(c) = c == "transparent" ? "none" : c
    for (page, shapes) in enumerate(p.pages), s in shapes
        l, r, b, t = s.clip
        clip = (l, r, b, t) == (0.0, p.width, 0.0, p.height) ? Float64[] : [l, b, r - l, t - b]
        nc = length(clip)
        if s.kind == :text
            all(isspace, s.label) && continue
            wide = W._line_width(s.label, s.size, s.bold) * s.hadj
            sn, cs = sincosd(s.angle)
            label = replace(s.label, '|' => '!', ';' => ',')
            push!(items, Item((page, "T", s.col, s.bold, label, nc), [s.size, cs, sn, s.x[1] - wide * cs, s.y[1] - wide * sn, clip...]))
            continue
        end
        col, fill = none(s.col), none(s.fill)
        # R's pattern lengths follow the line width but not below 1, less the round ends.
        dash = join([Float64(round(max(4s.lwd / 3, 1) * 0.75 * d + (isodd(i) ? -s.lwd : s.lwd); digits=1)) for (i, d) in enumerate(DASHES[s.lty])], " ")
        add(kind, col, fill, xy) = push!(items, Item((page, kind, col, fill, col == "none" ? "" : dash, nc, length(xy)), [col == "none" ? 0.0 : s.lwd; xy; clip]))
        if s.kind == :lines
            add("L", col, "none", vec([s.x'; s.y']))
        elseif s.kind == :polygon
            add("P", col, fill, corners(vec([s.x'; s.y'])))
        elseif s.kind == :rect
            col == fill == "none" || add("R", col == fill ? "none" : col, fill, [minimum(s.x), minimum(s.y), abs(s.x[2] - s.x[1]), abs(s.y[2] - s.y[1])])
        elseif s.kind == :cells
            for i in axes(s.cells, 1), j in axes(s.cells, 2)
                k = s.cells[i, j]
                k == 0 || s.palette[k] == "transparent" || add("R", "none", s.palette[k], [s.x[i], s.y[j], s.x[i + 1] - s.x[i], s.y[j + 1] - s.y[j]])
            end
        elseif s.kind == :point
            add("C", col, fill, [s.x[1], s.y[1], 0.375 * s.size * (s.pch == 20 ? 2 / 3 : 1)])
        end
    end
    items
end

# Every item of R's drawing must have its own counterpart, and the other way round.
near(a, b, tol) = length(a.numbers) == length(b.numbers) && all(i -> abs(a.numbers[i] - b.numbers[i]) <= tol, eachindex(a.numbers))
function drawn(k, p; tol=0.0151)
    ref, got = once(segments(r_item.(vec(C["draw"][k])))), once(segments(j_items(p)))
    groups = Dict{Tuple,Vector{Int}}()
    foreach(i -> push!(get!(groups, got[i].what, Int[]), i), eachindex(got))
    missed = Item[]
    for r in ref
        left = get(groups, r.what, Int[])
        i = findfirst(i -> near(r, got[i], tol), left)
        i === nothing ? push!(missed, r) : deleteat!(left, i)
    end
    extra = [got[i] for v in values(groups) for i in v]
    foreach(v -> filter!(i -> i.what[2] != "L" || hypot(i.numbers[4] - i.numbers[2], i.numbers[5] - i.numbers[3]) > 0.05, v), (missed, extra))
    ok = isempty(missed) && isempty(extra)
    if !ok
        println("    $k: $(length(missed)) of $(length(ref)) items of R missing, $(length(extra)) extra")
        foreach(r -> println("      R     ", r.what, " ", round.(r.numbers; digits=2)), first(missed, 6))
        gap(a, b) = (a.what[2] != b.what[2]) * 1e6 + count(a.what .!= b.what) * 1e3 + (length(a.numbers) == length(b.numbers) ? sum(abs, a.numbers .- b.numbers) : 0)
        for r in (isempty(missed) ? extra : isempty(extra) ? [] : [argmin(e -> length(e.what) == length(r.what) ? gap(e, r) : Inf, extra) for r in first(missed, 6)])
            println("      Julia ", r.what, " ", round.(r.numbers; digits=2))
        end
    end
    @test ok
end
canvas(w=7, h=7) = WGCNAPlot(w, h)

@testset "plots" begin
    X, D = I["X"], I["D"]
    hc = hclust(D; method="average")
    hc = HclustResult(hc.merge, hc.height, hc.order, ["g$i" for i in 1:24], hc.method, hc.distmethod)
    cols = reshape(text("cols"), 24, 3)
    txt = reshape(text("txt"), 24, 3)
    names3 = ["module", "trait", "third"]

    @testset "colors" begin
        for k in (2, 3, 7, 10, 50), (g, s) in ((1, "1"), (2.2, "2.2"))
            same("pal", "greenBlackRed $k $s", greenBlackRed(k, g))
            same("pal", "greenWhiteRed $k $s", greenWhiteRed(k, g; warn=false))
            same("pal", "redWhiteGreen $k $s", redWhiteGreen(k, g))
            k > 2 && same("pal", "blueWhiteRed $k $s", blueWhiteRed(k, g))
        end
        @test_logs (:warn, r"color blindness") greenWhiteRed(4)
        same("pal", "sat", blueWhiteRed(11; endSaturation=0.4))
        same("pal", "ends", blueWhiteRed(6; blueEnd=(0, 0.2, 0.3), redEnd=(0.9, 0.1, 0), middle=(0.5, 0.5, 0.4)))
        @test_throws ArgumentError blueWhiteRed(5; endSaturation=1.1)
        same("pal", "heat", W._heat_colors(30)); same("pal", "heat7", W._heat_colors(7)); same("pal", "terrain", W._terrain_colors(100))
        same("pal", "gray", W._gray_colors(5)); same("pal", "image", W._IMAGE_COLORS)
        nc = I["nc"]
        N(k, x; kw...) = same("num", k, quietly(() -> numbers2colors(x; kw...)))
        N("all", nc); N("unsigned", nc; signed=false); N("notcentered", nc; signed=true, centered=false); N("common", nc; commonLim=true)
        N("lim", nc; lim=(-1, 5), naColor="green"); N("limmat", nc; lim=[-1 1; 0 3; 2 12; -9 0]); N("vec", nc[:, 2])
        N("three", nc[:, 1]; colors=["red", "white", "blue"]); N("const", [fill(2.0, 12) nc[:, 1]]); N("onesided", nc; signed=false, commonLim=true)
        @test numbers2colors([1, missing, 3]) == reshape([blueWhiteRed(100)[51], "grey", blueWhiteRed(100)[100]], 3, 1)
        @test_logs (:warn, r"constant") numbers2colors([1, 1])
        @test_logs (:warn, r"below") (:warn, r"above") numbers2colors([1, 2, 3]; lim=(1.5, 2.5))
        for bad in (() -> numbers2colors(["a"]), () -> numbers2colors(nc; lim=[1 2; 3 4]), () -> numbers2colors(nc; lim=[1, 2, 3]), () -> numbers2colors(nc; lim=(0, Inf)),
                    () -> numbers2colors([NaN, NaN]))
            @test_throws ArgumentError quietly(bad)
        end
    end

    @testset "text" begin
        lab = collect(skipmissing(text("lab")))
        F(k; kw...) = same("fmt", k, replace.(formatLabels(lab; kw...), "\n" => "\\n"))
        F("default"); F("eight"; maxCharPerLine=8); F("lines"; maxCharPerLine=12, maxLines=2); F("min"; maxCharPerLine=10, minCharPerLine=6, keepSplitAtEOL=false)
        F("newsplit"; newsplit="_", maxCharPerLine=16); F("regex"; split="[ea]", fixed=false, newsplit="+"); F("cap"; capitalMultiplier=3); F("one"; maxLines=1, ellipsis="~")
        F("width"; maxWidth=1); F("widthlines"; maxWidth=1.2, maxLines=2, cex=1.3, font=2)
        @test formatLabels(["a", "", "b"]) == ["a", "", "b"]                    # R returns two labels for these three
        @test_throws ArgumentError formatLabels(["a"]; minCharPerLine=20)
        s = ["M", "Wide text, 123", "two\nlines", "-"]
        same("fmt", "sw", [W._text_width.(s); W._text_width.(s; cex=0.66); W._text_width.(s; font=2, cex=1.7); W._text_height.(s; cex=0.9)])
        # On a canvas, widths are in the units of its plot.
        p = canvas()
        W._plot!(p, [0, 100], [0, 1])
        @test formatLabels(lab; maxWidth=W._per_inch(p)[1], canvas=p) == formatLabels(lab; maxWidth=1)
        @test W._tick_labels([0.0, 5e4, 1e5]) == ["0e+00", "5e+04", "1e+05"] && W._tick_labels([0.5, 1]) == ["0.5", "1.0"]
        @test W._color(3) == "#61D04F" && W._color("2") == "#DF536B" && W._color("#ff000000") == "transparent" && W._color(missing) == "transparent"
        @test_throws ArgumentError W._color("nocolor")
    end

    @testset "additions" begin
        p = canvas(); W._barplot!(p, [3, 5, 2]); addErrorBars(p, [3, 5, 2], [0.5, 1, 0.2]); drawn("bars", p)
        p = canvas(); m = [1.0 3 5; 2 4 6]; W._barplot!(p, m; beside=true); addErrorBars(p, m, m ./ 5; two_side=true); drawn("barsmat", p)
        p = canvas(); W._plot!(p, [0.5, 7.3], [-120, 455]; xlab="x", ylab="y"); addGrid(p); addGrid(p; linesPerTick=3, horiz=false, vert=true, col="red", lty=2); drawn("grid", p)
        p = canvas(); W._plot!(p, 1:9, (1:9) ./ 1e5; xlab="x", ylab="y"); @test addGrid(p; linesPerTick_vert=1, vert=true) === p; drawn("grid2", p)
        p = canvas(); W._plot_tree!(p, hc); drawn("tree", p)
        p = canvas(); W._plot_tree!(p, hc; xlab="x", sub="s", hang=-1, labels=false, main="T", cex=0.6); drawn("tree2", p)
        p = canvas(5, 4); W._plot_tree!(p, hc; hang=0.02, cex=1.4); drawn("tree3", p)
        for k in 2:9
            h = hclust(D .^ (k / 3); method="average")
            p = canvas(); W._plot_tree!(p, HclustResult(h.merge, h.height, h.order, ["g$i" for i in 1:24], h.method, h.distmethod)); drawn("treeh$k", p)
        end
        @test_throws ArgumentError W._plot_tree!(canvas(3, 3), hc; labels=fill("a label that is longer than the plot is high", 24))
        p = canvas(); W._plot!(p, fill(2, 3), fill(-7, 3)); drawn("same", p)
        guide(k; kw...) = (p = canvas(); W._plot_tree!(p, hc; labels=false); addGuideLines(p, hc; kw...); drawn(k, p))
        guide("guide"; count=12, hang=0.1); guide("guideall"; all=true, col="blue"); guide("guidepos"; positions=[1.5, 3, 20.2], hang=0.5)
        # With more lines than leaves R mixes up the heights, and it ignores lty.
        p = canvas(); W._plot_tree!(p, hc; labels=false); addGuideLines(p, hc; count=48, lty=2)
        lines = p.pages[1][(end - 47):end]
        single = canvas(); W._plot_tree!(single, hc; labels=false); addGuideLines(single, hc; all=true)
        @test lines[1].lty == "dashed" && [l.y for l in lines[2:2:end]] ≈ [l.y for l in single.pages[1][(end - 23):end]]
        drawn("colors", displayColors()); drawn("colors2", displayColors(["red", "blue", "#00FF00"]; canvas=canvas(4, 3)))
        px, py = vec(I["px"]), vec(I["py"])
        pl = ["one", "two", "three", "four", "five", "a longer label", "seven", "eight", "nine\nlines"]
        function LP(k; kw...)
            p = canvas(); W._plot!(p, px, py)
            r = labelPoints(p, px, py, pl; kw...)
            same("lp", "$(k)x", r.x); same("lp", "$(k)y", r.y); drawn("points$k", p)
        end
        LP(1); LP(2; cex=1.5, offs=0.1); LP(3; protectEdges=false, cex=1.2, col="red"); LP(4; jiggle=0.1, offs=0.03, rng=5)
        bx, by = vec(I["bx"]), vec(I["by"])
        p = canvas(); W._plot!(p, bx, by; xextend=false, yextend=false)
        labelPoints(p, bx, by, ["low left corner", "b", "cc", "dd", "low right corner", "top right"]; cex=1.3); drawn("pointslow", p)
        p = canvas(); W._plot!(p, 1:3, 1:3); labelPoints(p, [3], [3], ["top right corner"]); labelPoints(p, [1], [1], ["low left"]); labelPoints(p, [2], [2], ["mid"]; protectEdges=false)
        drawn("point1", p)
        before = length(p.pages[1])
        labelPoints(p, [2, 2], [2, 3], ["a", "b"]; doPlot=false); @test length(p.pages[1]) == before
        @test isempty(labelPoints(p, Float64[], Float64[], String[]).x)
        p = sizeGrWindow(4, 3); @test (p.width, p.height) == (288, 216) && sizeGrWindow(p, 4, 3) === p && sizeGrWindow(p, 5, 3).width == 360
        @test_throws ArgumentError WGCNAPlot(0, 1); @test_throws ArgumentError displayColors(["red"]; canvas=canvas(0.5, 0.5))
    end

    a, b, am = vec(I["a"]), vec(I["b"]), vec(I["am"])
    @testset "scatter plots" begin
        S(k, x, y; kw...) = drawn("scatter$k", verboseScatterplot(x, y; kw...))
        S(1, a, b); S(2, am, b; abline=true, abline_color="red", abline_lty=2, main="Main", col=["red", "blue"], pch=19)
        S(3, a, b; corFnc="bicor", corOptions=(; maxPOutliers=0.1), cex=2, cex_axis=1, cex_lab=0.8, cex_main=1, showPValue=false)
        S(4, a, b; sample=[3, 9, 12, 30], corLabel=nothing, main="only main", pch=21, bg=1:4, plotPriority=repeat([2, 1], 20))
        S(5, a, a .* 2 .+ 1; ylim=(-10, 10), xlim=(-3, 3))
        rainbow = [W._hsv(h, 1, 1) for h in W._seq(0, 39 / 40, 40)]
        S(6, a, repeat([1, -1], 20); pch=20, plotPriority=40:-1:1, col=rainbow)
        p = verboseScatterplot(a, b; sample=11, rng=8); same("misc", "sample", p.value); drawn("scatterrandom", p)
        @test verboseScatterplot(a, b; abline=true, lmFnc=(x, y) -> (0, 1)).pages[1][end].y != verboseScatterplot(a, b; abline=true).pages[1][end].y
        priority = verboseScatterplot(a, b; plotPriority=[missing; 1:39]).pages[1]
        @test [s for s in priority if s.kind == :point][end].x ≈ [s for s in verboseScatterplot(a, b).pages[1] if s.kind == :point][1].x
        @test_throws ArgumentError verboseScatterplot(a, b[1:3]); @test_throws ArgumentError verboseScatterplot(a, b; plotPriority=1:3)
        V(k, x, y; kw...) = drawn("iplot$k", verboseIplot(x, y; kw...))
        V(1, a, b; nBinsX=12, nBinsY=9); V(2, am, b; nBinsX=5, nBinsY=7, abline=true, abline_color="red", ztransf=x -> log10.(x .+ 1), gamma=2, main="M", showMSE=false)
        V(3, a, b; xlim=(-1, 1), ylim=(-2, 1), nBinsX=6, nBinsY=6, corLabel=nothing, main="q", sample=[1:10; 39]); V(4, a, b)
        k = vec(I["k"])
        function SF(id, k; kw...)
            p = scaleFreePlot(k; kw...)
            same("misc", "sf$id", collect(values(p.value))); drawn("sf$id", p)
        end
        SF(1, k); SF(2, k; truncated=true, main="net"); SF(3, k; nBreaks=6, removeFirst=true, ylim=(-4, 0)); SF(4, [k; 500]; nBreaks=15, truncated=true)
        mh = [k ./ 10, vec(I["mh2"]), (1:7) .+ 0.5]
        function MH(id; kw...)
            p = plotMultiHist(mh; xlab="x", ylab="y", kw...)
            same("misc", "mh$id", reduce(vcat, p.value.y)); same("misc", "mhx$id", p.value.x[1]); drawn("mh$id", p)
        end
        MH(1); MH(2; nBreaks=20, scaleBy="max", col=["red", "blue", "green"], lwd=1:3); MH(3; nBreaks=15, scaleBy="none", lty=[1, 2, 3], addGrid=true, main="H")
        MH(4; nBreaks=30, cumulative=true, ylim=(0, 2))
        @test length(plotMultiHist([1.0, 2, missing, 4]).value.y) == 1; @test_throws ArgumentError plotMultiHist(mh; scaleBy="x")
    end

    @testset "bars and boxes" begin
        g, gs, gm = String.(vec(I["g"])), vec(I["gs"]), vec(I["gm"])
        red = g .== "red"
        drawn("ms1", plotModuleSignificance(gs, g)); drawn("ms2", plotModuleSignificance(gm, g; main="M", ylab="GS", ylim=(0, 4)))
        quietly(() -> drawn("ms3", plotModuleSignificance(gs, g; boxplot=true))); drawn("ms4", plotModuleSignificance(gs[red], g[red]))
        @test_throws ArgumentError plotModuleSignificance(gs, g[1:2])
        function B(k, x, g; kw...)
            p = quietly(() -> verboseBoxplot(x, g; kw...))
            r = p.value
            same("misc", "box$k", [vec(r.stats); vec(r.conf); r.n; r.out; r.group]); drawn("box$k", p)
        end
        B(1, gs, g); B(2, gm, g; notch=false, varwidth=false, main="Box", col=["red", "blue", "tan", "cyan"], cex_axis=1)
        B(3, gs, Factor(g; levels=["yellow", "red", "blue", "brown"]); addScatterplot=true, pt_col=["red", "black"], ylim=(-1, 10))
        # R fails for a single group, and for points when a value is missing.
        @test verboseBoxplot(gs[red], g[red]; notch=false).value.n == [count(red)]
        @test count(s -> s.kind == :point && s.fill == W._color("skyblue"), quietly(() -> verboseBoxplot(gm, g; addScatterplot=true)).pages[1]) == 58
        function V(k, x, g; kw...)
            p = verboseBarplot(x, g; kw...)
            same("misc", "bar$k", [p.value.at; p.value.height; p.value.stdErr]); drawn("bar$k", p)
        end
        V(1, gs, g); V(2, gm, g; AnovaTest=true, main="Bars", color=["red", "blue"], addCellCounts=true, two_sided=false, numberStandardErrors=1.96)
        V(3, gs, g; addScatterplot=true, pt_cex=1.1, pch=21, jitter=0.4); V(4, gs, g; addScatterplot=true, adjustYLim=false, KruskalTest=false, numberStandardErrors=0)
        V(5, Float64.(gs .> 1), g); V(6, gs .- 3, g; cex_axis=1, cex_lab=1, cex_main=1, ylim=(-4, 3))
        V(7, gs[1:12], g[1:12]; addScatterplot=true, pointLabels=["s$i" for i in 1:12], randomSeed=4); V(8, vec(I["bin"]), repeat(["u", "v"]; inner=30))
        # With horiz the drawing is that of the vertical plot with its axes exchanged.
        up, side = verboseBarplot(gs, g; addScatterplot=true), verboseBarplot(gs, g; addScatterplot=true, horiz=true, addCellCounts=true)
        share(p, s, k) = k == 1 ? (s.x .- p.plt[1]) ./ (p.plt[2] - p.plt[1]) : (s.y .- p.plt[3]) ./ (p.plt[4] - p.plt[3])
        for kind in (:rect, :point)
            A, B_ = [s for s in up.pages[1] if s.kind == kind], [s for s in side.pages[1] if s.kind == kind]
            @test length(A) == length(B_) > 3 && all(share(up, u, 1) ≈ share(side, v, 2) && share(up, u, 2) ≈ share(side, v, 1) for (u, v) in zip(A, B_))
        end
        f, k = vec(C["misc"]["fisher"]), 1
        while k <= length(f)
            m = Int(f[k])
            u, v = Int.(f[(k + 1):(k + m)]), Int.(f[(k + m + 1):(k + 2m)])
            @test W._fisher2_p(u, u .+ v) ≈ f[k + 2m + 1] rtol = 1e-6
            k += 2m + 2
        end
        E, gg, sp = I["E"], String.(vec(I["gg"])), String.(vec(I["sp"]))
        function ST(k, sub; kw...)
            p = stratifiedBarplot(E, gg, sp, sub; genes=["G$i" for i in 1:6], kw...)
            r = p.value
            same("misc", "strat$k", [vec(r.splitGroupMeans); vec(r.splitGroupSDs); r.splitPvals; r.groupPvals]); drawn("strat$k", p)
        end
        set = ["My genes", "G1", "G3", "G5"]
        ST(1, "G2"); ST(2, set); ST(3, set; scale="A"); ST(4, set; scale="Z"); ST(5, set; scale="H"); ST(6, set; scale="M", las1=0, cex1=1); ST(7, ["One", "G4"]; scale="Z")
        p = stratifiedBarplot(E, [missing; gg[2:end]], sp, "G2"; genes=["G$i" for i in 1:6], graph=false)
        @test isempty(p.pages[1]) && p.value.groups == ["ctl", "trt", "abc"]
        @test_throws ArgumentError stratifiedBarplot(E, gg, sp, "none"; genes=["G$i" for i in 1:6])
    end

    @testset "trees with colors" begin
        function O(k, order, colors; kw...)
            p = plotOrderedColors(order, colors; kw...)
            q = p.value.colorRectangles[1]
            same("misc", "ord$k", [q.xl; q.yb; q.xr; q.yt]); drawn("ord$k", p)
        end
        O(1, 24:-1:1, cols; rowLabels=names3); O(2, 1:24, cols[:, 1]; main="one", rowLabels="R", align="edge")
        O(3, hc.order, cols; rowLabels=names3, rowText=txt, rowWidths=[1, 2, 1, 2, 2, 1.5], startAt=1, separatorLine_col=nothing)
        O(4, hc.order, cols; rowLabels=names3, rowText=txt[:, 2:3], textPositions=[1, 3], rowTextAlignment="center", rowTextIgnore="", cex_rowText=0.5,
          col_rowLabels=["red", "blue"], font_rowLabels=2)
        O(5, 1:24, cols; rowLabels=names3, rowText=txt[:, 1:1], textPositions=[false, true, false], rowTextAlignment="right", addTextGuide=false, cex_rowLabels=0.7)
        @test plotColorUnderTree(hc, cols).pages[1][2].cells == plotOrderedColors(hc.order, cols).pages[1][2].cells
        # A missing label hides the start of the next run from R.
        p = plotOrderedColors(1:6, fill("red", 6); rowText=["a", missing, "b", "b", "b", "c"], startAt=0.5)
        edges = p.value.colorRectangles[1].xl
        @test W._px(p, edges[3]) ≈ only(q for q in p.pages[1] if q.kind == :text && q.label == "b").x[1]
        for bad in (() -> plotOrderedColors(1:3, cols), () -> plotOrderedColors(1:24, cols; align="x"), () -> plotOrderedColors(1:24, cols; rowText=txt, rowTextAlignment="x"),
                    () -> plotOrderedColors(1:24, cols; rowWidths=[1, 2]), () -> plotOrderedColors(1:24, cols; rowText=txt, cex_rowText=30))
            @test_throws ArgumentError bad()
        end
        DC(k, args...; kw...) = drawn("dend$k", plotDendroAndColors(args...; kw...))
        DC(1, hc, cols, names3); DC(2, hc, cols[:, 1], "Module"; dendroLabels=false, hang=0.03, addGuide=true, guideCount=20, guideHang=0.05, main="Tree", abHeight=8)
        DC(3, hc, cols, ["a", "b", "c"]; rowText=txt, addTextGuide=true, cex_rowText=0.4, cex_colorLabels=1.1, marAll=(2, 6, 4, 0), abHeight=6, abCol="blue")
        DC(4, hc, cols[:, 1:2], names3[1:2]; autoColorHeight=false, colorHeight=0.4, addGuide=true, guideAll=true, cex_dendroLabels=0.5, canvas=canvas(9, 5))
        p = canvas(); m = p.mar; plotDendroAndColors(hc, cols; canvas=p); @test p.mar == m
        plotDendroAndColors(hc, cols; canvas=p, saveMar=false); @test p.mar != m && length(p.pages) == 2
        y = I["y"]
        drawn("samples1", plotClusterTreeSamples(X)); drawn("samples2", plotClusterTreeSamples(X, y; traitLabels=["age", "wt"]))
        whole = [isnan(v) ? missing : Int(v) - 4 for v in y[:, 1]]
        drawn("samples3", plotClusterTreeSamples(X, whole; traitLabels="T", addGuide=true))
        # R ignores dendroLabels when there are traits.
        @test count(q -> q.kind == :text && q.angle == 90, plotClusterTreeSamples(X, y; dendroLabels=false).pages[1]) < 10
        @test_throws ArgumentError plotClusterTreeSamples(X, 1:3)
    end

    M = I["M"]
    xl, yl = ["MEblue", "MEred", "first", "MEgrey60", "long label"], ["MEtan", "row two", "MEpink", "r4"]
    five, four = "ME" .* ["blue", "red", "tan", "pink", "cyan"], "ME" .* ["grey", "gold", "navy", "red"]
    tm = reshape(["t$i" for i in 1:20], 4, 5)
    @testset "heatmaps" begin
        L5, L4 = string.('a':'e'), string.('A':'D')
        function H(k, args...; size=(7, 7), kw...)
            p = labeledHeatmap(args...; canvas=canvas(size...), kw...)
            r = p.value
            same("misc", "heat$k", [r.xMid; r.yMid; collect(r.box); r.xLeft; r.xRight; r.yTop; r.yBot]); drawn("heat$k", p)
        end
        H(1, M, xl, yl); H(2, M, five, four; colorLabels=true, colors=blueWhiteRed(50), zlim=(-5, 5), main="Colors", textMatrix=tm, xSymbols=L5, ySymbols=L4)
        H(3, M, L5, L4; colors=greenBlackRed(20), textMatrix=tm, cex_text=0.6, textAdj=(0, 1), xLabelsAngle=90, cex_lab=0.8, colors_lab_x=["red", "blue"], font_lab_y=2,
          naColor="yellow", plotLegend=false, invertColors=true)
        H(4, M, L5, L4; legendLabel="legend", cex_legendLabel=0.9, bg_lab_x=["grey90", "white"], bg_lab_y=["pink", "cyan"], verticalSeparator_x=[1, 2, 5],
          verticalSeparator_ext=[1, 0.5, 0], verticalSeparator_col=["red", "green", "blue"], horizontalSeparator_y=[0, 1, 3], horizontalSeparator_ext=1,
          horizontalSeparator_lwd=2, horizontalSeparator_lty=2, size=(9, 6))
        H(5, M, xl, yl; xLabelsPosition="top", yLabelsPosition="right", x_adj_lab_y=0.5, xLabelsAdj=0, xLabelsAngle=30, keepLegendSpace=true, plotLegend=false,
          verticalSeparator_interval=2, horizontalSeparator_interval=1, verticalSeparator_ext=1, bg_lab_x="grey80", bg_lab_y="grey90", setStdMargins=false)
        H(6, M, xl, yl; showRows=[1, 3, 4], showCols=[2, 3, 5], textMatrix=tm, horizontalSeparator_y=[0, 1, 2, 3], verticalSeparator_x=[1, 3, 4], zlim=(-3, 3),
          legendShrink=0.5, legendSpace=1, legendWidth=0.3)
        H(7, reshape((1:9) ./ 9, 3, 3), ["MEa", "MEb", "MEc"]; colorLabels=false, xColorOffset=0.05, yColorOffset=0.1, cex_lab_x=0.7, cex_lab_y=1.2, x_adj_lab_y=0)
        H(8, M, five, four; xColorWidth=0.1, yColorWidth=0.05, colorMatrix=reshape(repeat(["red", "blue"], 10), 4, 5), xLabelsPosition="top", maxLegendSize=2,
          main="two\nlines", cex_main=0.9)
        # Where R misplaces things: symbols on the right and at the top, backgrounds of some rows, upright labels with a background.
        p = labeledHeatmap(M, five, four; xSymbols=L5, ySymbols=L4, yLabelsPosition="right", xLabelsPosition="top")
        at(s) = only(q for q in p.pages[1] if q.kind == :text && q.label == s)
        blocks = [q for q in p.pages[1] if q.kind == :rect && q.fill == W._color("red")]
        @test at("D").x[1] >= maximum(maximum(q.x) for q in blocks) && at("b").y[1] >= maximum(maximum(q.y) for q in blocks)
        p = labeledHeatmap(M, L5, L4; showRows=[1, 2], bg_lab_y=["red", "blue", "green", "black"], bg_lab_x="pink", xLabelsAngle=0)
        areas = [q for q in p.pages[1] if q.kind == :rect && q.fill in W._color.(["red", "blue", "green", "black"])]
        @test [q.fill for q in sort(areas; by=q -> -maximum(q.y))] == W._color.(["red", "blue"])
        @test all(q -> all(isfinite, q.x) && all(isfinite, q.y), p.pages[1])
        # A separator before the first column shifts the styles of the others in R.
        lines = [q for q in labeledHeatmap(M, L5, L4; verticalSeparator_x=[0, 2], verticalSeparator_col=["red", "blue"]).pages[1] if q.kind == :lines && q.col in W._color.(["red", "blue"])]
        @test unique(q.col for q in sort(lines; by=q -> q.x[1])) == W._color.(["red", "blue"])
        for bad in (() -> labeledHeatmap(M, L4, L4), () -> labeledHeatmap(M, L5), () -> labeledHeatmap(M, L5, L4; xSymbols=["a"]), () -> labeledHeatmap(M, L5, L4; ySymbols=["a"]),
                    () -> labeledHeatmap(M, L5, L4; showRows=Int[]), () -> labeledHeatmap(M, L5, L4; showCols=Int[]), () -> labeledHeatmap(M, L5, L4; xLabelsPosition="left"),
                    () -> labeledHeatmap(M, L5, L4; textMatrix=["a"]), () -> labeledHeatmap(M, L5, L4; verticalSeparator_x=[6]), () -> labeledHeatmap(M, L5, L4; legendSpace=20))
            @test_throws ArgumentError bad()
        end
        for z in (0.03, 0.3, 0.7, 4, 37)
            quietly(() -> H("z$z", abs.(M) ./ 4 .* z, L5, L4; zlim=(0, z)))
        end
        @test W._auto_ticks(2.0, 2.0) == [2.0]
        B2 = I["B2"]
        p = labeledHeatmap_multiPage(B2, ["c$i" for i in 1:12], ["r$i" for i in 1:26]; main="big "); drawn("pages", p); @test length(p.pages) == length(p.value) == 4
        drawn("pages2", labeledHeatmap_multiPage(M, xl, yl; main="small", signed=false))
        drawn("pages3", labeledHeatmap_multiPage(M, xl, yl; rowsPerPage=[1:3, [4]], colsPerPage=[[1, 5]], addPageNumberToMain=false, textMatrix=tm))
        LB(k, args...; kw...) = (p = labeledBarplot(args...; kw...); drawn("lbar$k", p))
        v = [2, 3.5, 1, 4, 2.2]
        LB(1, v, xl); LB(2, v, xl; colorLabels=true, stdErrors=v ./ 10, main="B", ylim=(0, 6)); LB(3, replace(abs.(M[[1, 3], :]), NaN => 0.0), xl; colorLabels=true, colored=false, cex_lab=0.7)
        LB(4, v, five; setStdMargins=false, xLabelsAngle=90)
        @test_throws ArgumentError labeledBarplot(v, xl[1:2])
        dc = repeat(["red", "blue", "white"], 8)
        drawn("tom1", TOMplot(D, hc, dc)); drawn("tom2", TOMplot(D .^ 2, hc, dc, reverse(dc); terrainColors=true, main="TOM")); drawn("tom3", TOMplot(D, hc; col=blueWhiteRed(9), canvas=canvas(8, 5)))
        @test_throws ArgumentError TOMplot(D, hc, dc, dc[1:3]); @test_throws ArgumentError TOMplot(D, hc, dc[1:3])
        @test_logs (:warn, r"1 or 2 genes") TOMplot(zeros(1, 1), hc)
        genes = ["g$i" for i in 1:24]
        drawn("net1", plotNetworkHeatmap(X, genes[[1:5; 12:16]]; geneNames=genes, power=2))
        drawn("net2", plotNetworkHeatmap(X, genes[20:-1:3]; geneNames=genes, useTOM=false, power=1, networkType="signed", main="N"))
        @test_logs (:warn, r"Not all gene names") plotNetworkHeatmap(X, ["g1", "g2", "g3", "zz"]; geneNames=genes)
        @test_logs (:warn, r"fewer than 3") plotNetworkHeatmap(X, 1:2)
        co = cor(X[:, 1:6])
        drawn("cor1", plotCor(co)); drawn("cor2", plotCor(X[:, 1:6]; new=true, nrgcols=11, labels=string.('a':'f'), labcols=repeat(["red", "blue"], 3), title="T", zlim=(-1, 1)))
        drawn("mat1", plotMat(M))
        drawn("mat2", plotMat(X[1:7, 1:5]; rlabels=["r$i" for i in 1:7], clabels=L5, ccols=["red", "blue", "red", "green", "blue"], rcols=2, title="Mat"))
        @test_throws ArgumentError plotCor(X); @test_throws ArgumentError plotMat(M; rlabels=["a"]); @test_throws ArgumentError plotMat(M; rlabels=L4, rcols=[1, 2])
    end

    @testset "eigengenes" begin
        Z, Z2, mn = I["Z"], I["Z2"], "ME" .* ["blue", "red", "grey", "tan", "pink"]
        drawn("pairs0", plotMEpairs(Z[:, 1:1]; names=["datME"]))
        p = plotMEpairs(Z[:, 1:3]; names=mn[1:3]); drawn("pairs1", p); @test sort(p.value) == sort(mn[1:3])
        drawn("pairs2", plotMEpairs(Z, Z[:, 1] .^ 2; names=mn, main="P")); drawn("pairs3", plotMEpairs(Z[:, 1:2]; names=mn[1:2], clusterMEs=false))
        gone = copy(Z); gone[3, 1] = NaN
        @test length(plotMEpairs(gone; names=mn).value) == 5 && length(plotMEpairs(Z[:, 1]).pages[1]) > 5
        @test_throws ArgumentError plotMEpairs(Z, 1:3)
        MS = MultiData([DataSet(Z; colnames=mn), DataSet(Z2; colnames=mn)])
        EN(k, args...; size=(8, 10), kw...) = drawn("eig$k", quietly(() -> plotEigengeneNetworks(args...; marDendro=(1, 4, 2, 1), canvas=canvas(size...), kw...)))
        EN(1, MS, ["Set A", "Set B"]; marHeatmap=(3, 4, 2, 2))
        EN(2, MS, ["A", "B"]; letterSubPlots=true, colorLabels=false, printAdjacency=true, plotPreservation="hyper", barplotErrors=true)
        EN(3, MS, ["A", "B"]; excludeGrey=false, plotDendrograms=false, signed=false, printAdjacency=true, barplotMeans=false, plotPreservation="both", coloredBarplot=false, Letters="zyxwvut", letterSubPlots=true)
        EN(4, MS, ["A", "B"]; plotAdjacency=false, zlimPreservation=(0.5, 1), printPreservation=true, heatmapColors=greenBlackRed(20), cex_preservation=0.5)
        EN(5, Z, "one"; names=mn, plotHeatmaps=false, size=(5, 4)); EN(6, Z, "one"; names=mn, printAdjacency=true, plotAdjacency=false, cex_adjacency=0.7)
        # With the grey module R leaves out every fifth sample from these trees.
        tree(keep) = [(q.x, q.y) for q in plotEigengeneNetworks(MS, ["A", "B"]; excludeGrey=!keep, marDendro=(1, 4, 2, 1), canvas=canvas(8, 10)).pages[1] if q.kind == :lines && length(q.x) == 4 && minimum(q.y) > 480]
        @test tree(true) == tree(false) && length(tree(true)) == 6
        for bad in (() -> plotEigengeneNetworks(MS, ["A"]), () -> plotEigengeneNetworks(Z, "A"), () -> plotEigengeneNetworks(MS, ["A", "B"]; plotDendrograms=false, plotHeatmaps=false),
                    () -> plotEigengeneNetworks(MS, ["A", "B"]; plotPreservation="x"))
            @test_throws ArgumentError bad()
        end
        colors = [fill("blue", 8); fill("white", 8); fill("grey", 8)]
        p = kMEcomparisonScatterplot(X[1:15, :], X[16:30, :], colors)
        drawn("kme1", p)
        drawn("kme2", kMEcomparisonScatterplot(X, nothing, colors; inA=1:15, inB=16:30, plotAll=true, maxPlot=11, noGrey=false, nameA="one", nameB="two"))
        @test length(p.pages) == 2 && p.value.modules == ["blue", "white"]
        @test count(s -> s.kind == :point, p.pages[1]) == 8 && first(s for s in p.pages[2] if s.kind == :point).col == "#000000"
        @test p.value.kMEA ≈ cor(X[1:15, :], moduleEigengenes(X[1:15, :], colors; excludeGrey=true).eigengenes)
        q = kMEcomparisonScatterplot(X, nothing, colors; inA=1:15, inB=16:30, plotAll=true, maxPlot=11)
        @test q.value.kMEB == p.value.kMEB && count(s -> s.kind == :point, q.pages[1]) == 11
        @test_throws ArgumentError kMEcomparisonScatterplot(X, nothing, colors); @test_throws ArgumentError kMEcomparisonScatterplot(X, X, colors[1:3])
    end
end
