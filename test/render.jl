# Renders plots with Makie and checks the files. CairoMakie is not a dependency, so this is not part of Pkg.test().
# Run it in an environment that has both WGCNA (`Pkg.develop`) and CairoMakie: julia --project=<env> test/render.jl
using WGCNA, CairoMakie, Test
@testset "rendering" begin
    X = [sin(i * j) + (j <= 10) * cos(2i) for i in 1:20, j in 1:26]
    colors = [fill("blue", 10); fill("grey", 16)]
    mktempdir() do dir
        tree = hclust(1 .- WGCNA.cor(X); method="average")
        for (k, p) in enumerate((plotDendroAndColors(tree, colors, "Module"; rowText=colors, addGuide=true), TOMplot(1 .- WGCNA.cor(X), tree, colors),
                                 labeledHeatmap(X[1:3, 1:4], ["MEblue", "MEred", "a", "b"], ["x", "y", "z"]; textMatrix=fill("1\n2", 3, 4)),
                                 verboseScatterplot(X[:, 1], X[:, 2]; abline=true, pch=21, bg="orange"), verboseBoxplot(X[:, 1], repeat(["a", "b"], 10))))
            for ext in ("png", "pdf", "svg")
                file = joinpath(dir, "$k.$ext")
                @test savePlot(file, p) == [file] && filesize(file) > 3000
            end
            @test size(plotFigure(p).scene) == (p.width, p.height)
        end
        pages = labeledHeatmap_multiPage(X, string.(1:26), string.(1:20))
        @test length(pages.pages) > 1 && basename.(savePlot(joinpath(dir, "m.pdf"), pages)) == ["m-$i.pdf" for i in eachindex(pages.pages)]
        @test sprint(show, MIME"image/svg+xml"(), pages)[1:5] == "<?xml"
    end
end
