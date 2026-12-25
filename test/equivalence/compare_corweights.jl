using WGCNA, Test
isdefined(@__MODULE__, :EquivHarness) || include(joinpath(@__DIR__, "harness.jl"))
using .EquivHarness: loadcases, matches

# The references use pairwise-complete observations; the default refuses missing values.
cor(x...; use="pairwise.complete.obs", kw...) = WGCNA.cor(x...; use=use, kw...)
bicor(x...; use="pairwise.complete.obs", kw...) = WGCNA.bicor(x...; use=use, kw...)

@testset "weights and cosine" begin
    C = loadcases("corweights")
    w = C["w"]
    # The generator's Inf weight is stored as NA; both mean "drop this observation".
    wx = Dict("mat" => w["mat"], "vec" => vec(w["vec"]), "na" => w["na"])
    wy = Dict("mat" => w["mat"][:, 1:3], "vec" => vec(w["vecy"]), "na" => w["na"][:, 1:3])
    on(s) = s == "1"
    @testset "$k" for k in ("full", "miss")
        c = C[k]
        X, Y = c["x"], c["y"]
        for f in setdiff(keys(c), ["x", "y"])
            p = split(f, "/")
            got = if p[1] == "wcor"
                cor(X; weights_x=wx[p[2]], quick=parse(Float64, p[3]), cosine=on(p[4]))
            elseif p[1] == "wcor2"
                cor(X, Y; weights_x=p[5] == "y" ? nothing : wx[p[2]], weights_y=p[5] == "x" ? nothing : wy[p[2]],
                    quick=parse(Float64, p[3]), cosineX=on(p[4]), cosineY=on(p[6]))
            elseif p[1] == "cor"
                cor(X; quick=parse(Float64, p[2]), cosine=on(p[3]))
            elseif p[1] == "cor2"
                cor(X, Y; quick=parse(Float64, p[2]), cosineX=on(p[3]), cosineY=on(p[4]))
            elseif p[1] == "bicor"
                bicor(X; quick=parse(Float64, p[2]), cosine=on(p[3]), maxPOutliers=parse(Float64, p[4]))
            elseif p[1] == "bicor2"
                bicor(X, Y; quick=parse(Float64, p[2]), cosineX=on(p[3]), maxPOutliers=parse(Float64, p[4]),
                      cosineY=on(p[5]), robustX=on(p[6]))
            elseif p[1] == "nonrobust"
                bicor(X; quick=0.2, cosine=true, robustX=false)
            elseif p[1] == "cor1"
                cor1(X)
            elseif f == "adj/distance"
                adjacency(X; type="distance")
            else
                p[4] == "all" ? adjacency(X; type=p[2], weights=wx[p[3]]) :
                    adjacency(X; type=p[2], weights=wx[p[3]], selectCols=[4, 2], power=3)
            end
            ok = matches(got, c[f]; atol=1e-12)
            ok || println("    in $k $f")
            @test ok
        end
    end
    X, Y = C["miss"]["x"], C["miss"]["y"]
    @test isequal(corFast(X, Y; use="pairwise.complete.obs"), cor(X, Y))
    @test isequal(corFast(C["full"]["x"]), cor(C["full"]["x"]))
    @test_throws ArgumentError cor1(X)
    @testset "result does not depend on threads" for f in (cor, bicor)
        @test isequal(f(X; nThreads=1), f(X; nThreads=4))
        @test isequal(f(X, Y; nThreads=1), f(X, Y; nThreads=4))
    end
    @testset "constant columns never throw" begin
        K = C["const"]["x"]
        for f in (cor, bicor), j in axes(K, 2)
            @test size(f(hcat(K[:, j], collect(1.0:20)))) == (2, 2)
        end
        @test all(isnan, cor(fill(2.0, 7, 2)))
    end
    A = C["full"]["x"]
    @test_throws ArgumentError cor(A; weights_x=-w["mat"])
    @test_throws ArgumentError cor(A; weights_x=ones(3))
    @test_throws ArgumentError adjacency(A; corFnc="bicor", weights=w["mat"])
    @test adjacency(A; corFnc=(x; use) -> cor(x), power=2) == adjacency(A; power=2)
end
