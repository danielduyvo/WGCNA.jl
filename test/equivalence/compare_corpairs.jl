using WGCNA, Test
isdefined(@__MODULE__, :EquivHarness) || include(joinpath(@__DIR__, "harness.jl"))
using .EquivHarness: loadcases, matches

# The references use pairwise-complete observations; the default refuses missing values.
cor(x...; use="pairwise.complete.obs", kw...) = WGCNA.cor(x...; use=use, kw...)
bicor(x...; use="pairwise.complete.obs", kw...) = WGCNA.bicor(x...; use=use, kw...)

@testset "cor and bicor pairs" begin
    for (k, c) in loadcases("corpairs")
        X, Y = c["x"], c["y"]
        @testset "$k $f" for f in setdiff(keys(c), ["x", "y"])
            part = split(f, "/")
            got = if f == "cor"
                cor(X)
            elseif f == "cor2"
                cor(X, Y)
            elseif f == "bicor/robustXF"
                bicor(X; robustX=false)
            else
                kw = (pearsonFallback=part[2], maxPOutliers=parse(Float64, part[3]))
                part[1] == "bicor" ? bicor(X; kw...) :
                    bicor(X, Y; robustX=part[4][1] == 'T', robustY=part[4][2] == 'T', kw...)
            end
            @test matches(got, c[f]; atol=1e-12)
            @test all(v -> isnan(v) || -1 <= v <= 1, got)
        end
    end
end
