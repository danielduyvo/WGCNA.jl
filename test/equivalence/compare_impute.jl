using WGCNA, Test
isdefined(@__MODULE__, :EquivHarness) || include(joinpath(@__DIR__, "harness.jl"))
using .EquivHarness: loadcases, matches

using Logging
@testset "impute.knn and its callers" begin
    C = loadcases("impute")
    ran = 0
    with_logger(NullLogger()) do
        for (k, c) in C
            haskey(c, "x") && haskey(c, "out") || continue
            kw = (; (Symbol(o) => Int(c[o][1]) for o in ("k", "maxp") if haskey(c, o))...)
            @testset "$k" begin
                @test matches(impute_knn(c["x"]; kw...), c["out"])
            end
            ran += 1
        end
        e = C["eigengenes"]
        me = moduleEigengenes(e["x"], vec(e["colors"]))
        @test matches(me.eigengenes, e["ME"])
        @test matches(me.averageExpr, e["AE"])
        @test matches(me.varExplained, e["VE"])
        e = C["singlegene"]
        me = moduleEigengenes(e["x"], vec(e["colors"]))
        @test matches(me.eigengenes, e["ME"])
        @test me.isHub == (vec(e["isHub"]) .== 1)
        e = C["hub"]
        me = moduleEigengenes(e["x"], fill("blue", 8); impute=false)
        @test me.isHub == (vec(e["isHub"]) .== 1)
        @test matches(me.eigengenes, e["ME"])
        @test matches(me.varExplained, e["VE"])
        for n in (1, 3)
            @test matches(removePrincipalComponents(C["removepc"]["x"], n), C["removepc$n"]["out"])
        end
    end
    @test ran == 9
    X = [1.0 NaN; 2.0 NaN; 3.0 NaN; 4.0 NaN; 5.0 1.0]
    @test_throws ArgumentError impute_knn(permutedims(hcat(permutedims(X), permutedims(X))); colmax=0.5)
end
