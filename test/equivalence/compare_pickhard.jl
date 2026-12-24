using WGCNA, Test
isdefined(@__MODULE__, :EquivHarness) || include(joinpath(@__DIR__, "harness.jl"))
using .EquivHarness: loadcases, matches

@testset "pickHardThreshold" begin
    C = loadcases("pickhard")
    X, S = C["input"]["X"], C["input"]["S"]
    S0 = copy(S)
    for (k, d, kw) in (("default", X, (;)),
                       ("bicor", X, (corFnc="bicor", moreNetworkConcepts=true,
                                     cutVector=[0.2 + 0.1i for i in 0:4], RsquaredCut=0.3)),
                       ("similarity", S, (dataIsExpr=false, RsquaredCut=0.5)),
                       ("nocut", X, (RsquaredCut=0.9999, removeFirst=true, nBreaks=8)))
        @testset "$k" begin
            r = pickHardThreshold(d; kw...)
            @test matches(r.fitIndices, C[k]["fit"]; atol=1e-14)
            @test matches(r.cutEstimate, C[k]["cut"])
        end
    end
    @test S == S0
end
