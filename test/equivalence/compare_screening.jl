using WGCNA, Test
isdefined(@__MODULE__, :EquivHarness) || include(joinpath(@__DIR__, "harness.jl"))
using .EquivHarness: loadcases, matches

using Logging
@testset "standardScreeningBinaryTrait and TrueTrait" begin
    C = loadcases("screening")
    fields = ["corPearson" => :corPearson, "t.Student" => :tStudent, "pvalueStudent" => :pvalueStudent,
              "FoldChange" => :FoldChange, "meanFirstGroup" => :meanFirstGroup,
              "meanSecondGroup" => :meanSecondGroup, "SE.FirstGroup" => :SE_FirstGroup,
              "SE.SecondGroup" => :SE_SecondGroup, "AreaUnderROC" => :AreaUnderROC,
              "stat.Kruskal" => :statKruskal, "stat.Kruskal.signed" => :statKruskalSigned,
              "pvaluekruskal" => :pvalueKruskal, "q.Student" => :qStudent, "q.kruskal" => :qKruskal,
              "nPresentSamples" => :nPresentSamples]
    opts = Dict("full" => (kruskalTest=true, qValues=true), "vareq" => (var_equal=true, getAreaUnderROC=false),
                "bicor" => (corFnc="bicor", corOptions=(maxPOutliers=0.1,)),
                "missing" => (kruskalTest=true,), "missingy" => (kruskalTest=true,))
    with_logger(NullLogger()) do
        for (k, c) in C
            startswith(k, "tt.") && continue
            r = standardScreeningBinaryTrait(c["X"], vec(c["y"]); get(opts, k, (;))...)
            @testset "$k $f" for (f, s) in fields
                @test haskey(c, f) == haskey(r, s)
                haskey(c, f) && @test matches(r[s], c[f]; rtol=1e-8)
            end
        end
        opts = Dict("tt.all" => (LeaveOneOut_CV=true, addLinearModel=true), "tt.cor" => (corFnc="cor",),
                    "tt.missing" => (addLinearModel=true,), "tt.noskip" => (skipMissingVariables=false,),
                    "tt.wide" => (addLinearModel=true,))
        for (k, c) in C
            startswith(k, "tt.") || continue
            r = TrueTrait(c["X"], vec(c["y"]); datXtest=get(c, "Xt", nothing), get(opts, k, (;))...)
            @testset "$k $f" for f in setdiff(keys(c), ["X", "y", "Xt"])
                got = foldl((o, s) -> getproperty(o, Symbol(replace(s, "." => "_"))), split(f, "/"); init=r)
                @test matches(got, c[f]; rtol=1e-8)
            end
        end
    end
end
