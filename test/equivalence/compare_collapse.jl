using WGCNA, Test
isdefined(@__MODULE__, :EquivHarness) || include(joinpath(@__DIR__, "harness.jl"))
using .EquivHarness: loadcases, matches

using Logging
@testset "collapseRows and overlapTableUsingKME" begin
    C = loadcases("collapse")
    I = C["input"]
    D, DN, K = I["D"], I["DN"], I["K"]
    g, id, gb = vec(I["g"]), vec(I["id"]), [x == "NA" ? missing : x for x in vec(I["gb"])]
    cases = Dict{String,Any}(m => (D, g, (method=m,)) for m in
                 ("MaxMean", "maxRowVariance", "MinMean", "absMinMean", "absMaxMean", "Average", "ME"))
    merge!(cases, Dict("function" => (D, g, (method="function", methodFunction=x -> vec(maximum(x; dims=1)))),
        "conn" => (D, g, (connectivityBasedCollapsing=true,)),
        "conn4" => (D, g, (connectivityBasedCollapsing=true, connectivityPower=4)),
        "missing" => (DN, g, (;)), "missingkeep" => (DN, g, (selectFewestMissing=false,)),
        "missingconn" => (DN, g, (connectivityBasedCollapsing=true, selectFewestMissing=false)),
        "blank" => (D, gb, (;)), "lonely" => (I["DL"], g, (;)), ("thresh$t" => (D, g, (thresholdCombine=t,)) for t in (0.5, 0.8, 0.9))...))
    with_logger(NullLogger()) do
        @testset "$k" for (k, (d, grp, kw)) in cases
            r = collapseRows(d, grp, id; kw...)
            @test matches(r.datETcollapsed, C[k]["out"])
            @test r.rowNames == vec(C[k]["rows"])
            @test r.group2row == C[k]["g2r"]
            @test r.selectedRow == (vec(C[k]["sel"]) .== 1)
        end
    end
    # The same rows in another order give the same result.
    p = reverse(1:length(id))
    @test collapseRows(D[p, :], g, id; rowNames=id[p]).datETcollapsed == collapseRows(D, g, id).datETcollapsed
    for (k, cols) in ("kme" => 1:3, "kme2" => 2:3)
        r = collapseRowsUsingKME(K, g; Pin=id, kMEcols=cols)
        @test r.MMcollapsed == C[k]["out"] && r.group2Row == C[k]["g2r"]
        @test r.selectedRow == (vec(C[k]["sel"]) .== 1)
    end
    kn = vec(I["kn"])
    names = (geneNames1=vec(I["n1"]), geneNames2=vec(I["n2"]), name1="A", name2="B")
    expr = (I["X1"], I["X2"])
    ov = ["ov.assigned" => (expr, (;)), "ov.grey" => (expr, (omitGrey=false,)),
          "ov.kme" => (expr, (cutoffMethod="kME", cutoff=0.6)),
          "ov.num" => (expr, (cutoffMethod="numGenes", cutoff=15)),
          "ov.p" => (expr, (cutoffMethod="pvalue", cutoff=0.01)),
          "ov.table" => ((I["k1"], I["k2"]), (cutoffMethod="kME", cutoff=0.5, datIsExpression=false, modules1=kn, modules2=kn))]
    @test Set(vcat(collect(keys(cases)), first.(ov), "input", "kme", "kme2")) == Set(keys(C))
    @testset "$k" for (k, ((d1, d2), kw)) in ov
        r = overlapTableUsingKME(d1, d2, vec(I["c1"]), vec(I["c2"]); names..., kw...)
        @test matches(r.PvaluesHypergeo, C[k]["p"]; atol=1e-14)
        @test r.rowNames == vec(C[k]["rows"]) && r.colNames == vec(C[k]["cols"])
        @test r.AllCommonGenes == vec(C[k]["common"])
        @test first.(r.OverlappingGenes) == vec(C[k]["names"])
        @test join.(last.(r.OverlappingGenes), ",") == vec(C[k]["overlap"])
    end
end
