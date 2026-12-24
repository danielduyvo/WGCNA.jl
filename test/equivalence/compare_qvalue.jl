using WGCNA, Test
isdefined(@__MODULE__, :EquivHarness) || include(joinpath(@__DIR__, "harness.jl"))
using .EquivHarness: loadcases, matches

@testset "qvalue, small p-values, large overlap tables" begin
    C = loadcases("qvalue")
    opts = Dict("default" => (;), "df5" => (smooth_df=5,), "df2" => (smooth_df=2.2,),
                "log" => (smooth_log_pi0=true,), "lam60" => (lambda=[i * (0.9 / 59) for i in 0:59],),
                "lam7" => (lambda=[0.05, 0.1, 0.3, 0.35, 0.5, 0.7, 0.8],), "fixed" => (lambda=0.5,),
                "robust" => (robust=true,), "boot" => (pi0_method="bootstrap", rng=77))
    for (k, c) in C
        haskey(c, "p") && !haskey(c, "l1") || continue
        for (tag, kw) in opts
            @testset "$k $tag" begin
                if isnan(c["$tag.pi0"][1])
                    @test_throws ArgumentError qvalue(vec(c["p"]); kw...)
                else
                    q = qvalue(vec(c["p"]); kw...)
                    @test matches(q.pi0, c["$tag.pi0"]; rtol=1e-8)
                    @test matches(q.qvalues, c["$tag.q"]; rtol=1e-8, atol=0)
                end
            end
        end
    end
    for a in ("two.sided", "less", "greater")
        p = corAndPvalue(C["cor"]["X"]; alternative=a).p
        for i in axes(p, 1)
            p[i, i] = NaN
        end
        # Relative only. A correlation this near 1 loses digits in 1 - r^2 itself.
        @test matches(p, C["cor"][a]; rtol=1e-6, atol=0)
    end
    o = C["overlap"]
    t = overlapTable(Int.(vec(o["l1"])), Int.(vec(o["l2"])))
    @test t.countTable == o["count"]
    @test matches(t.pTable, o["p"]; atol=0)
    @test matches(overlapTable(Int.(vec(o["l1"])), Int.(vec(o["l2"])); log_p=true).pTable, o["logp"]; atol=1e-13)
end
