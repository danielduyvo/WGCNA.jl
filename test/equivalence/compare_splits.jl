using WGCNA, Test
isdefined(@__MODULE__, :EquivHarness) || include(joinpath(@__DIR__, "harness.jl"))
using .EquivHarness: loadcases, matches

@testset "branch splits" begin
    C = loadcases("splits")
    X, R, L = C["in"]["X"], C["in"]["R"], Int.(C["in"]["L"])
    chk(case, k, got) = (ok = matches(got, C[case][k]); ok || println("    in $case $k"); @test ok)
    pairs = Dict(k => (Int.(vec(C["pairs"][k * "1"])), Int.(vec(C["pairs"][k * "2"])))
                 for k in ("ab", "ac", "same", "small", "bc", "tiny"))
    D = 1 .- abs.(cor(X))
    M = MultiData(X[1:12, :], X[10:25, :], X[15:30, :])
    for (k, (a, b)) in pairs
        for (tag, kw) in (("", (;)), ("/s", (signed=true, discardProp=0, nConsideredPCs=2)),
                          ("/c", (minCentralProp=0.4, discardProp=0.1, nConsideredPCs=4)))
            r = branchSplit(X, a, b; kw...)
            chk("split", "$k$tag/v", [r.criterion, r.split])
            chk("split", "$k$tag/middle", something(r.middleCounts, ["none"]))
            for i in 1:2
                chk("split", "$k$tag/counts$i", r.histograms[i].counts)
                chk("split", "$k$tag/mids$i", r.histograms[i].mids)
            end
            @test branchSplit(X, a, b; kw..., getDetails=false) == r.split
        end
        for (m, d) in (("D", D), ("R", R)), (u, us) in ((0.1, "0.1"), (0.25, "0.25"), (1, "1")), mn in (3, 5, 12)
            r = branchSplit_dissim(d, a, b, u; minNumberInSplit=mn, getDetails=true)
            chk("dissim", "$m/$k/$us/$mn", vcat(r.split, values(r.distances)...))
        end
        for (ig, s) in ((0, "0"), ([0, 2], "0+2"), (99, "99"))
            chk("stab", "$k/$s", [f(a, b, L; ignoreLabels=ig) for f in (branchSplitFromStabilityLabels,
                branchSplitFromStabilityLabels_prediction, branchSplitFromStabilityLabels_individualFraction)])
        end
        g(; kw...) = mtd_branchEigengeneDissim(M, a, b; kw...)
        chk("mtd", k, [g(), g(consensusQuantile=0.3), g(consensusQuantile=0.3, reproduceQuantileError=true), g(signed=false)])
    end
    G = C["edge"]
    for nb in (3, 5, 9)
        @test WGCNA._hist_counts(vec(G["x$nb"]), vec(G["br$nb"])) == vec(G["n$nb"])
    end
    for (name, ties) in (("stats", true), ("matrixStats", false))
        @test [WGCNA._quantile_edge(G["qv"][:, j], p; ties=ties) for p in vec(G["qp"]), j in 1:3] == G[name]
    end
    @test G["stats"] != G["matrixStats"]

    flat = fill(0.5, 20, 20)
    chk("dissim", "flat", branchSplit_dissim(flat, 1:9, 10:20, 0.3))
    flat[1:9, 10:20] .= 0.9
    flat[10:20, 1:9] .= 0.9
    chk("dissim", "tied", branchSplit_dissim(flat, 1:9, 10:20, 0.3))   # every gene is selected, none remain

    # R fails when a single gene is selected.
    r = branchSplit_dissim(D, 1:10, 101:110, 0.1; minNumberInSplit=1, getDetails=true)
    @test r.split == Inf && all(d -> length(d) == 1 && isfinite(d[1]), values(r.distances))
    @test_throws ArgumentError branchSplit_dissim(D, Int[], 1:3, 0.1)
end
