using WGCNA, Test
isdefined(@__MODULE__, :EquivHarness) || include(joinpath(@__DIR__, "harness.jl"))
using .EquivHarness: loadcases, matches

@testset "dendrogram adjustment and hub genes" begin
    C = loadcases("dendrogram")
    I = C["input"]
    X, colors, genes = I["X"], vec(I["colors"]), vec(I["genes"])
    h = hclust(1 .- cor(X); method="average", labels=genes)
    @test h.order == vec(I["order"])
    prs = Int.(I["pairs"])
    @testset "pair $i" for i in axes(prs, 1)
        c, a, b = C["pair$i"], genes[prs[i, 1]], genes[prs[i, 2]]
        @test selectBranch(h, a, b) == vec(c["select"])
        @test reflectBranch(h, a, b).order == vec(c["reflect"])
        @test reflectBranch(h, a, b; both=true).order == vec(c["both"])
        @test swapTwoBranches(h, a, b).order == vec(c["swap"])
        @test swapTwoBranches(h, prs[i, 1], prs[i, 2]).order == vec(c["swappos"])
    end
    @test h.order == vec(I["order"])          # none of the above modifies its input
    H = C["hub"]
    for t in ("signed", "unsigned")
        @test last.(chooseTopHubInEachModule(X, colors; type=t, geneNames=genes)) == vec(H["top.$t"])
        @test last.(chooseTopHubInEachModule(X, colors; type=t, geneNames=genes, omitColors=nothing, power=4)) == vec(H["all.$t"])
        for s in 1:4
            @test last.(chooseOneHubInEachModule(X, colors; numGenes=4, type=t, geneNames=genes, rng=s)) == vec(H["one.$t$s"])
        end
    end
    lab = vec(I["lab"])
    for s in 1:3, (tag, kw) in ("adj" => (;), "reflect" => (useReflections=true, iter=60),
                                "nonopt" => (allowNonoptimalSwaps=true, iter=40))
        @testset "$tag$s" begin
            c = C["$tag$s"]
            r = orderBranchesUsingHubGenes(h; adj=I["adj"], genes=lab, rng=s, kw...)
            @test r.geneTree.order == vec(c["order"])
            @test string.(getfield.(r.changeLog, :iter)) == c["log"][:, 1]
            @test [getfield(l, f) for l in r.changeLog, f in (:swap, :gene1, :gene2)] == c["log"][:, 2:4]
            @test matches([getfield(l, f) for l in r.changeLog, f in (:oldScore, :newScore)], parse.(Float64, c["log"][:, 5:6]); atol=1e-10)
        end
    end
    two = orderBranchesUsingHubGenes(h; adj=I["adj"][1:2, 1:2], genes=vec(I["lab2"]), rng=4,
                                     allowNonoptimalSwaps=true, iter=40)
    @test two.geneTree.order == vec(C["two"]["order"])
    @test string.(getfield.(two.changeLog, :iter)) == C["two"]["log"][:, 1]
    @test getfield.(two.changeLog, :newScore) == parse.(Float64, C["two"]["log"][:, 6])
    @testset "from expression, seed $s" for s in 1:12
        @test orderBranchesUsingHubGenes(h; datExpr=X, colorh=colors, rng=s).geneTree.order == vec(C["expr"]["order$s"])
    end
    @test_throws ArgumentError selectBranch(h, "nope", genes[1])
    u = hclust(1 .- cor(X); method="average")
    @test swapTwoBranches(u, 1, 9).order == swapTwoBranches(h, 1, 9).order
end
