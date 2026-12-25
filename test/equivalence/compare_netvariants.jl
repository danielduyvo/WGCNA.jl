using WGCNA, Test, Logging
isdefined(@__MODULE__, :EquivHarness) || include(joinpath(@__DIR__, "harness.jl"))
using .EquivHarness: loadcases, matches

@testset "network variants" begin
    C = loadcases("netvariants")
    I = C["in"]
    X, M, W, K, S, B, A, E, Z, T = (I[k] for k in ("X", "M", "W", "K", "S", "B", "A", "E", "Z", "T"))
    chk(case, k, got) = (ok = matches(got, C[case][k]); ok || println("    in $case $k"); @test ok)
    nets = ("unsigned", "signed", "signed hybrid")

    chk("adj", "signum", signumAdjacencyFunction(S, 0.5))
    chk("adj", "sigmoid", sigmoidAdjacencyFunction(S))
    chk("adj", "sigmoid2", sigmoidAdjacencyFunction(S; mu=0.3, alpha=5))
    chk("adj", "unsigned1", unsignedAdjacency(M))
    chk("adj", "unsigned2", unsignedAdjacency(M, X[:, 1:4]; power=3))
    chk("adj", "unsigned2b", unsignedAdjacency(M, X[:, 1:4]; corFnc="bicor", corOptions=(maxPOutliers=0.1,)))
    B1 = copy(B)
    foreach(i -> B1[i, i] = 1, axes(B, 1))
    foreach(d -> chk("gtom", "$d", GTOMdist(B; degree=d)), 1:4)
    foreach(d -> chk("gtom", "diag$d", GTOMdist(B1; degree=d)), 1:3)

    for net in nets, (d, x) in (("X", X), ("M", M))
        for s1 in 0:1, bs in (5, 2000)
            chk("vectorTOM", "$net/$d/$s1/$bs", vectorTOM(x, x[:, 3:5]; subtract1=s1 == 1, blockSize=bs, networkType=net, power=3))
        end
        chk("subsetTOM", "$net/$d", subsetTOM(x, [9, 2, 5, 17]; networkType=net, power=4))
    end
    chk("vectorTOM", "bicor", vectorTOM(M, X[:, 3:5] .+ 1; corFnc="bicor"))
    chk("subsetTOM", "one", subsetTOM(X, [3]))
    chk("subsetTOM", "weights", subsetTOM(X, 1:6; weights=W))
    chk("subsetTOM", "const", subsetTOM(K, 1:6))
    chk("subsetTOM", "bicor", subsetTOM(M, repeat([true, false], 11); corFnc="bicor", corOptions=(maxPOutliers=0.2,)))

    tom(k, x; kw...) = chk("tom", k, TOMsimilarityFromExpr(x; kw...))
    for net in nets
        for t in WGCNA._TOM_TYPES, den in ("min", "mean")
            tom("X/$net/$t/$den", X; networkType=net, TOMType=t, TOMDenom=den, power=2)
        end
        for t in ("signed", "signed Nowick", "signed Nowick 2")
            tom("sup/$net/$t", X; networkType=net, TOMType=t, power=1, suppressTOMForZeroAdjacencies=true, suppressNegativeTOM=true)
        end
    end
    tom("default", X)
    tom("missing", M)
    tom("weights", M; weights=W)
    tom("quick", M; quickCor=0.15)
    tom("cosine", X .+ 1; cosineCorrelation=true)
    tom("bicor", M; corType="bicor", maxPOutliers=0.1)
    tom("bicorw", M; corType="bicor", weights=W)
    tom("bicorcos", M .+ 1; corType="bicor", cosineCorrelation=true)
    foreach(fb -> tom("fallback/$fb", Z; corType="bicor", pearsonFallback=fb), ("individual", "all"))

    chk("cc", "A", clusterCoef(A))
    chk("cc", "B", clusterCoef(B))
    chk("cc", "E", clusterCoef(E))

    for (d, x) in (("X", X), ("M", M), ("K", K), ("T", T))
        for net in nets
            chk("nn", "all/$d/$net", nearestNeighborConnectivity(x; nNeighbors=4, type=net, power=2))
        end
        chk("nn", "pool/$d", nearestNeighborConnectivity(x; nNeighbors=3, nLinks=9, blockSize=5))
        chk("nn", "poolseed/$d", nearestNeighborConnectivity(x; nNeighbors=3, nLinks=9, setSeed=4))
        chk("nn", "nopool/$d", nearestNeighborConnectivity(x; nNeighbors=21, nLinks=9, sampleLinks=false))
    end
    ms = MultiData(T, M[1:9, :], X)
    chk("nnMS", "all", nearestNeighborConnectivityMS(ms; nNeighbors=4, power=[2, 3, 4], type="signed"))
    chk("nnMS", "pool", nearestNeighborConnectivityMS(ms; nNeighbors=4, nLinks=10, blockSize=6))
    chk("nnMS", "bicor", nearestNeighborConnectivityMS(ms; nNeighbors=4, corFnc="bicor"))

    # Where R fails, or returns NA throughout.
    @test vec(vectorTOM(X, X[:, 3])) ≈ vectorTOM(X, X[:, 3:4])[:, 1]
    @test vectorTOM(X, X[:, 3:4]; blockSize=21) ≈ vectorTOM(X, X[:, 3:4])
    @test_throws ArgumentError TOMsimilarityFromExpr(K)
    for net in nets, t in ("unsigned", "signed")
        r = TOMsimilarityFromExpr(K; networkType=net, TOMType=t, replaceMissingAdjacencies=true)
        others = setdiff(axes(K, 2), 4)
        @test all(iszero, r[4, others]) && r[4, 4] == 1
        @test r[others, others] ≈ TOMsimilarityFromExpr(K[:, others]; networkType=net, TOMType=t)
    end
    @test vec(nearestNeighborConnectivity(X; nNeighbors=0)) ≈ zeros(22) atol = 1e-12
    @test_throws ArgumentError nearestNeighborConnectivity(X; nNeighbors=22)
    @test_throws ArgumentError GTOMdist(B; degree=1.5)
    @test_throws ArgumentError GTOMdist(2 .* B)
end
