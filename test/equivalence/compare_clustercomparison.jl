using WGCNA, Test, Logging
isdefined(@__MODULE__, :EquivHarness) || include(joinpath(@__DIR__, "harness.jl"))
using .EquivHarness: loadcases, matches

@testset "cluster comparison" begin
    C = loadcases("clustercomparison")
    I = C["in"]
    quietly(f) = with_logger(f, NullLogger())
    function chk(case, k, got; kw...)
        ok = matches(got, C[case][k]; kw...)
        ok || println("    in $case $k")
        @test ok
    end
    a, b = Int.(vec(I["a"])), Int.(vec(I["b"]))
    for t in 1:4, u in (0, 2, 99)
        r = coClustering(a, b; tupletSize=t, unassignedLabel=u)
        @test r.modules == filter(!=(u), 0:6)
        chk("cc", "$t $u", r.values)
        t == 4 && continue
        p = coClustering_permutationTest(a, b; tupletSize=t, nPermutations=6, unassignedLabel=u, randomSeed=t)
        for f in (:observed, :Z, :permuted_mean, :permuted_sd, :permuted_cc)
            chk("cc", "$t $u $(replace(string(f), '_' => '.'))", p[f])
        end
    end
    chk("cc", "colors", coClustering(labels2colors(a), labels2colors(b); unassignedLabel="grey").values)
    an, bn = Vector{Union{Missing,Int}}(a), Vector{Union{Missing,Int}}(b)
    an[[3, 50]] .= missing
    bn[[9, 50]] .= missing
    chk("cc", "na", coClustering(an, bn).values)
    @test all(coClustering(a, ones(Int, 150)).values[1:5] .== 1)            # an error in R
    @test_throws ArgumentError coClustering(a, b[1:9])
    for i in 1:5, adjust in (true, false)
        chk("ri", "$i $(uppercase(string(adjust)))", randIndex(C["ri"]["$i tab"]; adjust=adjust))
    end

    function am(k, args...; kw...)
        r = quietly(() -> accuracyMeasures(args...; kw...))
        @test r.Measure == vec(C["am"]["$k/n"])
        chk("am", "$k/v", Float64.(r.Value[1:min(12, end)]))
        haskey(C["am"], "$k/l") && @test string.(r.Value[13:14]) == vec(C["am"]["$k/l"])
    end
    p, o = Int.(vec(I["p"])), Int.(vec(I["o"]))
    on = Vector{Union{Missing,Int}}(o)
    on[4] = missing
    pc, oc = ["no", "yes"][p], ["no", "yes"][o]
    am("bin", p, o); am("binna", p, on); am("char", pc, oc)
    am("pos", pc, oc; positiveLevel="yes", negativeLevel="no")
    am("onesided", ones(Int, 40), o; levels=1:2); am("none", ones(Int, 5), ones(Int, 5); levels=1:2)
    am("table", I["tb"]; levels=["u", "v"])
    am("quant", vec(I["x"]), vec(I["y"])); am("quant2", p, o; type="quantitative"); am("quant3", [1, 2, 3, 3], [2, 2, 5, 1])
    @test_throws ArgumentError accuracyMeasures(p)
    @test_throws ArgumentError accuracyMeasures(I["tb"])
    @test_throws ArgumentError accuracyMeasures(p, o; positiveLevel=3)
    @test_throws ArgumentError accuracyMeasures([1 -1; 2 2]; levels=1:2)
    @test_throws ArgumentError accuracyMeasures([1, 2, 3], [1, 2, 3]; type="binary")

    D = MultiData([DataSet(I["X$s"]; colnames=["g$i" for i in 1:70]) for s in 1:3], ["a", "b", "c"])
    E = multiSetMEs(D; universalColors=Int.(vec(I["m"])), verbose=0)
    L = ["a", "b", "c"]
    for g in ("0", "2", "zz"), x in (true, false)
        k = "$g $(uppercase(string(x)))"
        r = correlationPreservation(E, L; excludeGrey=x, greyLabel=g)
        @test r.names == vec(C["cp"]["$k names"])
        @test r.modules == vec(C["cp"]["$k rows"])
        chk("cp", k, r.data)
        for m in ("absolute", "hyp")
            chk("sp", "$k $m", setCorrelationPreservation(E, L; excludeGrey=x, greyLabel=g, method=m))
        end
    end
    @test_throws ArgumentError correlationPreservation(E, L[1:2])
    @test_throws ArgumentError setCorrelationPreservation(E, L; method="other")

    function pn(k; kw...)
        r = preservationNetworkConnectivity(D; kw...)
        for f in propertynames(r)
            f === :pairs || chk("pn", "$k $f", r[f]; atol=1e-8)     # R subtracts 1 from sums that can be 1 + 1e-8
        end
        r
    end
    @test pn("basic").pairs == ["1 vs 2", "1 vs 3", "2 vs 3"]
    pn("signed"; networkType="signed", power=3, weightPower=1, blockSize=33)
    @test all(isnan, pn("hybrid"; networkType="signed hybrid").completeHyperbolic)
    pn("links"; nLinks=25); pn("sample"; sampleLinks=true, nLinks=200, setSeed=3)
    pn("sets"; useSets=[3, 1], useGenes=11:50, corFnc="bicor"); pn("bicor"; corFnc="bicor", corOptions=(maxPOutliers=0.1,))
    @test preservationNetworkConnectivity(D; blockSize=69).complete ≈ preservationNetworkConnectivity(D; nThreads=1).complete   # an error in R
    @test_throws ArgumentError preservationNetworkConnectivity(D; useSets=[1])

    ME = I["E"]
    for w in 0:1, x in 0:1
        chk("km", "$w $x", signedKME(x == 1 ? I["XN"] : I["X1"], ME; exprWeights=w == 1 ? I["W"] : nothing))
    end
    chk("km", "bicor", signedKME(I["XN"], ME; corFnc="bicor", corOptions=(maxPOutliers=0.1,)))
    V = ones(20, 6)
    @test signedKME(I["X1"], ME; MEWeights=V) ≈ signedKME(I["X1"], ME)
    V[1:4, 2] .= 0
    K = signedKME(I["X1"], ME; MEWeights=V)
    @test K[:, 1] ≈ signedKME(I["X1"], ME)[:, 1] && !(K[:, 2] ≈ signedKME(I["X1"], ME)[:, 2])
end
