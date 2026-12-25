using WGCNA, Test, Logging
include("consensusdata.jl")

@testset "consensus kME and representatives" begin
    C = loadcases("consensuskme")
    chk = checker(C)
    I = C["in"]
    function tab(case, k, names, data; kw...)
        @test names == vec(C[case]["$k/names"])
        chk(case, "$k/v", data; kw...)
    end
    # The q-values rest on a smoothing spline, so they agree less closely.
    tol = (rtol=1e-6, atol=1e-9)
    function rp(k, r)
        tab("rp", k, collect(String, string.(keys(r))), reduce(hcat, values(r))[1:9:end, :]; tol...)
    end
    for (m, x, w) in Iterators.product(("all", "rank", "scale"), ("R", "RN"), 0:1)
        for ti in (m == "rank" ? ("average", "min", "max", "first") : ("average",))
            rp("$m $w $x $ti", rankPvalue(I[x]; columnweights=w == 1 ? [1, 2, 3, 0.5] : nothing, ties_method=ti, pValueMethod=m))
        end
    end
    r = rankPvalue(I["R"]; calculateQvalue=false)            # R leaves "Rank" out of these names
    @test replace.(vec(C["rp"]["noq/names"]), r"(Extreme|Low|High)$" => s"\1Rank") == collect(string.(keys(r)))
    chk("rp", "noq/v", reduce(hcat, values(r))[1:9:end, :])
    chk("rp", "qr", qvalue_restricted(vec(I["pv"])); tol...)
    @test all(isnan, qvalue_restricted([0.5, 2.0]))
    @test_throws ArgumentError qvalue_restricted([0.5, 2.0]; trapErrors=false)

    keep = 1:11:300
    lc = vec(I["lc"])
    ck(k, d, l; kw...) = (r = quietly(() -> consensusKME(d, l; kw...)); tab("ck", k, r.names, r.data[keep, :]; tol...); r)
    ck("basic", D, MOD)
    ck("q", D, MOD; consensusQuantile=0.3, getQvalues=true)
    ck("unsigned", D, MOD; signed=false, metaAnalysisWeights=[1, 2, 3])
    ck("colors", D, lc; useModules=["turquoise", "blue", "red"])
    ck("grey", D, MOD; excludeGrey=false, useRankPvalue=false)
    ck("bad", DB, MOD)
    ck("bicor", D, MOD; corAndPvalueFnc=bicorAndPvalue, corComponent="bicor")
    ck("mes", D, MOD; multiEigengenes=multiSetMEs(D; universalColors=MOD, excludeGrey=true, verbose=0), setNames=["u", "v", "w"])
    ck("rank", D, MOD; rankPvalueOptions=(calculateQvalue=true, pValueMethod="all"))
    ck("one", D[1:1], MOD; useRankPvalue=false)
    ck("two", D[1:2], MOD; consensusQuantile=1)
    @test size(consensusKME(D[1:1], MOD).data, 1) == 300                    # an error in R
    @test "Z.kME1.b" in consensusKME(D, ones(Int, 300)).names               # ".b.2" in R

    no = newNetworkOptions()
    sq, fq = co(calibration="single quantile"), co(consensusQuantile=0.5)
    flat, nest = tr(sq, SETS), tr(sq, ["c", tr(fq, ["a", "b"])])
    function hk(k, d, l, t; kw...)
        r = quietly(() -> hierarchicalConsensusKME(d, l, t; includeWeightTypeInColnames=false, kw...))
        names, cols = String[], Vector{Float64}[]
        for (f, n) in ((:Z_kME_inOwnModule, "Z.kME.inOwnModule"), (:maxZ_kME, "maxZ.kME"), (:consKME_inOwnModule, "consKME.inOwnModule"),
                       (:maxConsKME, "maxConsKME"))
            r[f] === nothing || (push!(names, n); push!(cols, r[f]))
        end
        for (f, n) in ((:moduleOfMaxZ_kME, "moduleOfMaxZ.kME"), (:moduleOfMaxConsKME, "moduleOfMaxConsKME"))
            @test (r[f] === nothing) == !haskey(C["hk"], "$k/$n")
            r[f] === nothing || @test r[f][keep] == string.(vec(C["hk"]["$k/$n"]))
        end
        tab("hk", k, vcat(names, r.names), isempty(cols) ? r.data[keep, :] : hcat(reduce(hcat, cols), r.data)[keep, :]; tol...)
        r
    end
    hk("basic", D, MOD, flat; reportWeightType="equal")
    nr = (useRankPvalue=false,)
    hk("nest", D, MOD, nest; nr...)
    hk("all", D, lc, nest; nr..., getFDR=true, getAverageKME=true, getMetaP=true, getSetZ=true, getSetP=true, reportWeightType="DoF")
    hk("unsigned", D, MOD, flat; nr..., signed=false, metaAnalysisWeights=[3, 1, 2], getMetaP=true)
    hk("weights", D, MOD, flat; nr..., multiWeights=DW)
    hk("bad", DB, MOD, nest; nr...)
    hk("one", D, MOD, tr(sq, ["a"]); nr...)
    hk("off", D, MOD, flat; nr..., getOwnModuleZ=false, getBestModuleZ=false, getOwnConsensusKME=false, getBestConsensusKME=false,
       getConsensusKME=false)
    # Defaults and several weightings, which fail in R: rank p-values must be those of consensusKME for each weighting.
    r = hierarchicalConsensusKME(D, MOD, flat; reportWeightType=["equal", "DoF"])
    q = consensusKME(D, MOD)
    col(t, n) = t.data[:, findfirst(==(n), t.names)]
    for (a, b) in (("equalWeights", "equalWeights"), ("DoFWeights", "DoFWeights"))
        @test col(r, "pValueLowScale.ME3.$a") == col(q, "pValueLowScale.ME3.$b")
    end
    @test col(r, "meta.Z.equalWeights.kME2") == col(q, "meta.Z.equalWeights.kME2")
    @test "meta.Z.rootDoFWeights.kME1" in hierarchicalConsensusKME(D, MOD, flat).names

    g, id = string.(vec(I["g"])), GENES
    DM = MultiData([DataSet(I["M$s"]; colnames=GENES) for s in 1:3], SETS)
    function cr(k, d; kw...)
        r = consensusRepresentatives(d, g, id; kw...)
        @test hcat(r.representatives.group, r.representatives.selectedColID) == C["cr"]["$k/r"]
        chk("cr", "$k/d", r.representativeData[2].data[1:3, :])
        @test sort(id[r.varSelected]) == sort(r.representatives.selectedColID)
    end
    for m in ("MaxMean", "maxVariance", "MinMean", "absMinMean", "absMaxMean"), (ro, R) in ((false, "FALSE"), (true, "TRUE"))
        cr("$m $R", D; method=m, statisticFncArguments=(robust=ro,))
        cr("$m $R nohub", DM; method=m, useGroupHubs=false, minProportionPresent=0.9, statisticFncArguments=(robust=ro,))
    end
    cr("full", D; calibration="full quantile", consensusQuantile=0.5, connectivityPower=4)
    cr("missing", DM)
    cr("fun", D; method="function", selectionStatisticFnc=(x; k) -> sum(x; dims=1) .^ k, statisticFncArguments=(k=3,))
    cr("fullnohub", DM; calibration="full quantile", useGroupHubs=false, consensusQuantile=0.3, minProportionPresent=0.8)
    DT = MultiData(map(x -> DataSet(copy(x.data); colnames=GENES), D), SETS)
    for x in DT, k in unique(g)
        v = findall(==(k), g)
        x.data[:, v[end]] = x.data[:, v[1]]
    end
    cr("ties", DT)
    cr("tiesnohub", DT; useGroupHubs=false)
    for q in (0, 0.5), (m, R) in ((1, "1"), (0.95, "0.95"), (0.8, "0.8"))
        chk("cr", "few $q $R", selectFewestConsensusMissing(DM, id, g; minProportionPresent=m, consensusQuantile=q))
    end
end
