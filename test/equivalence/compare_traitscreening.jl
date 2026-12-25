using WGCNA, Test, Logging, Random
isdefined(@__MODULE__, :EquivHarness) || include(joinpath(@__DIR__, "harness.jl"))
using .EquivHarness: loadcases, matches

const C = loadcases("traitscreening")
const I = C["in"]
quietly(f) = with_logger(f, NullLogger())
vec_(k) = vec(I[k])
function same(case, k, got; kw...)
    ok = matches(got, C[case][k]; kw...)
    ok || println("    in $case $k")
    @test ok
end
# A NamedTuple of columns against a data frame; `names_` translates to R's column names.
columns(r) = reduce(hcat, [Float64.(x) for x in values(r)])
rname(s) = replace(string(s), "_" => ".")
function table(case, k, r; drop=(:ID,), kw...)
    r = Base.structdiff(r, NamedTuple{Tuple(d for d in drop if haskey(r, d))}(Tuple(0 for d in drop if haskey(r, d))))
    @test rname.(collect(keys(r))) == vec(C[case]["$k/names"])
    for (j, f) in enumerate(keys(r))
        ok = matches(r[f], reshape(C[case]["$k/v"], :, length(r))[:, j]; kw...)
        ok || println("    in $case $k, column $f")
        @test ok
    end
end
const TIMES = Dict(k => vec_(k) for k in ("tm", "tied", "tn", "close", "big"))
const EVENTS = Dict("ev" => vec_("ev"), "en" => vec_("en"), "all" => ones(70))
const Z = I["Z"]

@testset "trait screening" begin
    @testset "Cox models" begin
        for (a, t) in TIMES, (b, e) in EVENTS
            res(X...) = (r = coxRegressionResiduals(t, e, X...); hcat(r.martingale, r.deviance))
            same("cox", "$a $b null", res(); atol=1e-7)
            same("cox", "$a $b one", res(Z[:, 1]); atol=1e-7)
            same("cox", "$a $b many", res(Z[:, [1, 2, 6, 7, 8, 9]]); atol=1e-7)
            table("censored", "$a $b fast", quietly(() -> standardScreeningCensoredTime(t, e, Z)); rtol=1e-6, atol=1e-9)
        end
        t, e = TIMES["tied"], EVENTS["ev"]
        x = Z[:, 1]
        same("cox", "redundant", (r = coxRegressionResiduals(t, e, hcat(x, 2x .+ 1, Z[:, 2], x - Z[:, 2])); hcat(r.martingale, r.deviance)); atol=1e-7)
        g = Union{Missing,String}[["u", "v", "w"][1 + i % 3] for i in 1:70]
        g[5] = missing
        r = coxRegressionResiduals(t, e, (g=g, a=x, l=Z[:, 6] .== 1))
        same("cox", "text", hcat(r.martingale, r.deviance); atol=1e-7)
        # Other codes for the event. R's screening is wrong for 1/2.
        for code in (e .+ 1, e .== 1, Union{Missing,Int}[Int(v) for v in e])
            @test isequal(coxRegressionResiduals(t, code, x), coxRegressionResiduals(t, e, x))
            @test isequal(standardScreeningCensoredTime(t, code, Z), standardScreeningCensoredTime(t, e, Z))
        end
        @test all(isnan, quietly(() -> coxRegressionResiduals(t, 5 .* e .+ 2)).martingale)
        @test_throws ArgumentError coxRegressionResiduals(t, e[1:5])
        @test_throws ArgumentError coxRegressionResiduals(t, e, x[1:5])

        # The coefficient of column 12 tends to infinity; its value there is where the iteration stops.
        # Its standard error amplifies rounding, so only the well-determined statistics are compared.
        slow(k, r) = (names_ = keys(r); for (j, f) in enumerate(names_)
            ref = C["censored"]["$k/v"]
            ref = reshape(ref, :, length(vec(C["censored"]["$k/names"])))[:, j]
            keep = f in (:pvalueWald, :qvalueWald, :HazardRatio, :CI_LowerLimitHR, :CI_UpperLimitHR) ? setdiff(1:length(ref), findall(==(12), COLUMN[length(ref)])) : 1:length(ref)
            ok = matches(Float64.(r[f])[keep], ref[keep]; rtol=2e-6, atol=1e-8)
            ok || println("    in censored $k, column $f")
            @test ok
        end)
        COLUMN = Dict(45 => 1:45, 60 => zeros(60), 41 => Int.(vec_("whole")))
        for a in ("tm", "tied", "tn", "close"), b in ("ev", "en"), q in (false, true)
            r = quietly(() -> standardScreeningCensoredTime(TIMES[a], EVENTS[b], Z; fastCalculation=false, qValues=q))
            key = "$a $b $(q ? "TRUE" : "FALSE")"
            @test rname.(keys(r))[2:end] |> collect == vec(C["censored"]["$key/names"])
            slow(key, Base.structdiff(r, (ID=0,)))
        end
        r = quietly(() -> standardScreeningCensoredTime(TIMES["tm"][11:24], EVENTS["ev"][11:24], I["H"]; fastCalculation=false, qValues=false))
        slow("halved", Base.structdiff(r, (ID=0,)))
        one = Z .+ 0.0
        one[4, 2] = NaN                         # leaves column 2 without events
        r = quietly(() -> standardScreeningCensoredTime(TIMES["tm"], 1:70 .== 4, one; fastCalculation=false, qValues=false))
        ref = reshape(C["censored"]["noevents/v"], 45, :)
        @test matches(r.pvalueLogrank, ref[:, 2]; rtol=1e-6) && matches(r.C_index, ref[:, 8])
        @test r.pvalueLogrank[2] == 1 && all(isnan, ref[2, [1, 5, 6, 7]]) && all(isnan, (r.pvalueWald[2], r.HazardRatio[2], r.CI_LowerLimitHR[2], r.CI_UpperLimitHR[2]))
        f = WGCNA._coxfit(hcat(x, 2x .+ 1, Z[:, 2]), WGCNA._RiskSets(t, e, 1:70))
        @test isnan.(f.coef) == [false, true, false]
        W = Z[:, COLUMN[41]]
        for (k, a, q, pr) in (("dichot", "tied", false, 0.1:0.2:0.9), ("dichot2", "tm", true, [0.25, 0.02, 0.99]))
            r = quietly(() -> standardScreeningCensoredTime(TIMES[a], e, W; fastCalculation=false, qValues=q, dichotomizationResults=true, percentiles=pr))
            slow(k, Base.structdiff(r, (ID=0, MinimumDichotPvalue=0, pValuesDichotomized=0)))
            ref = reshape(C["censored"]["$k/v"], 41, :)
            m = size(ref, 2) - length(pr)
            # R reports an infinite minimum where every split is constant.
            @test matches(r.MinimumDichotPvalue, replace(ref[:, m], Inf => NaN); rtol=1e-6, atol=1e-8)
            @test matches(r.pValuesDichotomized, ref[:, (m + 1):end]; rtol=1e-6, atol=1e-8)
        end
        r = quietly(() -> standardScreeningCensoredTime(t, e, Z; fastCalculation=false, dichotomizationResults=true, geneNames=1:45))
        @test r.ID == 1:45 && !isnan(r.MinimumDichotPvalue[8]) && isnan(r.MinimumDichotPvalue[5])      # missing values stop R
        @test all(isnan, quietly(() -> standardScreeningCensoredTime(t, zeros(70), Z; fastCalculation=false)).pvalueWald)
        @test_throws ArgumentError standardScreeningCensoredTime(t[1:4], e[1:4], Z)

        # Concordance by definition.
        rng = Xoshiro(3)
        for _ in 1:60
            n = rand(rng, 2:25)
            x, t, e = rand(rng, 1:6, n) .* 1.0, rand(rng, 1:6, n) .* 1.0, rand(rng, 0:1, n) .* 1.0
            c = d = 0
            for i in 1:n, j in 1:n
                (i != j && e[i] == 1 && (t[i] < t[j] || t[i] == t[j] && e[j] == 0)) || continue
                c += x[i] < x[j]
                d += x[i] > x[j]
            end
            @test isequal(WGCNA._censored_cindex(x, t, e), c / (c + d))
        end
    end

    @testset "numeric traits" begin
        X, y = I["X"], vec_("y")
        num(k, X, y; kw...) = table("numeric", k, quietly(() -> standardScreeningNumericTrait(X, y; kw...)); rtol=1e-7, atol=1e-9)
        num("basic", X, y)
        num("ties", X, round.(y, RoundNearest))
        num("less", X, y; alternative="less")
        num("greater", X, y; alternative="greater", qValues=false)
        num("bicor", X[:, setdiff(1:45, [5, 10, 11, 13])], y; corFnc="bicor", corOptions=(maxPOutliers=0.1,))
        num("noauc", X, y; areaUnderROC=false)
        # From two samples R's Z is 0 or missing, by rounding.
        r = quietly(() -> standardScreeningNumericTrait(X[1:5, :], [1, 2, missing, missing, missing]))
        ref = reshape(copy(C["numeric"]["two/v"]), 45, :)
        @test all(v -> v == 0 || isnan(v), ref[:, 2]) && all(v -> v == 0 || isnan(v), r.Z)
        ref[:, 2] .= 0
        @test matches(columns(merge(Base.structdiff(r, (ID=0,)), (Z=zeros(45),))), ref)
        @test standardScreeningNumericTrait(X, y; geneNames=2:46, qValues=false).ID == 2:46
        @test_throws ArgumentError standardScreeningNumericTrait(X, y[1:4])
        same("meta", "z", metaZfunction(I["W"]))
        same("meta", "zw", metaZfunction(I["W"]; columnweights=[1, 2, 0.5, 3, 1, 0, 4, 1]))
        @test_throws ArgumentError metaZfunction(I["W"]; columnweights=1:3)
    end

    @testset "meta-analysis" begin
        parts = (1:22, 23:40, 41:70)
        md(X) = MultiData([DataSet(X[s, :]) for s in parts], ["a", "b", "c"])
        G, yq = md(I["G"]), vec_("yq")
        yb = [v == "NA" ? missing : v for v in vec_("yb")]
        split_(y) = [y[s] for s in parts]
        function meta(k, y; kw...)
            r = quietly(() -> metaAnalysis(G, y; kw...))
            # Without q-values R leaves "Rank" out of these names.
            rk(s) = replace(s, r"^(pValue(?:Extreme|Low|High))\." => s"\1Rank.")
            @test r.names == rk.(vec(C["meta"]["$k/names"]))
            same("meta", "$k/v", r.data; rtol=1e-6, atol=1e-8)
        end
        meta("numeric", md(reshape(yq, :, 1)))
        meta("q", split_(yq); getQvalues=true, getAreaUnderROC=true, metaAnalysisWeights=[1, 2, 0])
        meta("binary", split_(yb))
        meta("binary q", split_(yb); getQvalues=true, var_equal=true)
        meta("kruskal", split_(yb); kruskalTest=true, useRankPvalue=false, setNames=["u", "v", "w"])
        meta("both", split_(yb); kruskalTest=true, metaKruskal=false, metaAnalysisWeights=1:3)
        meta("forced", split_([ismissing(v) ? NaN : Float64(v == "lo") for v in yb]); binary=false)
        meta("rank", split_(yq); rankPvalueOptions=(pValueMethod="rank",))
        meta("bicor", split_(yq); corFnc="bicor")
        @test_throws ArgumentError metaAnalysis(G, split_(yq)[1:2])
        @test_throws ArgumentError metaAnalysis(G, [yq, yq, yq])
        @test_throws ArgumentError metaAnalysis(G, split_(yb); metaKruskal=true)
        @test_throws ArgumentError metaAnalysis(G, split_(yq); metaAnalysisWeights=[1, 2])
        @test_throws ArgumentError metaAnalysis(G, split_(yq); metaAnalysisWeights=[1, 2, -1])
        @test_throws ArgumentError metaAnalysis(G, md(hcat(yq, yq)))
    end

    @testset "prediction success" begin
        P, test, std, tops = I["P"], vec_("test"), vec_("std"), [1, 5, 20, 100, 300, 400]
        r = corPredictionSuccess(P, test; topNumber=tops)
        for f in keys(r)[2:4]
            same("pred", string(f), r[f])
        end
        full = replace(v -> isnan(v) ? 0.1 : v, test)
        same("pred", "rel1", relativeCorPredictionSuccess(P, std, full; topNumber=tops).kruskalP)
        same("pred", "rel2", relativeCorPredictionSuccess(P, P[:, 1], full; topNumber=tops).kruskalP)
        @test size(corPredictionSuccess(P[:, 1], test).meancorTestSetOverall) == (1, 1)
        zeros_ = corPredictionSuccess([0.0, -0.0, -0.0, 0.0], 1:4; topNumber=[1, 2])        # equal, so in order of position
        @test zeros_.meancorTestSetPositive == zeros_.meancorTestSetNegative == [1.0; 1.5;;]
        @test_throws ArgumentError corPredictionSuccess(P, test[1:9])
        @test_throws ArgumentError relativeCorPredictionSuccess(P, std[1:9], test)
    end

    @testset "network screening" begin
        ME, G, y, GS = I["ME"], I["G2"], vec_("yn"), vec_("GS")
        tol = (rtol=1e-6, atol=1e-8)
        function scr(k, args...; kw...)
            r = quietly(() -> networkScreening(args...; kw...))
            same("screen", "$k/v", columns(r); tol...)
            r
        end
        @test rname.(collect(keys(scr("basic", y, ME, G)))) == vec(C["screen"]["basic/names"])
        scr("noy", y, ME, G; addMEy=false, oddPower=4)
        scr("weight", y, ME, G; weightESy=0.9, oddPower=1, getQValues=false)
        scr("min", y, ME, G; minimumSampleSize=60)
        scr("block", y, ME, G; blockSize=2)
        scr("bicor", y, ME, G[:, setdiff(1:160, 7:8)]; corFnc="bicor", corOptions=(maxPOutliers=0.1,))
        sq = G[:, 40:75]
        scr("square", y, sq, sq)
        scr("squarediag", y, sq, sq; removeDiag=true, blockSize=10)
        scr("one", y, ME[:, 1], G)
        scr("nay", vec_("yq"), ME, G)
        scr("self", G[:, 50], ME, G)
        sn = copy(sq)
        sn[4:end, 3] .= NaN
        sn[:, 5] .= 1
        scr("squarena", y, sn, sn)
        pm = repeat([1.0, -1.0], 32)                       # a correlation of exactly 1
        Gp = G[1:64, :]
        Gp[:, 50] = pm
        scr("exact", pm, ME[1:64, :], Gp)
        alone = networkScreening(y, ME, G; blockSize=1, getQValues=false)          # y is alone in its block: infinite in R
        @test all(isfinite, alone.Z_Weighted[1:6])
        @test_throws ArgumentError networkScreening(y[1:3], ME, G)

        gs(k, args...; kw...) = (r = networkScreeningGS(args...; kw...); same("gs", k, hcat(r.GS_Weighted, r.GS); tol...))
        gs("basic", G, ME, GS)
        gs("noadd", G, ME, GS; addGS=false, oddPower=2)
        gs("min", G, ME, GS; minimumSampleSize=60)
        gs("one", G, ME[:, 1], GS)
        gs("square", sq, sq, GS[1:36])
        gs("squareblock", sq, sq, GS[1:36]; blockSize=10)
        @test_throws ArgumentError networkScreeningGS(G, ME, GS[1:3])
        @test_throws ArgumentError networkScreeningGS(G, ME[1:3, :], GS)
        @test_throws ArgumentError networkScreeningGS(ones(70, 160), ME, GS)

        A = C["auto"]
        function auto(k, r, prefix)
            rows = size(r.MM, 1)
            ref = reshape(A["$k networkScreening/v"], rows, :)
            ns = columns(r.networkScreening)
            same("auto", "$k networkScreening/v", hcat(ns, r.MM, r.MMPvalue); tol...)
            m = length(r.moduleNames)
            @test vec(A["$k networkScreening/names"])[(end - 2m + 1):(end - m)] == "MM." .* r.moduleNames
            @test matches(r.datME, reshape(A["$k datME/v"], size(r.datME, 1), :)[:, 1:m]; rtol=1e-7, atol=1e-9)
        end
        function trait(k, r)
            auto(k, r, "ES")
            same("auto", "$k eigengeneSignificance/v", vcat(r.eigengeneSignificance, r.ESy); rtol=1e-7)
            same("auto", "$k eigengeneSignificance.pvalue/v", vcat(r.eigengeneSignificance_pvalue, 0); rtol=1e-6, atol=1e-200)
            same("auto", "$k EScounts", r.EScounts)
            same("auto", "$k AAcriterion", r.AAcriterion; rtol=1e-7)
        end
        trait("y", quietly(() -> automaticNetworkScreening(G, y; minModuleSize=5, power=3)))
        r = quietly(() -> automaticNetworkScreening(G[1:16, setdiff(1:160, 8)], y[1:16]; minModuleSize=3, power=2))
        auto("small", r, "ES")
        same("auto", "small EScounts", r.EScounts)
        same("auto", "self EScounts", quietly(() -> automaticNetworkScreening(G, ME[:, 1]; datME=ME)).EScounts)
        @test WGCNA._tenths([0.0, 0.1, 0.15, 1.0]) == [1, 1, 0, 0, 0, 0, 0, 0, 0, 1]
        auto("merged", quietly(() -> automaticNetworkScreening(G[1:12, 31:160], y[1:12]; minModuleSize=3, power=1)), "ES")
        abc = ["a", "b", "c"]
        trait("yme", quietly(() -> automaticNetworkScreening(G, y; datME=ME, getQValues=false, moduleNames=abc)))
        trait("ynear", quietly(() -> automaticNetworkScreening(G, ME[:, 1] .+ 1e-3 .* ME[:, 3]; datME=ME, moduleNames=abc)))
        r = quietly(() -> automaticNetworkScreeningGS(G, GS; minModuleSize=5, power=3, networkType="signed"))
        auto("GS", r, "HGS")
        same("auto", "GS hubGeneSignificance/v", r.hubGeneSignificance; rtol=1e-7)
        r = automaticNetworkScreeningGS(G, GS; datME=ME, moduleNames=abc)
        auto("GSme", r, "HGS")
        same("auto", "GSme hubGeneSignificance/v", r.hubGeneSignificance)
        @test_throws ArgumentError automaticNetworkScreening(G, y[1:3])
        @test_throws ArgumentError automaticNetworkScreening(ones(70, 9), y)
        @test_throws ArgumentError automaticNetworkScreeningGS(G, GS[1:3])
    end
end
