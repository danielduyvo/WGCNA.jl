using WGCNA, Test
using LinearAlgebra: Symmetric
isdefined(@__MODULE__, :EquivHarness) || include(joinpath(@__DIR__, "harness.jl"))
using .EquivHarness: loadcases, matches

const C = loadcases("connectivity")
const I = C["in"]
const seen = Set{String}()
function same(got, case, field; kw...)
    push!(seen, "$case $field")
    ok = matches(got, C[case][field]; kw...)
    ok || println("    in $case $field")
    @test ok
end
const COLORS = vec(I["colors"])
const OPTIONS = (plain=(;), bicor=(corFnc="bicor", corOptions=(maxPOutliers=0.05,)), cosine=(corOptions=(cosine=true,),),
                 weighted=(weights=I["W"],))
const TYPES = ("unsigned", "signed", "signed hybrid")
table(r) = hcat(r.kTotal, r.kWithin, r.kOut, r.kDiff)

@testset "soft threshold and connectivity" begin
    @testset "$d $o $type" for d in ("X", "M"), o in keys(OPTIONS), type in TYPES
        id, X, kw = "$d $o $type", I[d], OPTIONS[o]
        s = pickSoftThreshold(X; networkType=type, moreNetworkConcepts=true, blockSize=7, powerVector=[6, 1, 2.5, 3, 12],
                              RsquaredCut=0.3, kw...)
        same(s.fitIndices, id, "soft"; rtol=1e-7)
        same(s.powerEstimate, id, "estimate")
        same(softConnectivity(X; type=type, blockSize=7, kw...), id, "k")
        same(softConnectivity(X; type=type, power=6, minNSamples=13, kw...), id, "k6")
        for (scale, name) in ((false, "FALSE"), (true, "TRUE"))
            same(table(intramodularConnectivity_fromExpr(X, COLORS; networkType=type, scaleByMax=scale, kw...)), id, "within$name")
        end
    end
    X, S = I["X"], I["S"]
    same(intramodularConnectivity_fromExpr(X, COLORS; networkType="distance", getWholeNetworkConnectivity=false), "distance", "within")
    same(adjacency(I["M"]; type="distance"), "distance", "adjacency")
    same(pickSoftThreshold(I["K"]; powerVector=1:4).fitIndices, "constant gene", "soft"; rtol=1e-7)
    same(softConnectivity(I["K"]), "constant gene", "k")
    for type in (TYPES..., "distance")
        same(adjacency_fromSimilarity(S; type=type), "sim $type", "adjacency")
    end
    s = pickSoftThreshold_fromSimilarity(S; powerVector=[1.5, 2, 2.5, 4])
    same(s.fitIndices, "sim", "soft"; rtol=1e-7)
    same(s.powerEstimate, "sim", "estimate")
    h = pickHardThreshold_fromSimilarity(abs.(S); cutVector=0.1:0.1:0.5)
    same(h.fitIndices[:, [1; 3:8]], "sim", "hard"; rtol=1e-7)
    same(h.cutEstimate, "sim", "cut")

    @testset "dist $m" for m in ("euclidean", "manhattan", "binary", "maximum", "canberra", "minkowski")
        same(dist(I["D"]; metric=m, p=3), "dist", m)
    end
    @testset "few samples $a" for a in ("two.sided", "less", "greater")
        r = corAndPvalue(I["few"]; alternative=a)
        foreach(f -> same(r[f], "few $a", String(f)), keys(r))
        for (f, case) in ((corAndPvalue, "perfect $a"), (bicorAndPvalue, "perfect bicor $a"))
            r = f(I["A"]; alternative=a)
            # Z and t are infinite but for the rounding of a correlation of 1.
            huge(x) = abs(x) > 1e7 || (f === bicorAndPvalue && abs(x) > 30) ? copysign(Inf, x) : x
            for x in keys(r)
                push!(seen, "$case $x")
                @test matches(huge.(r[x]), huge.(C[case][String(x)]))
            end
        end
    end
    @testset "matchLabels $k" for k in ("numbers", "strings", "single", "toNumbers", "toStrings", "noReference", "last", "gaps", "gapsSource", "matrix")
        c = C["match $k"]
        got = matchLabels(c["source"], vec(c["reference"]))
        @test size(got) == size(c["result"])
        same(coalesce.(got, "NA"), "match $k", "result")
        size(c["source"], 2) == 1 && @test isequal(got, matchLabels(vec(c["source"]), vec(c["reference"])))
        push!(seen, "match $k source", "match $k reference")
    end
    @testset "constant genes" for (scale, name) in ((true, "TRUE"), (false, "FALSE"))
        e = moduleEigengenes(I["C"], repeat(1:2, inner=4); scale=scale)
        same(e.eigengenes, "constant $name", "ME")
        same(e.averageExpr, "constant $name", "AE")
        same(e.varExplained, "constant $name", "VE")
    end
    for (f, fn, o) in (("cor", cor, (use="p", cosine=true)), ("bicor", bicor, Dict("use" => "p", "maxPOutliers" => 0.05))), g in (f, fn)
        same([branchEigengeneDissim(X, 1:5, 11:16; corFnc=g, corOptions=o), branchEigengeneDissim(X, 1:5, 11:16; corFnc=g, corOptions=o, signed=false),
              branchEigengeneSimilarity(X, 1:5, 11:16; networkOptions=(corFnc=g, corOptions=o, networkType="signed"))], "branch", f)
    end
    n = vec(I["nolabel"])
    words = [isnan(l) ? missing : ["grey", "blue", "brown", "red"][Int(l) + 1] for l in n]
    for l in (n, [isnan(x) ? missing : Int(x) for x in n], words)
        same(moduleEigengenes(X, l).eigengenes[:, l === words ? [3, 1, 2, 4] : (1:4)], "nolabel", "ME")
        for cut in (0.2, 0.9), (re, name) in ((false, "FALSE"), (true, "TRUE"))
            r = mergeCloseModules(X, l; cutHeight=cut, relabel=re, verbose=0).colors
            same(coalesce.(r, l === words ? "NA" : NaN), "nolabel $(l === words ? "strings" : "numbers") $cut $name", "colors")
        end
    end
    same(labels2colors([false, true, true]), "colors", "logical")
    same(labels2colors(Any[false, true, true]), "colors", "logical")
    same(labels2colors([10, missing, 2, 0]), "colors", "numbers")
    for id in filter(startswith("fit"), collect(keys(C)))
        r = scaleFreeFitIndex(vec(C[id]["k"]); removeFirst=endswith(id, "TRUE"))
        same(collect(r), id, "fit"; rtol=1e-6)
        push!(seen, "$id k")
    end
    @test seen == Set("$c $f" for c in keys(C) if c != "in" for f in keys(C[c]))

    @testset "refused" begin
        for bad in ("Signed", "distance", "foo")
            @test_throws ArgumentError pickSoftThreshold(X; networkType=bad)
        end
        @test_throws ArgumentError softConnectivity(X; type="foo")
        @test_throws ArgumentError adjacency_fromSimilarity(S; type="foo")
        @test_throws ArgumentError adjacency_fromSimilarity(2 .* S)
        @test_throws ArgumentError softConnectivity_fromSimilarity(2 .* S)
        @test_throws ArgumentError pickSoftThreshold(S; dataIsExpr=false, weights=S)
        @test_throws ArgumentError softConnectivity(X[1:3, :])
        for f in (pickSoftThreshold, softConnectivity)
            @test_throws ArgumentError f(X; weights=I["W"][:, 1:3])
            @test_throws ArgumentError f(X; corFnc="kendall")
            @test_throws ArgumentError f(X; corOptions="maxPOutliers = 0.05")
            @test_throws MethodError f(X; corOptions=(nonsense=1,))
            @test_throws Exception f(X; corFnc="bicor", weights=I["W"])       # bicor has no weights
        end
        @test_throws ArgumentError TOMsimilarity(S)
        @test_throws ArgumentError TOMsimilarity([1 0.2; 0.4 1])
        @test size(TOMsimilarity(S; TOMType="signed")) == size(S)
        @test_throws MethodError branchEigengeneDissim(X, 1:5, 6:10; corOptions=(maxPOutliers=0.05,))      # cor has no such option
        @test_throws MethodError pickSoftThreshold_fromSimilarity(S; dataIsExpr=true)
        @test_throws ArgumentError dist(X; metric="minkowski", p=Inf)
        @test_throws ArgumentError cor(X; use="")
    end
    @testset "missing values" begin
        N = I["M"]
        for f in (cor, bicor)
            @test_throws ArgumentError f(N)
            @test isequal(f(N; use="p"), f(N; use="pairwise.complete.obs"))
            @test_throws ArgumentError f(N, X)
            @test_throws ArgumentError f(X, N)
            @test isequal(signedKME(N, X[:, 1:2]; corFnc=f), signedKME(N, X[:, 1:2]; corFnc=f, corOptions=(use="pairwise.complete.obs",)))
        end
    end
    @testset "inputs" begin
        before = copy(X), copy(I["W"]), copy(S)
        pickSoftThreshold(X; weights=I["W"]); softConnectivity_fromSimilarity(S); pickSoftThreshold_fromSimilarity(S)
        @test (X, I["W"], S) == before
        Z = round.(Int, 10X)
        for f in (cor, bicor, adjacency, softConnectivity, Z -> pickSoftThreshold(Z).fitIndices, Z -> signedKME(Z, Z[:, 1:2]),
                  Z -> moduleEigengenes(Z, COLORS).eigengenes, Z -> hclust(dist(Z)).height)
            @test isequal(f(Z), f(Float64.(Z)))
        end
        labels, loose = [i % 4 for i in 1:30], Any[i % 4 for i in 1:30]
        @test isequal(intramodularConnectivity_fromExpr(X, loose), intramodularConnectivity_fromExpr(X, labels))
        @test moduleEigengenes(X, loose; excludeGrey=true).eigengenes == moduleEigengenes(X, labels; excludeGrey=true).eigengenes
        # A matrix that corFnc hands out belongs to the user.
        for type in TYPES
            kept = copy(S)
            adjacency(X; corFnc=(x...; _...) -> kept, type=type)
            pickSoftThreshold(X; corFnc=(x...; _...) -> kept, networkType=type)
            softConnectivity(X; corFnc=(x...; _...) -> kept, type=type)
            @test kept == S
        end
        G = copy(X); G[1, 1] = NaN; G[1, 4] = NaN
        @test isequal(imputeByModule(G, loose; excludeUnassigned=true), imputeByModule(G, labels; excludeUnassigned=true))
        sets = MultiData([DataSet(X), DataSet(reverse(X; dims=1))])
        z(l, o) = modulePreservation(sets, [l, nothing]; nPermutations=2, verbose=0, corOptions=o).quality.Z[1][2]
        a, b = z(labels, (use="p",)), z(loose, Dict("use" => "p"))
        @test a.modules == b.modules && isequal(a.data, b.data)
        @test_throws ArgumentError z(labels, "use = 'p'")
        @test_throws ArgumentError labels2colors([-1, 2])
        for f in (TOMsimilarity, adjacency_fromSimilarity, softConnectivity_fromSimilarity)
            A = f === TOMsimilarity ? abs.(S) : S
            @test f(Symmetric(A)) == f(Matrix(Symmetric(A)))
        end
        @test isequal(matchLabels([1, 2, missing], [0, 0, 0]), [1.0; 2.0; NaN;;])
        E = [i == j ? 1.0 : 1 / 7 for i in 1:3, j in 1:3]
        @test pickSoftThreshold_fromSimilarity(E; moreNetworkConcepts=true, powerVector=[1]).fitIndices[10] == 0
        # R stops here.
        for k in (fill(3.0, 5), fill(1 / 3, 30), [3, 3, 3, 3, 3 + 1e-15])
            @test all(isnan, scaleFreeFitIndex(k))
        end
        few = X[:, 1:20]
        dist(few; metric="maximum")
        @test @allocated(dist(few; metric="maximum")) < 10_000 && @allocated(dist(few; metric="binary")) < 10_000
        @test labels2colors([:a, :b]) == labels2colors(["a", "b"])
        # R means to skip missing values here but never gets that far (upstream bug 1).
        N = matrixToNetwork([1 0.5 NaN; 0.5 1 0.2; NaN 0.2 1]; power=1)
        @test count(isnan, N) == 2 && N[1, 2] ≈ 0.375
        @test matrixToNetwork([1 0.5 NaN; 0.1 1 0.2; 0.3 0.4 1]; power=1, symmetrizeMethod="min") ≈ [1 0 2/9; 0 1 1/9; 2/9 1/9 1]
    end
end
