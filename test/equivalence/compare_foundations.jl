using WGCNA, Test
isdefined(@__MODULE__, :EquivHarness) || include(joinpath(@__DIR__, "harness.jl"))
using .EquivHarness: loadcases, matches

chk(got, ref; kw...) = @test matches(got, ref; kw...)

@testset "rnorm and rexp" begin
    C = loadcases("foundations")
    for s in (1, 42, 12345)
        c, r = C["rng/$s"], RRNG(s)
        chk(r_rnorm(r, 400), c["norm"]; rtol=1e-14)
        chk(r_rnorm(r, 5; mean=3, sd=0.5), c["norm2"]; rtol=1e-14)
        chk(r_rexp(r, 400), c["exp"]; rtol=1e-14)
        chk(r_rexp(r, 5; rate=1 / 7), c["exp2"]; rtol=1e-14)
        chk(r_runif(r, 3), c["after"]; rtol=0, atol=0)
    end
    chk(WGCNA._qnorm.(vec(C["qnorm"]["p"])), C["qnorm"]["q"]; rtol=1e-14)
end

@testset "normalize_quantiles" begin
    for (k, c) in loadcases("foundations")
        startswith(k, "nq/") && chk(normalize_quantiles(c["x"]), c["y"]; rtol=1e-13)
    end
end

@testset "modifiedBisquareWeights" begin
    c = loadcases("foundations")["mbw"]
    cv, g, g2 = c["cv"], vec(c["g"]), vec(c["g2"])
    opts = Dict("plain" => (;), "mpo" => (maxPOutliers=0.2, defaultWeight=0.3), "nofb" => (pearsonFallback=false,),
        "cv" => (removedCovariates=cv,), "const" => (removedCovariates=cv[:, 3],),
        "g" => (groupsForMinWeightRestriction=g, minWeightInGroups=0.5),
        "g2" => (groupsForMinWeightRestriction=g2, minWeightInGroups=0.4, maxPropUnderMinWeight=0.4),
        "gmpo" => (groupsForMinWeightRestriction=g, minWeightInGroups=0.3, maxPropUnderMinWeight=0.25),
        "one" => (groupsForMinWeightRestriction=g, minWeightInGroups=0.5, maxPropUnderMinWeight=0.5))
    @testset "$k" for (k, o) in opts
        X = k == "one" ? c["x1"] : c["x"]
        r = modifiedBisquareWeights(X; getFactors=true, o...)
        chk(r.weights, c["$k/w"])
        chk(r.factors, c["$k/f"])
        @test isequal(modifiedBisquareWeights(X; o...), r.weights)
        @test haskey(c, "$k/scale") == (r.scaleFactors !== nothing)
        haskey(c, "$k/scale") && (chk(r.scaleFactors, c["$k/scale"]); chk(r.scaledColumns, c["$k/cols"]))
    end
end

@testset "multiData" begin
    C = loadcases("foundations")
    c = C["md"]
    cna, cnb = ["w", "x", "y", "z"], ["z", "w", "q", "x"]
    M = multiData(A=DataSet(c["a"]; colnames=cna), B=DataSet(c["b"]; colnames=cnb))
    function same(f, m)
        for (i, s) in enumerate(m)
            chk(s.data, c["$f/$i"]; rtol=0, atol=0)
            haskey(c, "$f/cn$i") && @test s.attrs[:colnames] == vec(c["$f/cn$i"])
        end
        @test names(m) == ["A", "B"]
    end
    same("subnum", mtd_subset(M; rowIndex=[[1, 4], 3:-1:1], colIndex=[4, 1]))
    same("subname", mtd_subset(M; colIndex=["x", "w"]))
    same("subperm", mtd_subset(M; colIndex=["x", "w"], permissive=true))
    same("subinv", mtd_subset(M; rowIndex=[[1, 4], [2]], colIndex=[2], invert=true))
    same("subinvname", mtd_subset(M; colIndex=["x", "w"], permissive=true, invert=true))
    same("sublog", mtd_subset(M; colIndex=[true, false, true, true]))
    @test mtd_subset(M; rowIndex=[[1], [2]], invert=true)[2].data == c["b"][[1, 3], :]
    @test mtd_subset(M; colIndex=[2], drop=true)[1].data == c["a"][:, 2]
    @test_throws ArgumentError mtd_subset(M; colIndex=[-1])
    @test_throws ArgumentError mtd_subset(M; colIndex=["nope"])
    same("common", keepCommonProbes(M))
    same("common2", keepCommonProbes(M; orderBy=2))
    @test keepCommonProbes(M[[1]])[1].data == c["a"]

    chk(mtd_simplify(mtd_apply(M, x -> x' * x)), c["simp/mat"])
    chk(mtd_apply(M, x -> vec(sum(x; dims=1)) ./ size(x, 1); mdaSimplify=true), c["simp/vec"])
    chk(mtd_apply(M, sum; mdaSimplify=true), c["simp/scalar"])
    @test mtd_apply(M, size; returnList=true) == [(5, 4), (3, 4)]
    @test mtd_simplify(M) === M
    @test mtd_apply(M, sum; mdaCopyNonData=true)[1].attrs[:colnames] == cna
    @test mtd_apply(M, sum; dims=1)[2].data == sum(c["b"]; dims=1)
    old = mtd_apply(M, x -> sum(x) + 100)
    chk(mtd_apply(M, sum; mdaExistingResults=old, mdaUpdateIndex=[2], mdaSimplify=true), c["exist"])
    chk(mtd_apply(M, sum; mdaExistingResults=old[[1]], mdaSimplify=true), c["exist1"])
    chk(mtd_mapply((x, k; e) -> sum(x) * k + e, M, [2, 3]; MoreArgs=(e=1,), mdmaSimplify=true), c["mapply"])
    @test_throws ArgumentError mtd_mapply(+, M, [1, 2, 3])
    @test mtd_applyToSubset(M, sum; mdaRowIndex=[[1, 2], [3]], mdaColIndex=[2, 4], returnList=true) ==
          [sum(c["a"][1:2, [2, 4]]), sum(c["b"][3, [2, 4]])]
    chk(@test_logs((:warn, r"do not agree"), mtd_rbindSelf(M)), c["rbind"])
    N = mtd_setColnames(M, cna)
    @test N[2].attrs[:colnames] == cna && mtd_colnames(M) == cna && M[2].attrs[:colnames] == cnb
    @test [s.attrs[:tag] for s in mtd_setAttr(M, "tag", [7])] == [7, 7]

    flat(s) = vcat(s.nSets, s.nGenes, s.nSamples, s.structureOK)
    odd = MultiData([c["a"], c["b"][:, 1:3], collect(1:7)])
    chk(flat(checkSets(odd; checkStructure=true)), c["check"])
    chk(flat(checkSets(M; useSets=[2])), c["check2"])
    chk(nSets(M), c["nsets"])
    @test isMultiData(M) && !isMultiData(odd) && isMultiData(odd; strict=false) && !isMultiData(c["a"])
    @test_throws ArgumentError checkSets(odd)
    @test_throws ArgumentError checkSets(MultiData())
    @test checkSets(fixDataStructure(c["a"])).nSamples == [5] && fixDataStructure(M) === M

    D = reshape(C["pmw"]["d"], 2, 3, 3)
    r = pminWhich_fromList([D[:, :, i] for i in 1:3])
    chk(r.min, C["pmw"]["min"]; atol=0)
    chk(r.which, C["pmw"]["which"]; atol=0)
end

@testset "numbers" begin
    C = loadcases("foundations")
    c = C["num"]
    co = vec(c["cor"])
    for n in (2, 3, 4, 10, 500)
        chk(corPvalueFisher(co, n), c["fisher/$n"]; atol=0)
        chk(corPvalueFisher(co, n; twoSided=false), c["fisher1/$n"]; atol=0)
        chk(corPvalueStudent(co, n), c["student/$n"]; atol=0)
    end
    @test_throws ArgumentError corPvalueFisher(1.1, 5)
    chk(stdErr(vec(c["v"])), c["stdErr"])
    chk(nPresent(vec(c["v"])), c["nPresent"])
    for d in (0, 1, 3, 7)
        chk(signifNumeric(c["m"]; digits=d), c["signif/$d"]; rtol=0, atol=0)
    end
    @test signifNumeric((a=[1.234, 2], b=["x", "y"], c=[123, 456]); digits=2) == (a=[1.2, 2], b=["x", "y"], c=[123, 456])
    chk(vectorizeMatrix(c["s"]), c["vec/s"])
    chk(vectorizeMatrix(c["s"]; diag=true), c["vec/sd"])
    chk(vectorizeMatrix(c["s2"]), c["vec/s2"])
    chk(vectorizeMatrix(c["s4"]), c["vec/s4"])
    chk(vectorizeMatrix(c["s3"]), c["vec/s3"])
    chk(vectorizeMatrix(c["m"][1:3, :]), c["vec/m"])
    chk(lowerTri2matrix(1:10), c["lt"])
    chk(lowerTri2matrix(1:6; diag=[9, 8, 7, 6]), c["lt2"])
    chk(lowerTri2matrix(dist(permutedims(c["s"])); diag=0), c["ltd"])
    @test_throws ArgumentError lowerTri2matrix(1:5)
    for w in 1:5, t in (0, 1, 4, 5, 13)
        j = allocateJobs(t, w)
        chk(length.(j), c["jobs/$t/$w"])
        @test reduce(vcat, j) == 1:t
    end
    chk([blockSize(1000; maxMemoryAllocation=2^20), blockSize(1000; rectangularBlocks=false, maxMemoryAllocation=2^20),
         blockSize(10; maxMemoryAllocation=2^30), blockSize(77; maxMemoryAllocation=1e6, overheadFactor=2)], c["block"])
    @test 1 <= blockSize(100) <= 100
    @test transposeBigData([1 2 3; 4 5 6]) == [1 4; 2 5; 3 6]
    @test_throws ArgumentError transposeBigData(ones(2, 2); blocksize=1)
    @test collectGarbage() === nothing

    b = C["ibm"]
    l = vec(b["l"])
    named = [isnan(v) ? missing : ["grey", "red", "blue", "tan"][Int(v) + 1] for v in l]
    chk(imputeByModule(b["x"], l), b["a"])
    chk(imputeByModule(b["x"], l; excludeUnassigned=true, scale=false, k=3), b["b"])
    chk(imputeByModule(b["x"], named; excludeUnassigned=true), b["c"])
    # With k or fewer rows R reads out of bounds; here all other rows are neighbours.
    small = [1.0 5 2; 2 NaN 3; 4 7 1; 3 9 9]
    @test impute_knn(small)[2, 2] == 7
    chk(replaceMissing([1, NaN, 3]), C["rm"]["n"])
    chk(replaceMissing([1, missing, 3], 9), C["rm"]["n9"])
    chk(replaceMissing(["a", missing]), C["rm"]["s"])
    chk(replaceMissing([true, missing]), C["rm"]["l"])
end

@testset "text" begin
    c = loadcases("foundations")["txt"]
    S = vec(c["S"])
    chk(multiGSub(["b", "(a)(c)", "^", "\\."], ["<\\0>", "\\2\\1", "#", "\\\\"], S), c["gsub"])
    chk(multiSub(["b", "a"], ["Q", "\\\$"], S), c["sub"])
    chk(multiGSub([".", "b"], ["\\1", "b."], S; fixed=true), c["gsubf"])
    chk(multiGSub(["ABC"], ["-"], S; ignore_case=true), c["gsubi"])
    @test_throws ArgumentError multiGSub(["x*"], ["-"], S)
    @test_throws ArgumentError multiGSub(["a", "b"], ["-"], S)
    chk(multiGrep(["b", "^\$", "a"], S), c["grep"])
    chk(multiGrep(["^b", "^\$", "a"], S; sort=false), c["grepns"])
    chk(multiGrep(["b", "zz"], S; invert=true), c["grepinv"])
    chk(multiGrep(["b", "zz"], S; value=true), c["grepval"])
    chk(multiGrepl(["b\$", "[0-9]"], S), c["grepl"])
    chk(multiGrepl(["."], S; fixed=true), c["grepf"])
    chk(shortenStrings(S), c["short"])
    chk(shortenStrings(S; maxLength=16, minLength=8, countEllipsisInLength=true), c["short2"])
    chk(shortenStrings(S; maxLength=12, minLength=2, split="[ai]", fixed=false, ellipsis="~"), c["short3"])
    chk(shortenStrings(S; maxLength=9, minLength=2, split=nothing), c["short4"])
    chk(shortenStrings(S; maxLength=8, minLength=0, countEllipsisInLength=true), c["short5"])
    chk(shortenStrings(S; maxLength=9, minLength=9), c["short6"])
    chk(shortenStrings(S; maxLength=10, minLength=9), c["short7"])
    @test size(shortenStrings(["a" "b"])) == (1, 2)
    chk(prepComma(S), c["comma"])
    chk(prependZeros([1.5, 10, 0.25]), c["pz"])
    chk(prependZeros([-1, 100, 7]), c["pzi"])
    chk(prependZeros(["a", "bcd"]; width=5), c["pzs"])
    chk(prependZeros_int([1.7, -12.2, 300]), c["pzint"])
    @test prependZeros(7; width=3) == "007"
    @test_throws ArgumentError prependZeros([1, 1e5])         # as.character(1e5) is "1e+05"
    chk(spaste("a", 1:3, [true, false, missing], 0.1 + 0.2, String[], [1e5, 123456.789, 1e-7]), c["spaste"])
    chk(spaste(1:3, "x"; collapse="+"), c["spastec"])
    @test spaste("a", 1) == "a1"
    sl = [["b", "a", "b"], ["c", "a"], ["a", "d", "b", "c"]]
    chk(multiUnion(sl), c["union"])
    chk(multiIntersect(sl[[1, 3]]), c["inter"])
    chk(multiUnion(sl[1:1]), c["union1"])
    @test multiUnion([]) === nothing
    p = redirect_stdout(devnull) do
        updateProgInd(0.299, initProgInd("lead", "trail"; quiet=true); quiet=true)
    end
    chk(p.oldStr, c["prog"])
end

@testset "threads" begin
    before = WGCNA._THREAD_CAP[]
    @test 1 <= WGCNAnThreads() <= Threads.nthreads()
    disableWGCNAThreads()
    @test WGCNAnThreads() == 1
    @test_throws ArgumentError allowWGCNAThreads(1)
    WGCNA._THREAD_CAP[] = before
end
