using WGCNA, Test, Logging
isdefined(@__MODULE__, :EquivHarness) || include(joinpath(@__DIR__, "harness.jl"))
using .EquivHarness: loadcases, matches

@testset "blockwise overlaps, sampling and storage" begin
    C = loadcases("blockwise")
    I = C["in"]
    chk(case, k, got; kw...) = (ok = matches(got, C[case][k]; kw...); ok || println("    in $case $k"); @test ok)
    quietly(f) = with_logger(f, NullLogger())
    X, XB, W, X2, ub = I["X"], I["XB"], I["W"], I["X2"], Int.(vec(I["ub"]))
    td = mktempdir()
    zeroNA(v) = replace(Float64.(v), 0.0 => NaN)

    D, DB = MultiData(a=X, b=X2), MultiData(a=XB, b=X2)
    q0 = (verbose=0,)
    function it(k, D; kw...)
        r = blockwiseIndividualTOMs(D; saveTOMs=false, q0..., kw...)
        chk("it", "$k/blocks", zeroNA(r.blocks))
        chk("it", "$k/g", r.gBlocks)
        chk("it", "$k/bg", reduce(vcat, r.blockGenes))
        chk("it", "$k/good", vcat(r.goodSamplesAndGenes.goodGenes, r.goodSamplesAndGenes.goodSamples...))
        foreach(((b, t),) -> chk("it", "$k/t$b", t[1:23:end, :]), enumerate(r.TOMSimilarities))
        r
    end
    sel(D) = mtd_subset(D; colIndex=1:100)
    it("basic", sel(D))
    it("power", sel(D); power=[4, 35], TOMType="signed", networkType="signed")
    m = it("blocks", D; maxBlockSize=150, nPreclusteringCenters=20)
    it("bad", DB; maxBlockSize=150, corType="bicor", nPreclusteringCenters=20)
    it("user", D; blocks=ub)
    it("weights", sel(D); multiWeights=MultiData(W[:, 1:100], W[1:22, 1:100]))
    f = blockwiseIndividualTOMs(D; maxBlockSize=150, nPreclusteringCenters=20, q0..., individualTOMFileNames=joinpath(td, "t-%N-%s_%b.x"))
    @test vec(basename.(f.actualTOMFileNames))[1:6] == vec(C["it"]["names"])
    @test all(readBlockFile(f.actualTOMFileNames[s, b]) == m.TOMSimilarities[b][:, s] for s in 1:2, b in eachindex(f.blockGenes))
    @test_throws ArgumentError blockwiseIndividualTOMs(D; q0..., individualTOMFileNames=joinpath(td, "same-%b"))
    @test_throws ArgumentError blockwiseIndividualTOMs(D; q0..., power=[1, 2, 3])
    @test_throws ArgumentError blockwiseIndividualTOMs(D; q0..., power=51, saveTOMs=false)
    one = blockwiseIndividualTOMs(X[:, 1:100]; saveTOMs=false, q0...)      # always fails in R
    @test one.TOMSimilarities[1] == blockwiseIndividualTOMs(sel(D); saveTOMs=false, q0...).TOMSimilarities[1][:, 1:1]
    @test one.goodSamplesAndGenes.goodSamples == trues(30)

    function sa(k, args...; kw...)
        r = quietly(() -> sampledBlockwiseModules(args...; q0..., kw...))
        chk("sa", "$k/n", length(r))
        for (i, x) in enumerate(r)
            @test (x === nothing) == !haskey(C["sa"], "$k/$i/s")
            x === nothing && continue
            chk("sa", "$k/$i/s", x.samples)
            chk("sa", "$k/$i/p", x.powers)
            chk("sa", "$k/$i/c", x.mods.colors)
        end
    end
    sa("basic", X, 2; nPowerCheckSamples=100, minModuleSize=12)
    sa("replace", X, 2; replace=true, nPowerCheckSamples=100, networkType="signed", power=8, skipUnsampledCalculation=true)
    sa("later", X, 1; startRunIndex=3, randomSeed=5, checkSoftPower=false, corType="bicor", fraction=0.8)
    sa("bicor", X, 1; nPowerCheckSamples=60, corType="bicor", networkType="signed hybrid", power=4, skipUnsampledCalculation=true)
    # R needs at least 2000 genes by default, draws blocks at random, and cannot sample weights.
    g(; kw...) = sampledBlockwiseModules(X, 1; maxBlockSize=200, q0..., kw...)[2].mods
    @test g().colors == g().colors
    @test g(; weights=ones(size(X))).colors == g().colors

    @testset "BlockwiseData" begin
        a, b = rand(3, 2), collect(1:5)
        m = newBlockwiseData([a, b]; metaData=[(x=1,), (x=2,)])
        files = joinpath.(td, ["e1", "e2", "e3"])
        e = newBlockwiseData([a, b]; external=true, fileNames=files[1:2], metaData=[(x=1,), (x=2,)])
        for d in (m, e)
            @test BD_nBlocks(d) == 2 && BD_blockLengths(d) == [6, 5]
            @test BD_getData(d) == [a, b] && BD_getData(d; blocks=2) == b && BD_getData(d; blocks=[1], simplify=false) == [a]
            @test BD_getMetaData(d; blocks=2) == (x=2,) && length(BD_getMetaData(d)) == 2
            @test_throws ArgumentError BD_getData(d; blocks=3)
            @test_throws ArgumentError BD_getData(d; blocks=Int[])
        end
        @test isempty(BD_actualFileNames(m)) && BD_actualFileNames(e) == files[1:2] && isempty(e.data)
        e2 = addBlockToBlockwiseData(e, trues(4) |> collect; blockFile=files[3])
        @test BD_getData(e2; blocks=3) == trues(4) && BD_nBlocks(e2) == 3 && e2.attributes[1] == (size=(3, 2),)
        @test BD_getData(addBlockToBlockwiseData(m, b)) == [a, b, b]
        @test_throws ArgumentError mergeBlockwiseData(m, e)
        @test_throws ArgumentError newBlockwiseData([a]; external=true)
        @test_throws ArgumentError newBlockwiseData([["x"]]; external=true, fileNames=[joinpath(td, "s")])
        @test_logs (:warn,) newBlockwiseData([a]; doSave=true)
        WGCNA._save_block(files[1], zeros(2))
        @test_throws ArgumentError BD_getData(e)                          # not the length recorded
        open(io -> truncate(io, 40), files[2], "r+")
        @test_throws ArgumentError readBlockFile(files[2])                # cut short
        BD_checkAndDeleteFiles(e2); BD_checkAndDeleteFiles(e2)
        @test !any(isfile, files)
    end
end
