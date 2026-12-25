using WGCNA, Test, Logging
isdefined(@__MODULE__, :EquivHarness) || include(joinpath(@__DIR__, "harness.jl"))
using .EquivHarness: loadcases, matches

@testset "blockwise modules" begin
    C = loadcases("blockwise")
    I, R = C["in"], C["bw"]
    chk(case, k, got; kw...) = (ok = matches(got, C[case][k]; kw...); ok || println("    in $case $k"); @test ok)
    quietly(f) = with_logger(f, NullLogger())
    X, XB, W, N, XG = (I[k] for k in ("X", "XB", "W", "N", "XG"))
    sl, ub = Int.(I["sl"]), Int.(vec(I["ub"]))
    td = mktempdir()
    zeroNA(v) = replace(Float64.(v), 0.0 => NaN)

    function res(k, r)
        chk("bw", "$k/colors", r.colors)
        chk("bw", "$k/unmerged", r.unmergedColors)
        chk("bw", "$k/names", "ME" .* r.MEs.levels)
        chk("bw", "$k/MEs", r.MEs.eigengenes; rtol=1e-7, atol=1e-9)
        @test r.MEsOK
    end
    function bw(k, X; kw...)
        r = quietly(() -> blockwiseModules(X; kw...))
        res(k, r)
        chk("bw", "$k/blocks", zeroNA(r.blocks))
        chk("bw", "$k/good", vcat(r.goodSamples, r.goodGenes))
        chk("bw", "$k/bg", reduce(vcat, r.blockGenes))
        for (b, d) in enumerate(r.dendrograms)
            chk("bw", "$k/h$b", d.height)
            chk("bw", "$k/o$b", d.order)
        end
        r
    end
    n = (numericLabels=true, mergeCutHeight=0)
    bw("default", X)
    bw("blocks", X; maxBlockSize=150)
    bw("num", X; maxBlockSize=150, numericLabels=true, mergeCutHeight=0.3)
    bw("signed", X; networkType="signed", power=10, minModuleSize=12)
    bw("hybrid", X; networkType="signed hybrid", TOMType="unsigned", TOMDenom="mean", deepSplit=4)
    bw("bicor", X; corType="bicor", maxPOutliers=0.1, maxBlockSize=200)
    bw("fallback", X; corType="bicor", pearsonFallback="none", useCorOptionsThroughout=false)
    bw("cosine", X; cosineCorrelation=true, minModuleSize=15)
    bw("bicorcos", X; corType="bicor", cosineCorrelation=true, minModuleSize=15)
    bw("bad", XB; numericLabels=true)
    bw("badblocks", XB; maxBlockSize=130, minModuleSize=12)
    bw("weights", X; weights=W, minModuleSize=12)
    bw("user", X; blocks=ub, minModuleSize=8)
    bw("userbad", XB; blocks=ub, minModuleSize=8, numericLabels=true)
    bw("trim", X; minKMEtoStay=0.6, minModuleSize=12, n...)
    bw("core", X; minCoreKME=0.8, minCoreKMESize=12, minModuleSize=10, n...)
    bw("move", X; reassignThreshold=0.9, minModuleSize=10, deepSplit=4, n...)
    bw("movedel", X; reassignThreshold=0.9, minCoreKME=0.75, minCoreKMESize=9, minModuleSize=10, deepSplit=4, maxBlockSize=200, n...)
    bw("moveempty", X; reassignThreshold=1.1, minModuleSize=15, minKMEtoStay=0.1, deepSplit=4, blocks=ub, n...)
    bw("movesigned", X; networkType="signed", power=8, reassignThreshold=0.9, minModuleSize=8, deepSplit=3, n...)
    bw("bme", X; useBranchEigennodeDissim=true, minBranchEigennodeDissim=0.4, deepSplit=4, minModuleSize=8, n...)
    bw("bmesigned", XB; useBranchEigennodeDissim=true, mergeCutHeight=0.3, deepSplit=4, minModuleSize=8, networkType="signed",
       power=8, corType="bicor")
    st = (stabilityLabels=sl, minStabilityDissim=0.6, deepSplit=4, minModuleSize=8)
    bw("stab", X; st..., n...)
    bw("stabc", X; st..., stabilityCriterion="Common fraction", n...)
    bw("split", X; useBranchSplit=true, minBranchSplit=1.5, deepSplit=4, minModuleSize=8, n...)
    bw("cut", X; detectCutHeight=0.97, deepSplit=0, pamStage=false, minModuleSize=10)
    bw("cut2", X; maxCoreScatter=0.8, minGap=0.1, pamRespectsDendro=false)
    bw("cut3", X; maxAbsCoreScatter=0.93, minAbsGap=0.01, minSplitHeight=0.1)
    bw("cut4", X; minAbsSplitHeight=0.9, deepSplit=3)
    bw("grey", N; minModuleSize=30, detectCutHeight=0.9)
    bw("greynum", N; minModuleSize=30, detectCutHeight=0.9, numericLabels=true)
    bw("greyblock", XG; blocks=repeat(1:3; inner=120)[[1:200; 241:320]], minModuleSize=12, detectCutHeight=0.97, numericLabels=true)

    # R misaligns weights and stability labels when there are several blocks. A two-block run
    # must find in each block what a run on that block alone finds.
    two = repeat(1:2; inner=180)
    for (k, kw) in (("wblock", (weights=W, minModuleSize=8)), ("sblock", st))
        r = quietly(() -> blockwiseModules(X; blocks=two, reassignThreshold=0, numericLabels=true, kw...))
        for h in 1:2
            chk("bw", "$k$h/h1", r.dendrograms[h].height)
            u = r.unmergedColors[two .== h]
            low = minimum(u[u .> 0])
            chk("bw", "$k$h/unmerged", [x > 0 ? x - low + minimum(filter(>(0), R["$k$h/unmerged"])) : 0 for x in u])
        end
    end
    # The same with few samples and a threshold that matters, against single-block runs.
    x = X[1:14, :]
    kw = (st..., minStabilityDissim=0.7, stabilityCriterion="Common fraction", minModuleSize=5, deepSplit=2, reassignThreshold=0,
          numericLabels=true)
    whole = blockwiseModules(x; kw..., blocks=two).unmergedColors
    for h in 1:2
        g = findall(==(h), two)
        alone = blockwiseModules(x[:, g]; kw..., stabilityLabels=sl[g, :]).unmergedColors
        @test (whole[g] .> 0) == (alone .> 0) && length(unique(zip(whole[g], alone))) == length(unique(alone))
    end
    # A stability criterion and useBranchSplit together: R drops the first of them.
    both = blockwiseModules(X; st..., useBranchSplit=true, minBranchSplit=0, n...)
    chk("bw", "stab/unmerged", both.unmergedColors)

    G = C["grid"]
    for i in 1:180
        net, ct = G["g$i/types"]
        bad, r1, r2, mm, ds, core, stay, re, mch, mb, bme, stab, split = G["g$i/o"]
        x = (bad == 1 ? XB : X)[Int(r1):Int(r2), :]
        kw = (numericLabels=true, networkType=net, corType=ct, minModuleSize=mm, deepSplit=Int(ds), minCoreKME=core,
              minKMEtoStay=stay, reassignThreshold=re, mergeCutHeight=mch, maxBlockSize=mb)
        isnan(bme) || (kw = (; kw..., useBranchEigennodeDissim=true, minBranchEigennodeDissim=bme))
        isnan(stab) || (kw = (; kw..., stabilityLabels=sl, minStabilityDissim=stab))
        isnan(split) || (kw = (; kw..., useBranchSplit=true, minBranchSplit=split))
        r = quietly(() -> blockwiseModules(x; kw..., saveTOMs=haskey(G, "g$i/r"), saveTOMFileBase=joinpath(td, "g")))
        chk("grid", "g$i/u", r.unmergedColors)
        chk("grid", "g$i/c", r.colors)
        haskey(G, "g$i/r") && chk("grid", "g$i/r", quietly(() -> recutBlockwiseTrees(x, r.goodSamples, r.goodGenes, r.blocks,
            r.TOMFiles, r.dendrograms; corType=ct, networkType=net, minModuleSize=6, mergeCutHeight=0.3, numericLabels=true)).colors)
    end

    # The limit for assigning leftover genes is the height asked for, even above the whole tree.
    k = C["sa"]
    D1 = 1 .- TOMsimilarityFromExpr(X[Int.(vec(k["replace/2/s"])), :]; networkType="signed", power=k["replace/2/p"][1])
    h1 = hclust(D1; method="average")
    cutAt(; kw...) = cutreeDynamic(h1; distM=D1, cutHeight=0.995, deepSplit=2, kw...)
    @test maximum(h1.height) < 0.995
    @test cutAt() == cutAt(; maxPamDist=0.995) != cutAt(; maxPamDist=maximum(h1.height))

    # A block of one gene stops R.
    r = quietly(() -> blockwiseModules(X; blocks=[1; fill(2, 359)]))
    @test r.dendrograms[1] === nothing && r.colors[1] == "grey" && length(unique(r.colors)) == 3
    # A gene without variance: left out by the data check, otherwise an error unless replaced.
    XC = copy(X); XC[:, 7] .= 1
    @test_throws ArgumentError blockwiseModules(XC; checkMissingData=false)
    @test !blockwiseModules(XC).goodGenes[7]
    # Bad options and mistakes are not passed off as "no modules".
    @test_throws ArgumentError blockwiseModules(X; stabilityLabels=sl)
    @test_throws ArgumentError blockwiseModules(X; stabilityLabels=sl[1:9, :], minStabilityDissim=0.5)
    @test_throws ArgumentError blockwiseModules(X; power=31)
    @test_throws ArgumentError blockwiseModules(X; corType="spearman")
    @test_throws ArgumentError blockwiseModules(X; blocks=1:3)
    @test_throws MethodError blockwiseModules(X; deepSplit="x")
    before = copy(X); blockwiseModules(X; maxBlockSize=200); @test X == before

    # Saved overlaps: recutting, loading, and files that do not fit.
    base = joinpath(td, "a")
    b1 = blockwiseModules(X; maxBlockSize=150, saveTOMs=true, saveTOMFileBase=base)
    @test all(isfile, b1.TOMFiles)
    x1 = X[:, b1.blockGenes[1]]
    @test lowerTri2matrix(readBlockFile(b1.TOMFiles[1])) ≈ TOMsimilarityFromExpr(x1)
    args(r) = (r.goodSamples, r.goodGenes, r.blocks, r.TOMFiles, r.dendrograms)
    function rc(k, X, r; kw...)
        q = quietly(() -> recutBlockwiseTrees(X, args(r)...; kw...))
        res(k, q)
        foreach(b -> chk("bw", "$k/cut$b", q.cutreeLabels[b]), eachindex(q.cutreeLabels))
    end
    rc("re", X, b1)
    rc("rebest", X, b1; minModuleSize=10, deepSplit=4, mergeCutHeight=0.05, numericLabels=true, reassignThreshold=0.5)
    rc("rebme", X, b1; useBranchEigennodeDissim=true, deepSplit=4, minModuleSize=8, mergeCutHeight=0.3)
    rc("resplit", X, b1; useBranchSplit=true, minBranchSplit=1.5, deepSplit=4, minModuleSize=8)
    b2 = blockwiseModules(X; networkType="signed", corType="bicor", saveTOMs=true, saveTOMFileBase=joinpath(td, "b"))
    rc("rebicor", X, b2; networkType="signed", corType="bicor", minModuleSize=12, mergeCutHeight=0.35)
    b4 = blockwiseModules(X; corType="bicor", minModuleSize=8, saveTOMs=true, saveTOMFileBase=joinpath(td, "d"))
    for h in (0.2, 0.25, 0.3, 0.4, 0.5)     # merged by Pearson correlation all the same
        rc("remerge$h", X, b4; corType="bicor", minModuleSize=8, mergeCutHeight=h, numericLabels=true)
    end
    # With genes removed, R recuts onto the wrong genes.
    b3 = blockwiseModules(XB; maxBlockSize=130, minModuleSize=12, saveTOMs=true, saveTOMFileBase=joinpath(td, "c"))
    q = recutBlockwiseTrees(XB, args(b3)...; minModuleSize=12)
    @test q.colors == b3.colors && q.unmergedColors == b3.unmergedColors && isequal(q.MEs.eigengenes, b3.MEs.eigengenes)
    @test_throws ArgumentError recutBlockwiseTrees(X, b1.goodSamples, b1.goodGenes, b1.blocks, b1.TOMFiles[1:1], b1.dendrograms)

    # Loading is seen to use the file: overlaps from another power give that power's modules.
    blockwiseModules(X; maxBlockSize=150, power=3, saveTOMs=true, saveTOMFileBase=base)
    p3 = blockwiseModules(X; maxBlockSize=150, power=3)
    l = blockwiseModules(X; maxBlockSize=150, loadTOM=true, saveTOMFileBase=base)
    @test l.dendrograms[1].height ≈ p3.dendrograms[1].height && l.TOMFiles === nothing
    write(base * "-block.1.tom", "not a block")
    rm(base * "-block.2.tom")
    l = @test_logs (:warn, r"block 1") (:warn, r"block 2") match_mode=:any blockwiseModules(X; maxBlockSize=150, loadTOM=true, saveTOMFileBase=base)
    @test l.colors != p3.colors || l.dendrograms[1].height ≈ b1.dendrograms[1].height
    @test l.dendrograms[1].height ≈ b1.dendrograms[1].height
    @test_throws ArgumentError readBlockFile(base * "-block.1.tom")
end
