using WGCNA, Test, Logging
include("consensusdata.jl")

@testset "consensus calculations" begin
    C = loadcases("consensus")
    chk = checker(C)
    A = MultiData([DataSet(vec(CIN["A$s"])) for s in 1:3], SETS)
    N = MultiData([DataSet(vec(CIN["N$s"])) for s in 1:3], SETS)
    td = mktempdir()

    function cc(k, d, o; counts=true, kw...)
        r = consensusCalculation(d, o; randomSeed=7, saveConsensusData=false, verbose=0, kw...)
        chk("cc", "$k/v", vec(BD_getData(r.consensusData; blocks=1))[1:11:end])
        counts && chk("cc", "$k/n", r.originCount)
        r
    end
    for cal in ("none", "single quantile", "full quantile")
        for q in (0, 0.25, 0.5, 1)
            cc("$cal $q", A, co(calibration=cal, consensusQuantile=q, sampleForCalibrationFactor=10))
        end
        # Rounding decides whether an entry equal to the weighted mean counts as above it.
        r = cc("$cal mean", A, co(calibration=cal, useMean=true, setWeights=[1, 3, 0.5], calibrationQuantile=0.8, sampleForCalibration=false); counts=false)
        @test all(abs.(r.originCount .- vec(C["cc"]["$cal mean/n"])) .<= 3)
    end
    for q in (0, 0.3, 1), neg in 0:1
        cc("neg $q $neg", N, co(calibration="none", consensusQuantile=q, suppressNegativeResults=neg == 1))
    end
    r = cc("negmean", N, co(calibration="none", useMean=true); counts=false)       # R counts missing entries as if they were 0
    v = vec(BD_getData(r.consensusData; blocks=1))
    @test r.originCount == [count(x.data .<= v) for x in N]
    cc("one", A[1:1], co(calibration="single quantile"))
    cc("two", A[2:3], co(consensusQuantile=0.4))

    sq = co(calibration="single quantile", sampleForCalibrationFactor=10, analysisName="sq")
    fq, mn = co(consensusQuantile=0.5, analysisName="fq"), co(calibration="none", useMean=true)
    trees = Dict("flat" => tr(sq, SETS), "nest" => tr(sq, ["a", tr(sq, ["b", "c"])]),
        "deep" => tr(fq, [tr(sq, ["c", tr(fq, ["a", "b"])]), "b"]), "mix" => tr(mn, [tr(fq, ["a", "c"]), tr(sq, ["b", "a"]), "c"]),
        "order" => tr(sq, ["c", "a"]))
    for (k, t) in trees
        r = hierarchicalConsensusCalculation(A, t; randomSeed=11, saveConsensusData=false, verbose=0)
        chk("hc", "$k/v", vec(BD_getData(r.consensusData; blocks=1))[1:11:end])
        chk("hc", "$k/n", r.originCount)
        chk("hc", "$k/s", simpleHierarchicalConsensusCalculation(N, t)[1:11:end])
        @test consensusTreeInputs(t) == vec(C["hc"]["$k/i"])
    end
    chk("hc", "simple", simpleConsensusCalculation(N, co(consensusQuantile=0.3))[1:11:end])
    @test consensusTreeInputs(trees["deep"]; flatten=false) == [["c", "a", "b"], "b"]

    # Where R fails: saving results of unnamed nested trees, calibration samples, and choosing blocks.
    plain(t) = vec(BD_getData(t.consensusData; blocks=1))
    file(x) = joinpath(td, x)
    bare(x) = x isa String ? x : tr(co(; (f => getfield(x.consensusOptions, f) for f in (:calibration, :sampleForCalibrationFactor,
        :consensusQuantile))...), bare.(x.inputs))
    for cache in (false, true), t in ("nest", "deep")
        want = plain(hierarchicalConsensusCalculation(A, trees[t]; randomSeed=11, saveConsensusData=false, verbose=0))
        r = hierarchicalConsensusCalculation(A, bare(trees[t]); randomSeed=11, verbose=0, useDiskCache=cache, cacheDir=td,
            consensusDataFileNames=file("$cache$t-%a-%b.blk"), keepIntermediateResults=true)
        @test r.consensusData.external && plain(r) == want
        @test length(r.inputs) == 2
        BD_checkAndDeleteFiles(r.consensusData)
    end
    rm.(filter(isfile, readdir(td; join=true)))
    r = hierarchicalConsensusCalculation(A, trees["flat"]; randomSeed=11, saveConsensusData=false, getCalibrationSamples=true, verbose=0)
    s = r.calibrationSamples[1]
    @test s.dataSamples == reduce(hcat, [vec(CIN["A$i"])[s.sampleIndex] for i in 1:3])
    r = hierarchicalConsensusCalculation(A, bare(trees["nest"]); verbose=0, consensusDataFileNames=file("c-%a-%b.blk"))
    @test_throws ArgumentError hierarchicalConsensusCalculation(A, trees["nest"]; verbose=0, consensusDataFileNames=file("d-%a-%b.blk"))
    foreach(rm, filter(contains("d-"), readdir(td; join=true)))
    @test readdir(td) == [basename(r.consensusData.fileNames[1])]       # intermediate files are gone
    B = MultiData([DataSet(newBlockwiseData([x.data[1:1000], x.data[1001:3000]])) for x in A], SETS)
    whole = consensusCalculation(B, co(calibration="none"); verbose=0)
    second = consensusCalculation(B, co(calibration="none"); useBlocks=2, verbose=0)
    @test BD_nBlocks(second.consensusData) == 1 && plain(second) == vec(BD_getData(whole.consensusData; blocks=2))
    cal = consensusCalculation(A, co(calibration="full quantile"); saveCalibratedIndividualData=true, verbose=0,
                               calibratedIndividualDataFilePattern=file("cal-%s-%b.blk"))
    each_ = [vec(BD_getData(x; blocks=1)) for x in cal.calibratedIndividualData]
    @test min.(each_...) == plain(cal)
    @test_throws ArgumentError consensusCalculation(A, co(); saveConsensusData=true, consensusDataFileNames="x", verbose=0)
    @test_throws ArgumentError hierarchicalConsensusCalculation(A, tr(sq, ["a", "zz"]); verbose=0)

    # Overlaps
    two = Int.(vec(CIN["two"]))
    function ct(k, d; kw...)
        r = quietly(() -> consensusTOM(d; kw..., saveIndividualTOMs=false, saveConsensusTOMs=false, returnTOMs=true, verbose=0))
        for (b, t) in enumerate(r.consensusTOM)
            chk("ct", "$k/t$b", t[1:97:end])
        end
        @test !haskey(C["ct"], "$k/t$(length(r.consensusTOM) + 1)")
        chk("ct", "$k/n", r.originCount)
        chk("ct", "$k/g", r.goodSamplesAndGenes.goodGenes)
        r
    end
    basic = ct("basic", D)
    ct("q", D; consensusQuantile=0.5, networkType="signed", power=[8, 10, 12], TOMType="signed", TOMDenom="mean")
    ct("full", D; networkCalibration="full quantile", consensusQuantile=0.25)
    ct("full", D; networkCalibration="full quantile", consensusQuantile=0.25, useDiskCache=true, cacheDir=td)
    ct("none", D; networkCalibration="none", corType="bicor", maxPOutliers=0.1)
    ct("mean", D; useMean=true, setWeights=[1, 2, 4])
    ct("blocks", D; blocks=two)
    ct("auto", DB; maxBlockSize=120, nPreclusteringCenters=20)
    ct("bad", DB)
    ct("user", D; blocks=two, useBlocks=2)
    ct("nosample", D; sampleForCalibration=false, calibrationQuantile=0.9)
    s = consensusTOM(D; saveIndividualTOMs=false, saveConsensusTOMs=false, getNetworkCalibrationSamples=true, verbose=0).networkCalibrationSamples[1]
    chk("ct", "si", s.sampleIndex[1:97:end])
    chk("ct", "sv", s.TOMSamples[1:97:end, :])
    # Files give the same result, and a subset of sets (an error in R) that of the sets alone.
    r = consensusTOM(D; individualTOMFileNames=file("i-%s-%b"), consensusTOMFilePattern=file("t-%b"), returnTOMs=true, verbose=0)
    @test r.consensusTOM == basic.consensusTOM && isfile(r.TOMFiles[1])
    sub = consensusTOM(; individualTOMInfo=r.individualTOMInfo, useIndivTOMSubset=[1, 3], saveConsensusTOMs=false, returnTOMs=true, verbose=0)
    alone = consensusTOM(D[[1, 3]]; saveIndividualTOMs=false, saveConsensusTOMs=false, returnTOMs=true, verbose=0)
    @test sub.consensusTOM == alone.consensusTOM && sub.nSets == 2
    mean_ = (saveConsensusTOMs=false, returnTOMs=true, useMean=true, verbose=0)
    @test consensusTOM(; individualTOMInfo=r.individualTOMInfo, useIndivTOMSubset=[1, 3], setWeights=[1, 5, 3], mean_...).consensusTOM ==
          consensusTOM(D[[1, 3]]; saveIndividualTOMs=false, setWeights=[1, 3], mean_...).consensusTOM
    @test_throws ArgumentError consensusTOM(D; saveIndividualTOMs=false, consensusTOMFilePattern="fixed", verbose=0)

    no = newNetworkOptions()
    nb = newNetworkOptions(correlationOptions=newCorrelationOptions(corType="bicor"), networkType="signed", power=12)
    nu = newNetworkOptions(networkType="unsigned", TOMType="unsigned", TOMDenom="min", power=5)
    sq = co(calibration="single quantile", analysisName="x")
    fq = co(consensusQuantile=0.5, analysisName="y")
    flat, nest = tr(sq, SETS), tr(sq, ["c", tr(fq, ["a", "b"])])
    function ht(k, d, n, t; kw...)
        for cache in (false, true)
            r = quietly(() -> hierarchicalConsensusTOM(t; multiExpr=d, networkOptions=n, kw..., keepIndividualTOMs=false,
                saveConsensusTOM=false, verbose=0, useDiskCache=cache, cacheDir=td))
            for b in 1:BD_nBlocks(r.consensusData)
                chk("ht", "$k/t$b", vec(BD_getData(r.consensusData; blocks=b))[1:97:end])
            end
            chk("ht", "$k/n", r.originCount)
        end
    end
    ht("flat", D, no, flat)
    ht("nest", D, MultiData([DataSet(o) for o in (no, nb, nu)], SETS), nest)
    ht("blocks", D, no, nest; blocks=two)
    ht("auto", DB, nu, flat; maxBlockSize=120, nPreclusteringCenters=20)
    s5 = co(calibration="single quantile", sampleForCalibrationFactor=5)
    ht("stream", D, no, tr(s5, ["b", tr(s5, ["a", "c"])]); blocks=two)
    ct("stream", D; blocks=two, sampleForCalibrationFactor=5)
    ht("weights", D, no, flat; multiWeights=DW)
    ht("badweights", DB, nu, nest; multiWeights=DW)
    low = copy(DW[2].data)
    low[1:15, [5, 200]] .= 1 / 1024
    ht("lowweights", D, no, flat; multiWeights=MultiData([DW[1], DataSet(low), DW[3]], SETS))
    r = consensusDissTOMandTree(D, 8)
    chk("dt", "d", vec(r.consensusTOM)[1:211:end])
    chk("dt", "h", r.consTree.height)
    chk("dt", "o", r.consTree.order)
    @test length(consensusDissTOMandTree(mtd_subset(D[1:1]; colIndex=1:50), 6).consTree.order) == 50    # too few for R
    @test isempty(filter(f -> occursin(r"jl_|-\d-\d$", f) && !startswith(f, "i-"), readdir(td)))         # no temporary files left
end
