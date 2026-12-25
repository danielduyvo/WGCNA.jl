using WGCNA, Test, Logging
include("consensusdata.jl")

@testset "consensus modules" begin
    C = loadcases("consensusmodules")
    chk = checker(C)
    td = mktempdir()
    file(x) = joinpath(td, x)
    function mes(case, k, M)
        chk(case, "$k/names", "ME" .* M[1].levels)
        for (s, m) in enumerate(M)
            chk(case, "$k/ME$s", m.eigengenes; rtol=1e-7, atol=1e-9)
        end
    end
    function bcm(k, d; count=true, kw...)
        r = quietly(() -> blockwiseConsensusModules(d; kw...))
        chk("bcm", "$k/u", r.unmergedColors)
        chk("bcm", "$k/c", r.colors)
        chk("bcm", "$k/b", zeroNA(r.blocks))
        mes("bcm", k, r.multiMEs)
        count && chk("bcm", "$k/n", r.originCount)          # R counts the last block only
        for (b, t) in enumerate(r.dendrograms)
            chk("bcm", "$k/h$b", t.height)
        end
        r
    end
    n = (numericLabels=true, mergeCutHeight=0, minModuleSize=5, deepSplit=4)
    two = Int.(vec(CIN["two"]))
    bcm("default", D)
    bcm("num", D; numericLabels=true, minModuleSize=8, mergeCutHeight=0.3)
    bcm("signed", D; networkType="signed", power=[8, 10, 12], minModuleSize=8, consensusQuantile=0.5)
    bcm("bicor", D; corType="bicor", maxPOutliers=0.1, minModuleSize=8)
    bcm("bad", DB; minModuleSize=8)
    bcm("badblocks", DB; minModuleSize=8, maxBlockSize=120, numericLabels=true, count=false)
    bcm("two", D; blocks=two, minModuleSize=8, count=false)
    bcm("fresh", D; blocks=two, minModuleSize=8, sampleForCalibrationFactor=5, count=false)
    bcm("stream", D; blocks=two, minModuleSize=8, sampleForCalibrationFactor=5, count=false, saveConsensusTOMs=true, consensusTOMFilePattern=file("s%b"))
    foreach(rm, readdir(td; join=true))
    bcm("mean", D; useMean=true, setWeights=[1, 2, 3], minModuleSize=8)
    bcm("move", D; reassignThresholdPS=3, n...)
    bcm("bme", D; useBranchEigennodeDissim=true, minBranchEigennodeDissim=0.4, n...)
    bcm("stab", D; stabilityLabels=STAB, minStabilityDissim=0.5, n...)
    bcm("grey", D; detectCutHeight=0.3, minModuleSize=30)
    bcm("onset", D[1:2]; minModuleSize=8, trimmingConsensusQuantile=0.3)

    # Other routes to the same result: overlaps on disk, saved, or given.
    o = (minModuleSize=8, numericLabels=true)
    ref = blockwiseConsensusModules(D; o..., blocks=two)
    same(r) = @test r.colors == ref.colors && r.originCount == ref.originCount && r.dendrograms[2].height == ref.dendrograms[2].height
    same(blockwiseConsensusModules(D; o..., blocks=ifelse.(two .== 1, 2, 7), useDiskCache=true, cacheDir=td))
    @test isempty(readdir(td))
    info = blockwiseIndividualTOMs(D; blocks=two, saveTOMs=false)
    same(blockwiseConsensusModules(D; o..., individualTOMInfo=info))
    sub = blockwiseConsensusModules(D[[1, 3]]; o..., individualTOMInfo=info, useIndivTOMSubset=[1, 3])
    @test sub.colors == blockwiseConsensusModules(D[[1, 3]]; o..., blocks=two).colors
    saved = blockwiseConsensusModules(D; o..., blocks=two, saveConsensusTOMs=true, saveIndividualTOMs=true, getNetworkCalibrationSamples=true,
        individualTOMFileNames=file("i%s-%b"), consensusTOMFilePattern=file("c%b"))
    @test length(readdir(td)) == 8 && length(saved.networkCalibrationSamples) == 2
    again = blockwiseConsensusModules(D; o..., consensusTOMInfo=saved.consensusTOMInfo)
    @test again.colors == saved.colors && again.originCount == saved.originCount
    # Stability labels with two blocks (misaligned in R) must act as in a run on each block alone.
    st = (n..., minStabilityDissim=0.5, networkCalibration="none")
    whole = blockwiseConsensusModules(D; st..., stabilityLabels=STAB, blocks=two).unmergedColors
    for h in 1:2
        g = findall(==(h), two)
        alone = blockwiseConsensusModules(mtd_subset(D; colIndex=g); st..., stabilityLabels=STAB[g, :]).unmergedColors
        @test (whole[g] .> 0) == (alone .> 0) && length(unique(zip(whole[g], alone))) == length(unique(alone))
    end

    G = C["grid"]
    nRecut = 0
    for i in 1:150
        k = "g$i"
        net, ct, cal = G["$k/s"]
        bad, ns, few, bme, stab, mm, ds, core, stay, re, mch, mb, q, tq, mq, power = G["$k/o"]
        d = (bad == 1 ? DB : D)[1:Int(ns)]
        few == 1 && (d = mtd_subset(d; rowIndex=[5:16 for _ in 1:Int(ns)]))
        kw = (numericLabels=true, networkType=net, corType=ct, networkCalibration=cal, minModuleSize=mm, deepSplit=Int(ds), minCoreKME=core,
              minKMEtoStay=stay, reassignThresholdPS=re, mergeCutHeight=mch, maxBlockSize=mb, consensusQuantile=q,
              trimmingConsensusQuantile=tq, mergeConsensusQuantile=mq, power=power)
        isnan(bme) || (kw = (; kw..., useBranchEigennodeDissim=true, minBranchEigennodeDissim=bme))
        isnan(stab) || (kw = (; kw..., stabilityLabels=STAB, minStabilityDissim=stab))
        r = quietly(() -> blockwiseConsensusModules(d; kw..., saveConsensusTOMs=i <= 50, consensusTOMFilePattern=file("g%b")))
        haskey(G, "$k/c") || (println("    no R result for $k"); continue)
        chk("grid", "$k/u", r.unmergedColors)
        chk("grid", "$k/c", r.colors)
        haskey(G, "$k/r") || continue
        nRecut += 1
        chk("grid", "$k/r", quietly(() -> recutConsensusTrees(d, r.goodSamples, r.goodGenes, r.blocks, r.TOMFiles, r.dendrograms;
            corType=ct, networkType=net, minModuleSize=6, mergeCutHeight=0.25, trimmingConsensusQuantile=0.25,
            useBranchEigennodeDissim=iseven(i), minBranchEigennodeDissim=0.4, deepSplit=3, numericLabels=true)).colors)
    end
    @test nRecut > 15

    no = newNetworkOptions()
    nb = newNetworkOptions(correlationOptions=newCorrelationOptions(corType="bicor"), networkType="signed", power=10)
    nu = newNetworkOptions(networkType="unsigned", TOMType="unsigned", TOMDenom="min", power=5)
    nets = Dict(k => MultiData([DataSet(x) for x in v], SETS) for (k, v) in ("no" => (no, no, no), "nu" => (nu, nu, nu), "mix" => (no, nb, nu)))
    sq = co(calibration="single quantile", analysisName="x")
    fq = co(consensusQuantile=0.5, analysisName="y")
    mn = co(calibration="none", useMean=true, analysisName="z")
    trees = Dict("flat" => tr(sq, SETS), "nest" => tr(sq, ["c", tr(fq, ["a", "b"])]), "mean" => tr(mn, SETS), "sub" => tr(fq, ["c", "a"]))
    E = multiSetMEs(D; universalColors=MOD, excludeGrey=true, verbose=0)
    Zs = MultiData([DataSet(Matrix(mapslices(v -> (v .- sum(v) / length(v)) ./ sqrt(sum(abs2, v .- sum(v) / length(v)) / (length(v) - 1)), x.data; dims=1))) for x in D], SETS)
    for (t, tree) in trees, (nn, net) in nets, cal in 0:1
        i = consensusTreeInputs(tree)
        e = E[[findfirst(==(s), SETS) for s in i]]
        kw = (setNames=i, calibrate=cal == 1)
        chk("me", "$t $nn $cal/d", hierarchicalConsensusMEDissimilarity(e, net, tree; kw...))
        chk("me", "$t $nn $cal/o", "ME" .* orderMEsByHierarchicalConsensus(e, net, tree; kw...)[1].levels)
        cal == 0 && chk("me", "$t $nn $cal/b", [hierarchicalBranchEigengeneDissim(pick_sets(Zs, i), 1:40, 50:80, pick_sets(net, i), tree)])
    end
    # With a grey eigengene R loses a module. The proper ones must keep their order, with grey last.
    lab = [i <= 40 ? 0 : m for (i, m) in enumerate(MOD)]
    a = orderMEsByHierarchicalConsensus(multiSetMEs(D; universalColors=lab, verbose=0), nets["no"], trees["flat"])[1].levels
    b = orderMEsByHierarchicalConsensus(multiSetMEs(D; universalColors=lab, excludeGrey=true, verbose=0), nets["no"], trees["flat"])[1].levels
    @test a == vcat(b, "0")

    P = C["pm"]
    keep = [1:2; 4:99; 102:199; 201:300]
    for i in 1:60
        k = "p$i"
        t, nn = P["$k/s"]
        bad, h, mm, core, stay, it, cal, w = P["$k/o"]
        l = Int.(vec(P["$k/l"]))
        d = bad == 1 ? mtd_subset(DB; colIndex=keep) : D
        kw = (networkOptions=nets[nn], consensusTree=trees[t], verbose=0)
        pr = (multiWeights=w == 1 ? DW : nothing, minModuleSize=mm, minCoreKME=core, minKMEtoStay=stay)
        p = quietly(() -> pruneConsensusModules(d, l; kw..., pr...))
        haskey(P, "$k/p") ? chk("pm", "$k/p", p) : println("    no R pruning for $k")
        # Colors must be pruned like numbers. R prunes other modules.
        @test quietly(() -> pruneConsensusModules(d, labels2colors(l); kw..., pr...)) == labels2colors(p)
        m = quietly(() -> hierarchicalMergeCloseModules(d, l; kw..., cutHeight=h, iterate=it == 1, relabel=cal == 1, calibrateMESimilarities=cal == 1))
        if haskey(P, "$k/m")
            chk("pm", "$k/m", m.labels)
            chk("pm", "$k/ok", [m.allOK])
            haskey(P, "$k/h") && chk("pm", "$k/h", m.oldDendro.height)
        end
        q = quietly(() -> pruneAndMergeConsensusModules(d, l; kw..., pr..., mergeCutHeight=h, iterate=it == 1, calibrateMergingSimilarities=cal == 1))
        haskey(P, "$k/pm") && chk("pm", "$k/pm", q.labels)
    end

    chk("pm", "small", pruneConsensusModules(D, MOD; networkOptions=nets["no"], consensusTree=trees["flat"], minModuleSize=35, minKMEtoStay=-1, verbose=0))

    function hcm(k, d, nn, t; kw...)
        r = quietly(() -> hierarchicalConsensusModules(d; networkOptions=nets[nn], consensusTree=trees[t], saveConsensusTOM=false, kw...))
        chk("hcm", "$k/l", r.labels)
        chk("hcm", "$k/u", r.unmergedLabels)
        mes("hcm", k, r.multiMEs)
        for (b, x) in enumerate(r.dendrograms)
            chk("hcm", "$k/h$b", x.height)
        end
        r
    end
    first_ = hcm("default", D, "no", "flat")
    hcm("nest", D, "mix", "nest"; minModuleSize=8)
    hcm("blocks", D, "nu", "nest"; maxBlockSize=120, minModuleSize=8, nPreclusteringCenters=20)
    hcm("large", D, "no", "flat"; maxBlockSize=230, minModuleSize=8, nPreclusteringCenters=20)
    hcm("weights", D, "no", "mean"; multiWeights=DW, minModuleSize=8, excludeGrey=true)
    hcm("sub", D, "no", "sub"; minModuleSize=8)
    # Splitting genes into blocks must leave the random stream for calibration alone.
    trees["small"] = tr(co(calibration="single quantile", sampleForCalibrationFactor=5), SETS)
    hcm("stream", D, "no", "small"; maxBlockSize=120, minModuleSize=8, nPreclusteringCenters=20)
    given = hierarchicalConsensusTOM(trees["flat"]; multiExpr=D, networkOptions=nets["no"], maxBlockSize=5000, keepIndividualTOMs=false, saveConsensusTOM=false, verbose=0)
    @test hierarchicalConsensusModules(D; consensusTOMInfo=given).labels == first_.labels
    # With genes removed, R gives them other genes' labels. The rest must be as in a run without them.
    r = quietly(() -> hierarchicalConsensusModules(DB; networkOptions=nets["no"], consensusTree=trees["flat"], saveConsensusTOM=false, minModuleSize=8))
    good = r.blockInfo.goodSamplesAndGenes
    @test all(==(0), r.labels[.!good.goodGenes]) && count(good.goodGenes) == 296
    clean = quietly(() -> hierarchicalConsensusModules(mtd_subset(DB; rowIndex=good.goodSamples, colIndex=good.goodGenes);
        networkOptions=nets["no"], consensusTree=trees["flat"], saveConsensusTOM=false, minModuleSize=8))
    @test clean.labels == r.labels[good.goodGenes]

    H = C["hgrid"]
    for i in 1:50
        k = "g$i"
        t, nn, crit = H["$k/s"]
        it, bme, st, mm, ds, mch, core, stay, mb = H["$k/o"]
        kw = (minModuleSize=mm, deepSplit=Int(ds), mergeCutHeight=mch, minCoreKME=core, minKMEtoStay=stay, maxBlockSize=mb,
              iteratePruningAndMerging=it == 1, nPreclusteringCenters=20)
        isnan(bme) || (kw = (; kw..., useBranchEigennodeDissim=true, minBranchEigennodeDissim=bme))
        isnan(st) || (kw = (; kw..., stabilityLabels=STAB, minStabilityDissim=st, stabilityCriterion=crit))
        r = quietly(() -> hierarchicalConsensusModules(D; networkOptions=nets[nn], consensusTree=trees[t], saveConsensusTOM=false, kw...))
        haskey(H, "$k/l") || (println("    no R result for hgrid $k"); continue)
        chk("hgrid", "$k/l", r.labels)
        chk("hgrid", "$k/u", r.unmergedLabels)
    end
    r = quietly(() -> sampledHierarchicalConsensusModules(D, 3; networkOptions=nets["no"], consensusTree=trees["nest"], nPowerCheckSamples=100,
        minModuleSize=8, saveConsensusTOM=false, verbose=0))
    for i in 1:3
        chk("shc", "$i/l", r[i].mods.labels)
        chk("shc", "$i/s", reduce(vcat, r[i].samples))
        chk("shc", "$i/p", r[i].powers)
    end
end
