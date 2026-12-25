using WGCNA, Test, Statistics
isdefined(@__MODULE__, :EquivHarness) || include(joinpath(@__DIR__, "harness.jl"))
using .EquivHarness: loadcases, matches

@testset "simulators" begin
    C = loadcases("simulate")
    ME, cause = C["in"]["ME"], C["in"]["cause"]
    chk(case, k, got) = (ok = matches(got, C[case][k]); ok || println("    in $case $k"); @test ok)

    for (k, f) in [("a", r -> simulateEigengeneNetwork(cause, 1, ME[:, 1]; rng=r)),
                   ("two", r -> simulateEigengeneNetwork(cause, [1, 5], ME[:, 1:2]; noise=0.1:0.1:0.6, rng=r)),
                   ("zero", r -> simulateEigengeneNetwork(cause, 1, ME[:, 1]; noise=[1, 0, 1, 0, 1, 1], rng=r)),
                   ("childless", r -> simulateEigengeneNetwork(cause, 4, ME[:, 1]; rng=r))]
        r = RRNG(5)
        n = f(r)
        chk("net", "$k/x", n.eigengenes)
        chk("net", "$k/levels", n.levels)
        chk("net", "$k/next", r_runif(r))
    end
    for (k, args, kw) in [("a", (20,), (;)), ("near", (20, 15), (;)),
                          ("signed", (9, 5), (signed=true, minCor=0.5, maxCor=0.9, corPower=2.5)),
                          ("neg", (13, 7), (propNegativeCor=0.45, corPower=0.5)), ("allneg", (6, 3), (propNegativeCor=1,)),
                          ("means", (4, 3), (geneMeans=1:7,)), ("one", (1,), (;))]
        r = RRNG(6)
        m = simulateModule(ME[:, 1], args...; kw..., rng=r)
        chk("module", "$k/x", m.datExpr)
        chk("module", "$k/kME", m.trueKME)
        chk("module", "$k/next", r_runif(r))
    end
    for (k, order, kw) in [("a", 1:80, (averageModuleSize=8, averageExpr=0.2, moduleSpacing=2)),
                           ("rev", 60:-1:1, (minCor=0.4, maxCor=0.7, corPower=2, averageModuleSize=5, averageExpr=1, moduleSpacing=1)),
                           ("frac", 1:70, (averageModuleSize=4, averageExpr=0.5, moduleSpacing=1.3)),
                           ("frac2", 1:71, (averageModuleSize=9, averageExpr=0.5, moduleSpacing=1.15))]
        r = RRNG(7)
        chk("layer", "$k/x", simulateSmallLayer(order, 12; kw..., rng=r))
        chk("layer", "$k/next", r_runif(r))
    end
    pr = [0.2, 0.1, 0.2, 0.05, 0.15]
    for (k, n, p, kw) in [("a", 60, pr, (;)),
                          ("out", 60, pr, (leaveOut=[1, 3], minCor=0.1:0.1:0.4, maxCor=[1, 0.9, 0.8, 0.7], signed=true)),
                          ("layers", 90, pr, (nSubmoduleLayers=2, nScatteredModuleLayers=2, geneMeans=(1:90) ./ 10)),
                          ("quiet", 41, pr, (backgroundNoise=0, corPower=2, propNegativeCor=0.2)),
                          ("full", 30, [0.3, 0.3, 0.2, 0.1, 0.1], (;))]
        r = RRNG(8)
        e = simulateDatExpr(ME[:, 1:4], n, p; kw..., rng=r, verbose=0)
        for f in (:datExpr, :setLabels, :allLabels, :labelOrder, :trueKME)
            chk("expr", "$k/$f", getfield(e, f))
        end
        chk("expr", "$k/trueKME.whichMod", e.trueKME_whichMod)
        chk("expr", "$k/next", r_runif(r))
    end
    E = MultiData(A=ME[:, 1:3], B=ME[1:9, 3:5])
    for (k, kw) in [("a", (;)), ("out", (leaveOut=C["in"]["leaveOut"] .== 1, nScatteredModuleLayers=1)), ("quiet", (backgroundNoise=0,))]
        m = simulateMultiExpr(E, 50, [0.3, 0.2, 0.1, 0.1]; kw..., rng=9, verbose=0)
        for s in 1:2
            chk("multi", "$k/x$s", m.multiExpr[s].data)
        end
        for f in (:setLabels, :allLabels, :labelOrder)
            chk("multi", "$k/$f", getfield(m, f))
        end
        @test names(m.multiExpr) == ["A", "B"] && mtd_colnames(m.multiExpr)[50] == "Gene.50"
    end
    five(; kw...) = simulateDatExpr5Modules(; MEturquoise=ME[:, 1], MEblue=ME[:, 2], MEbrown=ME[:, 3], MEyellow=ME[:, 4],
                                            MEgreen=ME[:, 5], rng=10, kw...)
    for (k, kw) in [("a", (nGenes=100,)),
                    ("nobg", (nGenes=60, simulateProportions=[0.2, 0.2, 0.15, 0.1, 0.05], SDnoise=2, backgroundCor=false, colorLabels=["a", "b", "c", "d", "e"])),
                    ("bg", (nGenes=50, simulateProportions=[0.25, 0.15, 0.1, 0.1, 0.1], backgroundCor=true))]
        r = five(; kw...)
        chk("five", "$k/x", r.datExpr)
        chk("five", "$k/truemodule", r.truemodule)
    end

    # Where R fails or ignores its input.
    @test size(simulateModule(ME[:, 1], 5; propNegativeCor=0).datExpr) == (12, 5)
    @test size(simulateModule(ME[:, 1], 0).datExpr) == (12, 0)
    r = five(nGenes=24, simulateProportions=3 .* [0.10, 0.08, 0.06, 0.04, 0.02])
    @test size(r.datExpr, 2) == 24 == length(r.truemodule)
    g = simulateMultiExpr(E, 50, [0.3, 0.2, 0.1, 0.1]; geneMeans=1:50, rng=9, verbose=0)
    @test all(s -> vec(mean(s.data; dims=1)) ≈ 1:50, g.multiExpr)
    cycle = zeros(3, 3)
    cycle[2, 1] = cycle[1, 2] = 1
    @test_throws ArgumentError simulateEigengeneNetwork(cycle, 1, ME[:, 1])
    @test_throws ArgumentError simulateDatExpr(ME[:, 1:4], 60, [0.4, 0.4, 0.2, 0.1, 0.1]; verbose=0)
    @test simulateDatExpr(ME[:, 1:4], 60, pr; verbose=0).datExpr != simulateDatExpr(ME[:, 1:4], 60, pr; verbose=0).datExpr
end
