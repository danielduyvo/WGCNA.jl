using WGCNA, Test, Logging
isdefined(@__MODULE__, :EquivHarness) || include(joinpath(@__DIR__, "harness.jl"))
using .EquivHarness: loadcases, matches

@testset "module merging" begin
    C = loadcases("mergemodules")
    I = C["in"]
    int(k) = Int.(vec(I[k]))
    X1, X2, X3, lab, colr = I["X1"], I["X2"], I["X3"], int("lab"), vec(I["colr"])
    D = MultiData(a=X1, b=X2, c=X3)
    chk(case, k, got; kw...) = (ok = matches(got, C[case][k]; kw...); ok || println("    in $case $k"); @test ok)
    quietly(f) = with_logger(f, NullLogger())
    menames(m) = "ME" .* m.levels

    function chkME(k, M)
        for (s, m) in enumerate(M)
            chk("me", "$k/$s/names", menames(m))
            chk("me", "$k/$s/data", m.eigengenes; rtol=1e-8)
            chk("me", "$k/$s/ae", m.averageExpr)
            chk("me", "$k/$s/ve", m.varExplained)
            chk("me", "$k/$s/flags", vcat(m.validMEs, m.isPC, m.isHub, m.validAEs, m.allOK, m.allPC, m.allAEOK))
            chk("me", "$k/$s/colors", m.validColors)
        end
    end
    q = (verbose=0,)
    chkME("num", multiSetMEs(D; universalColors=lab, q...))
    chkME("col", multiSetMEs(D; universalColors=colr, excludeGrey=true, nPC=3, q...))
    chkME("bySet", multiSetMEs(D, Int.(I["bySet"]); q...))
    chkME("genes", multiSetMEs(D; universalColors=lab, useGenes=int("ug"), q...))
    DY = MultiData(a=X1, b=I["Y2"])
    quietly() do
        chkME("trap", multiSetMEs(DY; universalColors=lab, trapErrors=true, q...))
        chkME("trapall", multiSetMEs(DY; universalColors=lab, trapErrors=true, returnValidOnly=false, q...))
    end

    DZ = MultiData(a=I["Y1"], b=I["Y2"])
    f = (trapErrors=true, subHubs=false, impute=false, q...)
    chkME("fail", multiSetMEs(DZ; universalColors=lab, f...))
    chkME("failall", multiSetMEs(DZ; universalColors=lab, returnValidOnly=false, f...))
    chkME("failbyset", multiSetMEs(DZ, hcat(lab, lab); returnValidOnly=false, f...))
    # With useGenes, R writes the new colors to the wrong genes.
    v = multiSetMEs(DZ; universalColors=lab, useGenes=findall(>(2), lab), f...)[1].validColors
    @test v == [l in (3, 7) ? 0 : l for l in lab]

    chkTree(k, t) = t === nothing ? (@test C["merge"][k] == ["none"]) : for f in (:merge, :height, :order, :labels)
        chk("merge", "$k/$f", getfield(t, f); rtol=1e-8)
    end
    function chkMerge(k, x, labels; kw...)
        r = quietly(() -> mergeCloseModules(x, labels; q..., kw...))
        chk("merge", "$k/colors", r.colors)
        chkTree("$k/dendro", r.dendro)
        chkTree("$k/old", r.oldDendro)
        for w in (:oldMEs, :newMEs)
            m = getfield(r, w)
            if m === nothing
                @test C["merge"]["$k/$w"] == ["none"]
                continue
            end
            m isa AbstractVector && (m = m[end])
            chk("merge", "$k/$w/names", menames(m))
            chk("merge", "$k/$w", m.eigengenes; rtol=1e-8)
        end
        @test r.allOK && eltype(r.colors) == eltype(labels)
    end
    for h in (0.05, 0.15, 0.25, 0.45, 0.9)
        chkMerge("one$h", X1, lab; cutHeight=h)
        chkMerge("cons$h", D, colr; cutHeight=h)
    end
    h = (cutHeight=0.25,)
    chkMerge("noiter", X1, lab; h..., iterate=false)
    chkMerge("relabel", X1, lab; h..., relabel=true)
    chkMerge("relabelc", X1, colr; h..., relabel=true)
    chkMerge("relabelseq", X1, colr; h..., relabel=true, colorSeq=string.('A':'Z'))
    chkMerge("relabeltie", X1, int("tied"); cutHeight=0.01, relabel=true)
    chkMerge("abs", X1, lab; h..., useAbs=true)
    chkMerge("bicor", D, lab; cutHeight=0.3, corFnc="bicor", corOptions=(maxPOutliers=0.1,))
    chkMerge("quant", D, lab; h..., consensusQuantile=0.4)
    chkMerge("nonew", X1, lab; h..., getNewMEs=false)
    chkMerge("nograyME", X1, lab; h..., getNewUnassdME=false)
    chkMerge("unchanged", X1, lab; cutHeight=0, getNewUnassdME=false)
    chkMerge("unassd", X1, lab; h..., unassdColor=12)
    chkMerge("noneleft", X1, [l in 1:3 ? l : 0 for l in lab]; cutHeight=0.9)
    chkMerge("single", X1, [l == 4 ? 4 : 0 for l in lab])
    E = moduleEigengenes(X1, lab)
    chkMerge("given", X1, lab; MEs=E, h...)
    chkMerge("givenfew", X1, lab; MEs=moduleEigengenes(X1[:, 1 .<= lab .<= 5], lab[1 .<= lab .<= 5]), h...)
    chkMerge("givenmulti", D, lab; MEs=multiSetMEs(D; universalColors=lab, q...), h...)

    quietly() do
        chk("small", "cut", dynamicMergeCut.([3, 4, 5, 10, 30, 100, 500]))
        chk("small", "cut2", dynamicMergeCut.([5, 40]; mergeCor=1, Zquantile=1.96))
    end
    chk("small", "cut0", dynamicMergeCut(50; mergeCor=0))
    v = propVarExplained(X3, lab, E.eigengenes[1:13, 13:-1:1]; MEnames=reverse(menames(E)))
    chk("small", "pve", v.PVE; rtol=1e-8)
    chk("small", "pvenames", "PVE" .* v.modules)
    chk("small", "pveb", propVarExplained(X1, colr, moduleEigengenes(X1, colr); corFnc="bicor", corOptions=(maxPOutliers=0.05,)).PVE; rtol=1e-8)
    T3 = MultiData([DataSet(I["trait$s"]; colnames=["trait"]) for s in 1:3])
    a = addTraitToMEs(multiSetMEs(D; universalColors=lab, q...), T3)[3]
    chk("small", "addtrait", a.data; rtol=1e-8)
    chk("small", "addtraitnames", a.attrs[:colnames])
    function chkSig(k; kw...)
        r = multiData_eigengeneSignificance(D, T3, lab; kw...)
        for (f, g) in (("eigengeneSignificance", :eigengeneSignificance), ("p.value", :p_value), ("q.value", :q_value),
                       ("Z", :Z), ("nObservations", :nObservations), ("rows", :modules), ("sets", :setNames))
            haskey(C["sig"], "$k/$f") ? chk("sig", "$k/$f", getfield(r, g); rtol=1e-7) : (@test getfield(r, g) === nothing)
        end
    end
    chkSig("a"; getQvalues=true)
    chkSig("grey"; excludeGrey=false, setNames=["x", "y", "z"])
    chkSig("use"; useModules=[12, 3, 10])
    chkSig("bicor"; corAndPvalueFnc=bicorAndPvalue, corOptions=(maxPOutliers=0.1,), multiEigengenes=multiSetMEs(D; universalColors=lab, q...))
    chk("small", "hub", hubGeneSignificance(I["K"], vec(I["GS"])))
    chk("small", "align", alignExpr(I["XA"]))
    chk("small", "aligny", alignExpr(I["XA"], vec(I["y"])))

    XK, mm = I["XK"], vec(I["mm"])
    function chkKME(k, x=XK, colors=mm; kw...)
        r = quietly(() -> moduleMergeUsingKME(x, colors; kw...))
        chk("kme", "$k/colors", r.moduleColors)
        chk("kme", "$k/log", something(r.mergeLog, ["none"]))
    end
    chkKME("a")
    chkKME("low"; mergePercent=10)
    chkKME("thresh"; threshPercent=80, mergePercent=20)
    chkKME("num"; threshNumber=15, mergePercent=15)
    chkKME("noreassign"; reassignModules=false)
    chkKME("nogrey"; convertGrey=false, mergePercent=15)
    chkKME("neither"; convertGrey=false, reassignModules=false, mergePercent=5)
    chkKME("omit"; omitColors=["grey", "tan"], mergePercent=15)
    chkKME("scale"; reassignScale=0.8)
    for i in 1:6
        x, m = I["XQ$i"], vec(I["mq$i"])
        chkKME("noisy$i", x, m)
        chkKME("noisylow$i", x, m; mergePercent=12, threshPercent=30 + 10i)
        i in (3, 5) && foreach(p -> chkKME("grid$i/$p", x, m; mergePercent=p), 5:34)
    end
    EK, nk = I["EK"], vec(I["EKnames"])
    chkKME("given"; ME=EK[:, 6:-1:1], MEnames=nk[6:-1:1])
    chkKME("subset"; ME=EK[:, [1, 3, 5]], MEnames=nk[[1, 3, 5]], mergePercent=10)
    chk("levels", "names", menames(moduleEigengenes(X1[:, 1:48], repeat([1, 2, 10, 3, 11, 0], 8))))

    # Where R always fails.
    for s in ([1, 2], [2, 3], [2])
        r = mergeCloseModules(D, lab; useSets=s, h..., q...)
        w = mergeCloseModules(D[s], lab; h..., q...)
        @test r.colors == w.colors && r.dendro.merge == w.dendro.merge
        @test [r.newMEs[k].eigengenes for k in s] == [m.eigengenes for m in w.newMEs]
        @test all(k -> isempty(r.newMEs[k].levels), setdiff(1:3, s))
    end
    same = MultiData(X1, X1)
    for m in ("mean", "median")        # equalizing identical sets changes nothing
        @test mergeCloseModules(same, lab; equalizeQuantiles=true, quantileSummary=m, h..., q...).colors ==
              mergeCloseModules(same, lab; h..., q...).colors
    end
    one = moduleMergeUsingKME(XK, [c == "blue" ? c : "grey" for c in mm])
    @test Set(one.moduleColors) == Set(["blue", "grey"]) && one.mergeLog === nothing
    bad = quietly(() -> mergeCloseModules(X1, zero(lab); trapErrors=true, q...))
    @test !bad.allOK && bad.colors == zero(lab)
    @test_throws ArgumentError mergeCloseModules(X1, zero(lab); q...)
end
