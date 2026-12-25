using WGCNA, Test, Logging, Random
isdefined(@__MODULE__, :EquivHarness) || include(joinpath(@__DIR__, "harness.jl"))
using .EquivHarness: loadcases, matches

const C = loadcases("preservation")
const I, R = C["in"], C["mp"]
const SETS = ["A", "B", "C"]
const GROUPS = (:quality, :preservation, :accuracy, :referenceSeparability, :testSeparability)
const MOD, TESTMOD = Int.(vec(I["mod"])), Int.(vec(I["testmod"]))
const IX = Dict(s => Int.(vec(I["ix$s"])) for s in SETS)
sets(f; kw...) = MultiData([DataSet(f(s); colnames=["g$i" for i in IX[s]]) for s in SETS], SETS)
const D, N, W = sets(s -> I["D$s"]), sets(s -> I["N$s"]), sets(s -> I["W$s"])
const AD = sets(s -> adjacency(I["D$s"]; power=2))
const COLS = Dict("A" => MOD[IX["A"]], "B" => TESTMOD[IX["B"]], "C" => MOD[IX["C"]])
words(c) = Dict(k => labels2colors(v) for (k, v) in c)
norm2(v) = sqrt(sum(abs2, v))
only_(s) = Dict(s => COLS[s])
mp(args...; nPermutations=4, kw...) = with_logger(() -> modulePreservation(args...; nPermutations=nPermutations, verbose=0, kw...), NullLogger())

# Permutation statistics are differences of nearly equal numbers divided by small ones, so
# their Z scores repeat R's less closely than the statistics themselves.
function same(k, got, ref; kw...)
    ok = matches(got, ref; kw...)
    ok || println("    in ", k)
    @test ok
end
# `noise = (statistic, its column, module, i, t)` leaves out one statistic that is rounding noise in R.
function check(k, r; rtol=1e-6, stat=1e-8, noise=nothing)
    found = 0
    for i in eachindex(r.quality.Z), t in eachindex(r.quality.Z[i])
        key = "$k $i $t"
        @test haskey(R, "$key/v") == (r.quality.Z[i][t] !== nothing)
        haskey(R, "$key/v") || continue
        found += 1
        names, values_, skip_ = String[], Float64[], Bool[]
        for g in GROUPS, f in (:observed, :Z, :log_p, :log_pBonf, :q)
            r[g][f] === nothing && continue
            x = r[g][f][i][t]
            append!(names, x.names)
            append!(values_, x.data)
            noise !== nothing && noise[4:5] == (i, t) &&
                append!(skip_, [endswith(n, noise[1]) && m == noise[3] for n in x.names for m in x.modules])
        end
        ps = r.permutationDetails.permutedStatistics[i][t]
        refv, reg, refreg = vec(R["$key/v"]), ps.regStats, R["$key/reg"]
        if any(skip_)
            @test 0 < count(skip_) <= 4
            row = findfirst(==(noise[3]), r.quality.observed[i][t].modules)
            reg, refreg = copy(reg), reshape(copy(vec(refreg)), size(reg))
            reg[row, noise[2], :] .= refreg[row, noise[2], :] .= 0
            values_[skip_] .= 0
            refv = ifelse.(skip_, 0.0, refv)
        end
        @test names == vec(R["$key/names"])
        @test r.quality.observed[i][t].modules == vec(R["$key/rows"])
        if haskey(R, "$key/fix")
            same("$key reg", reg, refreg; rtol=stat, atol=stat)
            same("$key fix", ps.fixStats, R["$key/fix"])
        else
            @test r.permutationDetails.interpolationUsed[t, i]
            @test ps.moduleSizes == vec(R["$key/size"])
            same("$key reg", ps.regStats[:, :, 1], R["$key/reg"]; rtol=stat, atol=stat)
        end
        # If all permutations agree, their spread is 0 or rounding noise, and Z infinite or huge.
        huge(x) = abs(x) > 1e13 ? copysign(Inf, x) : x
        same(key, huge.(values_), huge.(refv); rtol=rtol, atol=rtol)
        @test haskey(R, "$key/counts") == (r.accuracy.observedCounts[i][t] !== nothing)
        haskey(R, "$key/counts") || continue
        @test r.accuracy.observedCounts[i][t] == R["$key/counts"]
        same("$key fisher", r.accuracy.observedFisherPvalues[i][t], R["$key/fisher"])
    end
    @test found > 0
    r
end

@testset "module preservation" begin
    @testset "options" begin
        basic = check("basic", mp(D, COLS))
        check("words", mp(D, words(COLS); referenceNetworks=1:2))
        check("tests", mp(D, COLS; referenceNetworks=[3, 1], testNetworks=[1:2, 3]))
        check("onlyref", mp(D, only_("A")))
        check("q", mp(D, COLS; calculateQvalue=true); rtol=1e-5)
        check("keep", mp(D, only_("A"); discardInvalidOutput=false))
        cn = Dict{String,Any}(k => Vector{Union{Missing,Int}}(v) for (k, v) in COLS)
        cn["A"][[1, 8, 20]] .= missing
        cn["B"][4] = missing
        check("na", mp(D, cn))
        check("spare", mp(D, COLS; greyName=3, goldName=0.5))
        check("spare2", mp(D, COLS; greyName="4"))
        check("three", mp(D, COLS; ccTupletSize=3))
        check("seed", mp(D, COLS; randomSeed=7, parallelCalculation=true, referenceNetworks=1:2))
        # A module of two genes: their eigengene has no definite sign if they are anticorrelated and
        # correlates equally with both, and both have the same connectivity: such values are rounding noise in R.
        two = copy(COLS["A"])
        two[findall(==(11), two)[3:end]] .= 0
        r = mp(D, Dict("A" => two); networkType="signed", nPermutations=3).permutationDetails.permutedStatistics[1][2]
        ref = copy(reshape(R["two 1 2/reg"], size(r.regStats)))
        at = findfirst(==("11"), r.modules)
        for A in (r.regStats, ref)
            A[:, [3, 10], :] .= 0
            A[at, [9, 15, 16, 18, 19, 20], :] .= 0
        end
        same("two genes", r.regStats, ref)
        z = mp(D, COLS; nPermutations=0).observed[1][2]
        same("zero q", hcat(z.moduleSizes, z.data[:, 1:7]), R["zero/q"])
        same("zero i", z.data[:, 15:20], R["zero/i"])
        same("zero a", z.accuracy.data, R["zero/a"])

        # Results do not depend on the number of threads or of BLAS threads, nor on how labels are given.
        for r in (mp(D, COLS; nThreads=1), mp(D, [COLS[s] for s in SETS]), mp(D, (A=COLS["A"], B=COLS["B"], C=COLS["C"])))
            @test isequal(r.permutationDetails.permutedStatistics[1][2].regStats, basic.permutationDetails.permutedStatistics[1][2].regStats) ||
                  isapprox(r.preservation.Z[1][2].data, basic.preservation.Z[1][2].data; rtol=1e-10)
        end
    end

    @testset "adjacencies" begin
        adj = (dataIsExpr=false,)
        check("adj", mp(AD, COLS; adj...))
        check("adjall", mp(AD, COLS; adj..., calculateCor_kIMall=true, calculateClusterCoeff=true, restrictSummaryForGeneralNetworks=false, includekMEallInSummary=true))
        check("adjmax", mp(AD, words(COLS); adj..., maxModuleSize=9, maxGoldModuleSize=12, calculateCor_kIMall=true))
        check("adjbicor", mp(AD, COLS; adj..., corFnc="bicor", calculateClusterCoeff=true))
        AN = MultiData([DataSet(copy(s.data), s.attrs) for s in AD], SETS)
        for (i, j) in ((3, 9), (9, 40), (40, 3))
            AN[2].data[i, j] = AN[2].data[j, i] = NaN
        end
        check("adjna", mp(AN, only_("A"); adj..., calculateCor_kIMall=true))
    end

    @testset "input that checkData refuses" begin
        F = MultiData([DataSet(copy(s.data), s.attrs) for s in D], SETS)
        F[1].data[4:20, 9] .= NaN
        F[1].data[:, 15] .= 2
        F[2].data[1:23, 11] .= NaN
        # In two permutations the module's ratios are all equal; for such a column R's bicor is 0 or NA by rounding.
        for nt in ("unsigned", "signed hybrid"), f in ("cor", "bicor")
            check("few $nt $f", mp(F, COLS; checkData=false, networkType=nt, corFnc=f); noise=(nt, f) == ("signed hybrid", "bicor") ? ("bicor.MAR", 20, "4", 1, 3) : nothing)
        end
        B = MultiData([DataSet(copy(s.data), s.attrs) for s in AD], SETS)
        for (s, c) in ((1, COLS["A"]), (2, COLS["B"]))
            B[s].data .*= c .== c'
        end
        check("blocks", mp(B, only_("A"); dataIsExpr=false))
        A = [-1.0 0.5 0.2; 0.5 -1.0 0.1; 0.2 0.1 0.3]       # the largest singular value is a negative eigenvalue
        S = WGCNA.svd(A)
        @test WGCNA._leading_svd(A)[1] ≈ S.S[1] / sum(S.S)
        @test abs(sum(WGCNA._leading_svd(A)[2] .* S.U[:, 1])) ≈ 1
    end

    @testset "random settings" begin
        for (g, s) in enumerate(eachrow(I["grid"]))
            net, fnc, miss, wt, maxm, gold, quick, cc, kall, seed, ref, grey = s
            check("g$g", mp(miss == 2 ? N : D, COLS; multiWeights=wt == 2 ? W : nothing, networkType=("unsigned", "signed", "signed hybrid")[Int(net)],
                corFnc=("cor", "bicor")[Int(fnc)], maxModuleSize=Int(maxm), maxGoldModuleSize=Int(gold), quickCor=quick, calculateClusterCoeff=cc == 2,
                includekMEallInSummary=kall == 2, randomSeed=Int(seed), referenceNetworks=Int(ref), greyName=grey == 2 ? 2 : nothing, nPermutations=3))
        end
    end

    @testset "interpolation" begin
        function simdata(seed, n, p, k, noise, strength)        # simdata of the R script
            r = RRNG(seed)
            m = [(i - 1) % (k + 1) for i in 1:p]
            E = reshape(r_rnorm(r, n * (k + 1)), n, k + 1)
            e = reshape(r_rnorm(r, n * p), n, p)
            [round(E[i, m[j] + 1] * (m[j] > 0 ? strength + m[j] / (2k) : 0) * (j % 3 == 0 ? -1 : 1) + noise * e[i, j]; digits=3) for i in 1:n, j in 1:p]
        end
        ids = ["g$i" for i in 1:1300]
        big = MultiData([DataSet(simdata(11, 12, 1300, 8, 1, 0.8); colnames=ids), DataSet(simdata(12, 14, 1300, 8, 1, 0.5); colnames=ids)], ["A", "B"])
        @test vec(sum(big[1].data; dims=1))[1:50] ≈ vec(I["big"])
        bm = Int.(vec(I["bm"]))
        for nt in ("unsigned", "signed", "signed hybrid")
            r = check("interp $nt", mp(big, [bm, bm]; useInterpolation=true, networkType=nt, maxModuleSize=150, nPermutations=5))
            nt == "unsigned" || continue
            # Plots of the fit, which R never reaches: two for each statistic, of its values by module size and of the fit.
            p = interpolationPlots(r; setNames=["A", "B"])
            Q = r.permutationDetails.permutedStatistics[1][2]
            rows = findall(m -> something(tryparse(Int, m), 0) > 0, Q.modules)
            dots(page, shift) = [q for q in page if q.kind == :point && (q.x[1] > p.width / 2) == shift]
            spread(v) = (v .- minimum(v)) ./ (maximum(v) - minimum(v))
            @test length(p.pages) > 10 && all(g -> length(dots(g, false)) == length(dots(g, true)) == length(rows), p.pages)
            @test spread([q.x[1] for q in dots(p.pages[1], false)]) ≈ spread(log.(Q.moduleSizes[rows]))
            @test spread([q.y[1] for q in dots(p.pages[1], false)]) ≈ spread([(WGCNA._LOG_MEAN[1] ? log : identity)(sum(Q.regStats[k, 1, :]) / 5) for k in rows])
            curve = only(q for q in p.pages[1] if q.kind == :lines && q.col == "#FF0000")
            @test spread(curve.y) ≈ spread([q.y[1] for q in dots(p.pages[1], true)][sortperm(Q.moduleSizes[rows])])
            @test any(q -> q.kind == :text && occursin("A vs B", q.label), p.pages[1])
        end
        tiny = copy(bm)
        tiny[findall(==(7), tiny)[3:end]] .= 1
        check("interptiny", mp(big, [tiny, nothing]; useInterpolation=true, maxModuleSize=150, nPermutations=3))
        r = check("five", mp(big, [bm .% 5, nothing]; useInterpolation=true, maxModuleSize=150, nPermutations=2))
        @test !any(r.permutationDetails.interpolationUsed)
        @test_throws ArgumentError interpolationPlots(r)
        bigAdj = MultiData([DataSet(adjacency(big[s].data; power=2); colnames=ids) for s in 1:2])
        check("interpadj", mp(bigAdj, [bm, bm]; useInterpolation=true, dataIsExpr=false, maxModuleSize=150, nPermutations=4, calculateClusterCoeff=true))
        for g in 1:120
            v = Int.(vec(C["sizes"]["$g in"]))
            @test something(WGCNA._interpolation_sizes(v[3:end], v[1], v[2]), [-1]) == vec(C["sizes"]["$g out"])
        end
        r = mp(big, [bm, nothing]; useInterpolation=true, maxModuleSize=90, nPermutations=3)
        @test !any(r.permutationDetails.interpolationUsed)      # too few genes for artificial modules
        same("interpcolor", r.quality.Z[1][2].data, R["interpcolor 1 2/v"][length(r.quality.observed[1][2].data) .+ (1:length(r.quality.Z[1][2].data))]; rtol=1e-6, atol=1e-6)
        check("nointerp", mp(D, COLS; useInterpolation=true))
        a = mp(big, [labels2colors(bm), nothing]; useInterpolation=true, maxModuleSize=150, nPermutations=2)
        @test any(a.permutationDetails.interpolationUsed)       # an error in R
    end

    @testset "where R fails or misaligns" begin
        # Weights stay with their genes when genes without a label are dropped.
        gone = [1, 8, 20]
        c1 = Vector{Union{Missing,Int}}(COLS["A"])
        c1[gone] .= missing
        keep = setdiff(1:96, gone)
        cut(m) = MultiData([DataSet(m[1].data[:, keep]; colnames=D[1].attrs[:colnames][keep]), m[2]], ["A", "B"])
        a = mp(D[1:2], [c1, nothing]; multiWeights=W[1:2])
        b = mp(cut(D), [COLS["A"][keep], nothing]; multiWeights=cut(W))
        @test isapprox(a.preservation.Z[1][2].data, b.preservation.Z[1][2].data; nans=true)
        # Pairs that cannot be evaluated are skipped, the others are not.
        other = MultiData([D[1], DataSet(D[2].data; colnames=["h$i" for i in 1:88]), D[3]], SETS)
        r = mp(other, COLS)
        @test r.quality.Z[1][2] === nothing && r.quality.Z[1][3] !== nothing
        r = mp(D, Dict("A" => ones(Int, 96), "C" => COLS["C"]); referenceNetworks=[1, 3])
        @test all(isnothing, r.quality.Z[1]) && r.quality.Z[2][1] !== nothing
        @test_throws ArgumentError mp(D, Dict("A" => replace(words(COLS)["A"], "blue" => "gold")))
        @test_throws ArgumentError mp(D, COLS; corFnc="bicor", multiWeights=W)
        @test_throws ArgumentError mp(D, COLS; networkType="sign")
        @test_throws ArgumentError mp(D, only_("A"); referenceNetworks=2)
        @test_throws ArgumentError mp(D, Dict("Z" => COLS["A"]))
        bad = MultiData([DataSet(hcat(D[1].data[:, 1:95], ones(20)); colnames=D[1].attrs[:colnames]), D[2]], ["A", "B"])
        @test_throws ArgumentError mp(bad, only_("A"))
        # Sets without column names, a function for corFnc, and saved permutations.
        plain = MultiData([D[1].data[:, 1:80], D[3].data])
        @test mp(plain, [COLS["A"][1:80], nothing]).quality.Z[1][2] !== nothing
        f(x; kw...) = cor(x; use="pairwise.complete.obs", kw...)
        f(x, y; kw...) = cor(x, y; use="pairwise.complete.obs", kw...)
        @test isapprox(mp(N, COLS; corFnc=f, quickCor=0.1).quality.Z[1][2].data, mp(N, COLS; quickCor=0.1).quality.Z[1][2].data; rtol=1e-7, nans=true)
        mktempdir() do dir
            file = joinpath(dir, "perm.jls")
            a = mp(D, COLS; savePermutedStatistics=true, permutedStatisticsFile=file)
            b = mp(D, COLS; loadPermutedStatistics=true, permutedStatisticsFile=file, randomSeed=99, maxGoldModuleSize=1000)
            @test isequal(a.permutationDetails.permutedStatistics[1][2].regStats, b.permutationDetails.permutedStatistics[1][2].regStats)
            @test mp(D[1:2], COLS isa Dict ? [COLS["A"], nothing] : nothing; loadPermutedStatistics=true, permutedStatisticsFile=file).quality.Z[1][2] !== nothing
        end
    end

    @testset "numeric kernels" begin
        rng = Xoshiro(1)
        for k in (2, 61, 90, 200), rank_ in (3, 400)
            Z = randn(rng, rank_, k)
            G = Z' * Z
            v = WGCNA._top_eigenvector!(copy(G))
            l = maximum(WGCNA.LinearAlgebra.eigvals(WGCNA.Symmetric(G)))
            @test norm2(G * v - l * v) < 1e-12 * l
        end
        t = WGCNA._q_from_p(WGCNA._ptable(string.(1:60), ["moduleSize", "log.psummary.qual", "log.p.a", "log.p.b", "log.p.c"], C["q"]["in"]), [2 => 3:5])
        @test t.names == vec(C["q"]["names"])
        same("q", t.data, C["q"]["v"]; rtol=1e-6, atol=1e-300)
        @test WGCNA._make_unique(["a", "a", "a.1", "b", "a"]) == ["a", "a.2", "a.1", "b", "a.3"]
    end
end
