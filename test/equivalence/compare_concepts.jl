using WGCNA, Test, Logging, Random, LinearAlgebra
isdefined(@__MODULE__, :EquivHarness) || include(joinpath(@__DIR__, "harness.jl"))
using .EquivHarness: loadcases, matches

const C = loadcases("concepts")
const I = C["in"]
quietly(f) = with_logger(f, NullLogger())
function same(case, k, got; kw...)
    ok = matches(got, C[case][k]; kw...)
    ok || println("    in $case $k")
    @test ok
end

@testset "network concepts and regression" begin
    # Conformities come from an iteration that stops at 1e-10.
    tol = (rtol=1e-7, atol=1e-8)
    @testset "conformity" begin
        rn(f) = replace(string(f), "A_CF" => "A.CF", "Cl_level" => "Cl.level")
        function cd(k, r)
            fields = [f for f in keys(r) if f != :listConformity]
            @test Set(rn.(fields)) == Set(split(f, " ")[end] for f in keys(C["cd"]) if startswith(f, k * " ") && count(' ', f) == count(' ', k) + 1)
            foreach(f -> same("cd", "$k $(rn(f))", r[f]; tol...), fields)
        end
        cls = Dict(k => vec(I["cl$k"]) for k in ("three", "mixed", "one", "singles", "num"))
        lab(k) = k in ("three", "singles", "num") ? parse.(Int, cls[k]) : cls[k]
        # R orders numbers by value too, so classes 1:30 are compared by name.
        for m in ("A", "big", "blocks", "hole", "zero")
            M = I[m]
            cd(m, conformityDecomposition(M))
            m == "big" || for k in keys(cls)
                r = conformityDecomposition(M, lab(k))
                cd("$m $k", r)
                @test reduce(vcat, r.listConformity)[invperm(sortperm(lab(k)))] == r.Conformity
            end
            dots(f) = f == :Conformity ? "Conformity" : string(f)
            r = conformityBasedNetworkConcepts(M)
            same("cn", "$m Factorizability", r.Factorizability; tol...)
            for (g, suffix) in ((:fundamentalNCs, ""), (:conformityBasedNCs, ".CF"), (:approximateConformityBasedNCs, ".CF.App")), f in keys(r[g])
                same("cn", "$m $g $f$(f == :Conformity ? "" : suffix)", r[g][f]; tol...)
            end
            @test sum(length(r[g]) for g in keys(r)[2:4]) + 1 == count(startswith("$m "), keys(C["cn"]))
            f = fundamentalNetworkConcepts(M)
            foreach(k -> same("fn", "$m $k", f[k]), keys(f))
            @test length(f) == count(startswith("$m "), keys(C["fn"]))
        end
        A = I["A"]
        for g in ("GS", "GSn")
            r, f = conformityBasedNetworkConcepts(A, vec(I[g])).fundamentalNCs, fundamentalNetworkConcepts(A, vec(I[g]))
            for k in (:NetworkSignificance, :HubNodeSignificance)
                same("cn", "$g FundamentalNC $k", r[k])
                same("fn", "$g $k", f[k])
            end
        end
        exact = conformityDecomposition(A).Conformity
        c = exact ./ 2
        @test conformityDecomposition(c * c').Conformity ≈ c rtol = 1e-6                          # an exact product is recovered
        @test_throws ArgumentError conformityDecomposition(A, 1:4)
        @test_throws ArgumentError conformityDecomposition(A, vcat(missing, 2:30))
        @test_throws ArgumentError conformityDecomposition(A[1:2, 1:2])
        @test_throws ArgumentError conformityDecomposition(-A)
        @test_throws ArgumentError conformityDecomposition(triu(A))
        @test_throws ArgumentError fundamentalNetworkConcepts(replace(A, A[3, 4] => NaN))
        @test_throws ArgumentError fundamentalNetworkConcepts(A, 1:4)
    end

    @testset "concepts from expression" begin
        for nt in ("unsigned", "signed", "signed hybrid"), pw in (1, 4), d in ("X", "Xn")
            r = networkConcepts(I[d]; power=pw, networkType=nt, trait=pw == 4 ? vec(I["trn"]) : nothing)
            k = "$nt $pw $d"
            for f in keys(r)
                f in (:SummaryRows, :SummaryColumns, :VarExplained) && continue
                same("nc", "$k $f", r[f]; tol...)
            end
            @test length(r) - 2 == count(startswith("$k "), keys(C["nc"]))
            # R returns the average expression here.
            @test r.VarExplained ≈ moduleEigengenes(I[d], ones(Int, 30)).varExplained[1]
        end
        @test_throws ArgumentError networkConcepts(I["X"]; networkType="other")
    end

    @testset "polynomial and spline regression" begin
        P(k, X; kw...) = same("poly", k, adjacency_polyReg(X; kw...); rtol=1e-8, atol=1e-10)
        S(k, X; kw...) = same("spline", k, adjacency_splineReg(X; kw...); rtol=1e-8, atol=1e-10)
        for d in ("R", "Rn", "R1", "R2"), s in ("none", "mean", "min", "max")
            d == "Rn" || P("$d $s", I[d]; symmetrizationMethod=s)
            S("$d $s", d == "Rn" ? I[d][:, setdiff(1:9, 5:6)] : I[d]; symmetrizationMethod=s)
        end
        R = I["R"]
        P("Rn", I["Rn"][:, setdiff(1:9, 5)])
        foreach(d -> P("degree $d", R; degree=d, symmetrizationMethod="none"), (1, 2, 5))
        foreach(d -> S("df $d", R; df=d, symmetrizationMethod="none"), 1:7)
        S("intercept", R; df=4, intercept=true, symmetrizationMethod="none")
        S("knots", R; knots=[0.2, -0.3], symmetrizationMethod="none")
        S("boundary", R; df=3, Boundary_knots=[-0.5, 0.6], symmetrizationMethod="none")
        for d in 2:6
            S("tie $d", I["tie"][:, [1, 2, 4]]; df=d, symmetrizationMethod="none")
        end
        # Where R fails: few distinct values allow the group means at most.
        x, y = repeat([1.0, 2.0, 5.0], 10), R[1:30, 1]
        means = [sum(y[x .== v]) / 10 for v in x]
        fit = adjacency_polyReg(hcat(y, x); symmetrizationMethod="none")[1, 2]
        @test fit ≈ sum(abs2, means .- sum(y) / 30) / sum(abs2, y .- sum(y) / 30)
        tied = hcat(y, vcat(fill(0.0, 28), 1:2))                                                  # all knots on the boundary
        @test adjacency_splineReg(tied; symmetrizationMethod="none")[1, 2] ≈ cor(tied)[1, 2]^2
        for n in 10:30
            A = adjacency_polyReg(hcat(R[1:n, 1:2], fill(0.1, n)); symmetrizationMethod="none")
            @test isnan(A[1, 3]) && isnan(A[3, 1]) && A[3, 3] == 1
        end
        few = hcat(y, vcat(fill(NaN, 27), 1:3))
        @test isnan(adjacency_polyReg(few)[1, 2]) && adjacency_polyReg(few; degree=2)[1, 2] ≈ 1
        @test_throws ArgumentError adjacency_polyReg(R; symmetrizationMethod="median")
        @test_throws ArgumentError adjacency_splineReg(R; symmetrizationMethod="median")
        @test_throws ArgumentError adjacency_polyReg(R; degree=0)
    end

    @testset "admixture" begin
        b(x) = x ? "TRUE" : "FALSE"
        for a in ("Pr", "Pbad", "Pna"), e in ("E", "En"), s1 in (true, false), s2 in (true, false), z in (a == "Pna" ? (false, true) : (false,))
            # With a missing proportion in the last cell type R's centring would fail; here it is in another.
            r = quietly(() -> populationMeansInAdmixture(I[a], I[e]; scaleProportionsTo1=s1, scaleProportionsInCelltype=s2, setMissingProportionsToZero=z))
            same("pop", "$a $e $(b(s1)) $(b(s2)) $(b(z))", r)
        end
        same("pop", "one", quietly(() -> populationMeansInAdmixture(I["Pr"][:, 1], I["E"]; scaleProportionsTo1=false)))
        same("pop", "gene", quietly(() -> populationMeansInAdmixture(I["Pr"], I["E"][:, 1]; scaleProportionsTo1=false)))
        last_ = copy(I["Pr"])
        last_[3, 4] = NaN
        @test all(isfinite, quietly(() -> populationMeansInAdmixture(last_, I["E"])))                # an error in R
        @test_throws ArgumentError populationMeansInAdmixture(-I["Pr"], I["E"])
        @test_throws ArgumentError populationMeansInAdmixture(I["Pr"][1:3, :], I["E"])

        genes = ["g$i" for i in 1:40]
        ids = Union{Missing,String}[v == "missing" ? missing : v for v in vec(I["Mkid"])]
        for e in ("E", "En"), pr in (true, false)
            r = quietly(() -> proportionsInAdmixture(I["Mk"], I[e]; markerNames=ids, geneNames=genes, calculateConditionNumber=true, coefToProportion=pr))
            k = "$e $(b(pr))"
            same("prop", "$k p", r.PredictedProportions)
            same("prop", "$k c", r.datCoef)
            same("prop", "$k k", r.conditionNumber)
            same("prop", "$k m", r.markersUsed)
        end
        alias = quietly(() -> proportionsInAdmixture(I["Mk"][:, [1, 2, 1]], I["E"]; markerNames=ids, geneNames=genes))      # a cell type given twice
        same("prop", "alias", alias.PredictedProportions)
        one = proportionsInAdmixture(I["Mk"][[1, 4, 5], 1], I["E"][:, [3, 1, 20]])                   # an error in R
        same("prop", "single", one.datCoef)
        @test size(one.PredictedProportions) == (24, 1) && isnan(one.conditionNumber)
        hla = quietly(() -> proportionsInAdmixture(I["Mk"][[1, 4, 5, 4], :], I["E"][:, [3, 1, 20]]; markerNames=["HLA-A", "b", "c", "b"], geneNames=["HLA-A", "b", "c"]))
        @test hla.markersUsed == ["HLA-A", "b", "c"]
        for i in 1:12
            K = I["K$i"]
            t = Matrix(qr(size(K, 1) < size(K, 2) ? Matrix(K') : K).R)
            same("prop", "kappa$i", WGCNA._triangular_condition(t); rtol=1e-7)
        end
        @test_throws ArgumentError proportionsInAdmixture(I["Mk"], I["E"])
        @test_throws ArgumentError proportionsInAdmixture(I["Mk"], I["E"]; geneNames=genes)
        @test_throws ArgumentError quietly(() -> proportionsInAdmixture(I["Mk"], I["E"]; markerNames=fill("q", 11), geneNames=genes))
    end
end
