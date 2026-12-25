using WGCNA, Test, Logging
isdefined(@__MODULE__, :EquivHarness) || include(joinpath(@__DIR__, "harness.jl"))
using .EquivHarness: loadcases, matches

const C = loadcases("mutualinfo")
const I = C["in"]
const METHODS = ("MM", "ML", "shrink", "SG")
huge(x) = abs(x) > 1e12 ? copysign(Inf, x) : x
const seen = Set{String}()
function same(k, r)
    for f in keys(r)
        push!(seen, "$k $f")
        # S / (2 - S) is infinite but for rounding if missing values bring S to 2.
        ok = matches(huge.(r[f]), huge.(C["mi"]["$k $f"]))
        ok || println("    in $k $f")
        @test ok
    end
end
mi(x, method="MM"; kw...) = mutualInfoAdjacency(x; entropyEstimationMethod=method, kw...)

@testset "mutual information" begin
    @testset "against R" begin
        for m in METHODS
            foreach(d -> same("$d $m", mi(I[d], m)), ("X", "small", "Xn"))
            same("Z $m", mi(I["Z"], m; discretizeColumns=false))
            foreach(k -> same("X $k $m", mi(I["X"], m; numberBins=k)), (2, 5.9, 30, 200))
        end
        foreach(k -> same("tie $k", mi(I["tie"], "ML"; numberBins=k)), 3:9)
        same("edge", mi(I["edge"], "ML"; numberBins=6))
        same("shift", mi(I["shift"]))
        same("other", @test_logs (:warn, r"MM will be used") mi(I["X"], "none"))
        @test seen == Set(keys(C["mi"]))
        for m in (4, 50, 1000)
            @test matches(AFcorMI(I["r"], m), C["af"]["$m"])
        end
        @test AFcorMI(0.5, 50) == AFcorMI([0.5], 50)[1]
    end
    @testset "where R fails or goes wrong" begin
        X = I["X"][:, 1:4]
        labels = ["bin $(round(Int, v))" for v in X]
        whole = round.(Int, X)
        @test isequal(mi(labels; discretizeColumns=false), mi(whole; discretizeColumns=false))
        gaps = Matrix{Union{Missing,Float64}}(replace(I["Xn"], NaN => missing))
        @test isequal(mi(gaps), mi(I["Xn"]))
        # Beyond 2^31 the bins are as for the same values nearer to 0.
        wide = Float64[(i * j) % 11 for i in 1:44, j in 1:3]
        @test mi(wide .* 2.0^20 .+ 2.0^40; numberBins=4) == mi(wide; numberBins=4) == mi(wide .* 2.0^20 .- 2.0^40; numberBins=4)
        # Repeating the samples until their squared number exceeds 32 bits brings shrinkage near to the plain estimate.
        many = repeat(whole, 1000)
        @test mi(many, "shrink"; discretizeColumns=false).MutualInformation ≈
              mi(many, "ML"; discretizeColumns=false).MutualInformation rtol = 1e-2
        @test_throws ArgumentError mi(X; discretizeColumns=false)
        @test_throws ArgumentError mi(labels)
        @test_throws ArgumentError mi(X[:, 1:1])
        @test_throws ArgumentError mi(X; numberBins=1.9)
        @test_throws ArgumentError mi(X[1:3, :])
        @test_throws ArgumentError mi(replace(X, X[1] => Inf))
    end
end
