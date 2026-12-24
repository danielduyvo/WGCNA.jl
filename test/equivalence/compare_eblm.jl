using WGCNA, Test
isdefined(@__MODULE__, :EquivHarness) || include(joinpath(@__DIR__, "harness.jl"))
using .EquivHarness: loadcases, matches

using Logging
@testset "empiricalBayesLM and bicov weights" begin
    C = loadcases("eblm")
    I = C["input"]
    D, DN, DC, W, WS, R1, z, BZ = (I[k] for k in ("D", "DN", "DC", "W", "WS", "R1", "z", "BZ"))
    cases = ["basic" => (D, R1, (;)), "one" => (D, vec(I["batch"]), (;)),
             "retained" => (D, R1, (retainedCovariates=z,)), "bicov" => (D, R1, (automaticWeights="bicov",)),
             "bicovout" => (D, R1, (automaticWeights="bicov", aw_maxPOutliers=0.02)),
             "weights" => (D, R1, (weights=W,)), "empirical" => (D, R1, (weights=WS, weightType="empirical")),
             "robust" => (D, R1, (robustPriors=true,)),
             "fitto" => (D, R1, (retainedCovariates=z, fitToSamples=1:18)),
             "means" => (D, R1, (scaleMeanToSamples=1:10, scaleMeanOfSamples=5:20)),
             "missing" => (DN, R1, (retainedCovariates=z,)),
             "missingbicov" => (DN, R1, (automaticWeights="bicov",)), "constant" => (DC, R1, (;)),
             "olsonly" => (D, R1, (getEBadjustedData=false,))]
    bw = ["plain" => (D, (;)), "mpo" => (D, (maxPOutliers=0.05,)),
          "mpolow" => (D, (maxPOutliers=0.02, outlierReferenceWeight=0.1)),
          "missing" => (DN, (defaultWeight=0.5,)), "zeromad" => (BZ, (;)),
          "nofallback" => (BZ, (pearsonFallback=false,))]
    @test Set(vcat(first.(cases), "bw." .* first.(bw), "input")) == Set(keys(C))
    with_logger(NullLogger()) do
        for (k, (d, rem, kw)) in cases
            r = empiricalBayesLM(d, rem; kw...)
            @testset "$k $f" for f in keys(C[k])
                @test matches(getproperty(r, Symbol(replace(f, "." => "_"))), C[k][f]; rtol=1e-8, atol=1e-10)
            end
        end
        @testset "bicovWeights $k" for (k, (x, kw)) in bw
            @test matches(bicovWeights(x; kw...), C["bw.$k"]["out"])
        end
        @test_throws ArgumentError empiricalBayesLM(D, R1; weights=WS)
    end
end
