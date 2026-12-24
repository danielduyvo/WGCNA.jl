using WGCNA, Test, Logging
isdefined(@__MODULE__, :EquivHarness) || include(joinpath(@__DIR__, "harness.jl"))
using .EquivHarness: loadcases, matches

@testset "good genes and samples" begin
    C = loadcases("goodgenes")
    us, ug = vec(C["us"]["v"]) .== 1, vec(C["ug"]["v"]) .== 1
    sets = Dict("ab" => ["a", "b"], "abc" => ["a", "b", "c"], "bc" => ["b", "c"])
    flat(r::NamedTuple) = vcat(flat(r.goodGenes), flat(r.goodSamples), Float64(r.allOK))
    flat(r::AbstractVector{Bool}) = Float64.(r)
    flat(r::AbstractVector) = reduce(vcat, flat.(r))
    # R's error becomes an ArgumentError; anything else must agree entry by entry.
    function agrees(f, ref)
        got = try
            flat(with_logger(f, NullLogger()))
        catch e
            e isa ArgumentError || rethrow()
            "error"
        end
        eltype(ref) <: AbstractString || got == "error" ? got == "error" && ref == ["error"] : matches(got, ref)
    end
    q = (verbose=0,)
    for (k, c) in C, (f, ref) in c
        (k in ("us", "ug") || f in ("x", "w")) && continue
        p = split(f, "/")
        ok = if k == "clean"
            X = c["x"]
            agrees(() -> f == "gsg" ? goodSamplesGenes(X; q...) : goodSamplesGenesMS(MultiData(X, X[1:6, :]); q...), ref)
        elseif f == "tol"
            agrees(() -> goodGenes(c["x"]; tol=1, minNGenes=1, q...), ref)
        else
            on, mf, mn = p[2] == "1", parse(Float64, p[3]), parse(Int, p[4])
            opt = endswith(p[1], "u") ? (useSamples=us, useGenes=ug) : (;)
            if haskey(sets, k)
                M = MultiData([C[s]["x"] for s in sets[k]])
                W = on ? MultiData([C[s]["w"] for s in sets[k]]) : nothing
                haskey(opt, :useSamples) && (opt = (useSamples=fill(us, length(M)), useGenes=ug))
                kw = (multiWeights=W, minFraction=mf, minNGenes=mn, q...)
                agrees(ref) do
                    startswith(p[1], "ggu") || p[1] == "gg" ? goodGenesMS(M; opt..., kw...) :
                    p[1] == "gsg" ? goodSamplesGenesMS(M; minNSamples=1, kw...) :
                    goodSamplesMS(M; minNSamples=1, opt..., kw...)
                end
            else
                X, W = c["x"], on ? c["w"] : nothing
                kw = (weights=W, minFraction=mf, q...)
                agrees(ref) do
                    startswith(p[1], "ggu") || p[1] == "gg" ? goodGenes(X; minNSamples=mn, minNGenes=2, opt..., kw...) :
                    p[1] == "gsg" ? goodSamplesGenes(X; minNSamples=mn, minNGenes=2, kw...) :
                    goodSamples(X; minNSamples=2, minNGenes=mn, opt..., kw...)
                end
            end
        end
        ok || println("    in $k $f")
        @test ok
    end
    @test_throws ArgumentError goodGenes(ones(5, 5); useGenes=[true], verbose=0)
end
