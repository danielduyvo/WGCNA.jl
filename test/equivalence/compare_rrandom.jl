using WGCNA, Test
isdefined(@__MODULE__, :EquivHarness) || include(joinpath(@__DIR__, "harness.jl"))
using .EquivHarness: loadcases, matches

@testset "R random stream" begin
    cases = loadcases("rrandom")
    big = pop!(cases, "big")
    for (n, k) in ((10_000_001, "10000001"), (30_000_000, "3e+07"))
        r = RRNG(5)
        @test r_sample(r, n, 3000) == vec(big["a$k"])
        @test r_runif(r, 2) == vec(big["b$k"])
    end
    for (k, c) in cases
        r = RRNG(Int(c["seed"][1]))
        @testset "$k" begin
            @test r_runif(r, 700) == vec(c["runif"])
            @test r_sample(r, 97) == vec(c["perm"])
            @test r_sample(r, 1000, 1) == vec(c["one"])
            @test r_sample(r, 100000, 50) == vec(c["part"])
            @test r_sample(r, 64, 200; replace=true) == vec(c["boot"])
            @test r_sample(r, 1, 1) == vec(c["unit"])
            @test r_runif(r, 3) == vec(c["after"])
        end
    end
end
