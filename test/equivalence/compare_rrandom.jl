using WGCNA, Test
isdefined(@__MODULE__, :EquivHarness) || include(joinpath(@__DIR__, "harness.jl"))
using .EquivHarness: loadcases, matches

@testset "R random stream" begin
    for (k, c) in loadcases("rrandom")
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
