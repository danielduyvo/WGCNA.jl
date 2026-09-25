#!/usr/bin/env julia
# Benchmark WGCNA.jl adjacency / TOMsimilarity against the napkin-math estimates
# and the R oracle. Uses the same generator as test/benchmark/bench_network.R so
# the two numbers are directly comparable.
# Run: julia --project=. test/benchmark/bench_network.jl [n] [p]

using DelimitedFiles
using Printf
using Random
using WGCNA

n = length(ARGS) >= 1 ? parse(Int, ARGS[1]) : 200
p = length(ARGS) >= 2 ? parse(Int, ARGS[2]) : 2000

datafile = joinpath(@__DIR__, "data", "bench_$(n)_$(p).csv")
function readmat(path)
    raw, _ = readdlm(path, ',', Any, header = true)
    M = Matrix{Float64}(undef, size(raw, 1), size(raw, 2))
    cell(x) = x === missing ? NaN :
              x isa AbstractString ? (x == "NA" ? NaN : parse(Float64, x)) : Float64(x)
    for j in 1:size(raw, 2), i in 1:size(raw, 1)
        M[i, j] = cell(raw[i, j])
    end
    M
end
X = isfile(datafile) ? readmat(datafile) : begin
    rng = Random.MersenneTwister(42)
    Matrix(transpose(randn(rng, Float64, p, n)))
end
@printf("Julia WGCNA.jl adjacency / TOMsimilarity  n=%d p=%d  (data: %s)\n", n, p,
        isfile(datafile) ? basename(datafile) : "generated")

# warm up
A = adjacency(X; type = "unsigned", power = 6, use = "all.obs")
TOMsimilarity(A; TOMType = "unsigned", TOMDenom = "mean")
TOMsimilarity(A; TOMType = "signed", TOMDenom = "mean")

t_cor = @elapsed C = cor(X; use = "all.obs")
@printf("  cor                 : %8.3f s\n", t_cor)

t_adj = @elapsed A = adjacency(X; type = "unsigned", power = 6, use = "all.obs")
@printf("  adjacency (unsigned): %8.3f s\n", t_adj)

t_tom = @elapsed T = TOMsimilarity(A; TOMType = "unsigned", TOMDenom = "mean")
@printf("  TOM unsigned (mean) : %8.3f s\n", t_tom)

t_tom2 = @elapsed T2 = TOMsimilarity(A; TOMType = "signed", TOMDenom = "mean")
@printf("  TOM signed   (mean) : %8.3f s\n", t_tom2)

iu = [i < j for i in 1:p, j in 1:p]
@printf("  adj sum(checksum)   : %.10e\n", sum(A[iu]))
@printf("  TOMu sum(checksum)  : %.10e\n", sum(T[iu]))
@printf("  TOMs sum(checksum)  : %.10e\n", sum(T2[iu]))
