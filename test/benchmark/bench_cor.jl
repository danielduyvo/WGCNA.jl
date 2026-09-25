#!/usr/bin/env julia
# Benchmark WGCNA.jl cor / bicor against the napkin-math estimates and the R
# oracle. Uses the same generator as test/benchmark/bench_cor.R so the two
# numbers are directly comparable.
# Run: julia --project=WGCNA.jl WGCNA.jl/test/benchmark/bench_cor.jl [n] [p]

using DelimitedFiles
using Printf
using Random
using WGCNA

n = length(ARGS) >= 1 ? parse(Int, ARGS[1]) : 200
p = length(ARGS) >= 2 ? parse(Int, ARGS[2]) : 2000

# Prefer the exact matrix written by the R benchmark so timings and checksums
# are directly comparable; otherwise fall back to a locally generated one.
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
@printf("Julia WGCNA.jl cor / bicor  n=%d p=%d  (data: %s)\n", n, p,
        isfile(datafile) ? basename(datafile) : "generated")

# warm up
cor(X; use = "all.obs")

t_cor = @elapsed R = cor(X; use = "all.obs")
@printf("  cor    : %8.3f s\n", t_cor)

t_bicor = @elapsed B = bicor(X; use = "all.obs")
@printf("  bicor  : %8.3f s\n", t_bicor)

iu = [i < j for i in 1:p, j in 1:p]
@printf("  cor sum(checksum)    : %.10e\n", sum(R[iu]))
@printf("  bicor sum(checksum)  : %.10e\n", sum(B[iu]))
