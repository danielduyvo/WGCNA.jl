#!/usr/bin/env julia
# Benchmark WGCNA.jl dist / hclust / cutree against the napkin-math estimates
# and the R oracle. Uses the same generator as test/benchmark/bench_tree.R so
# the two numbers are directly comparable.
# Run: julia --project=WGCNA.jl WGCNA.jl/test/benchmark/bench_tree.jl [np] [nv]

using DelimitedFiles
using Printf
using Random
using WGCNA

np = length(ARGS) >= 1 ? parse(Int, ARGS[1]) : 2000
nv = length(ARGS) >= 2 ? parse(Int, ARGS[2]) : 200

# Prefer the exact matrix written by the R benchmark so timings and checksums
# are directly comparable; otherwise fall back to a locally generated one.
datafile = joinpath(@__DIR__, "data", "bench_tree_$(np)_$(nv).csv")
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
X = isfile(datafile) ? readmat(datafile) :
    Matrix(randn(MersenneTwister(42), Float64, np, nv))
@printf("Julia WGCNA.jl dist / hclust / cutree  np=%d nv=%d  (data: %s)\n", np, nv,
        isfile(datafile) ? basename(datafile) : "generated")

# dist treats COLUMNS as the objects, so transposing the np x nv data gives the
# same object ordering the patched R dist sees in the rows.
XO = Matrix(X')

# warm up
dist(XO)

for m in ["euclidean", "manhattan", "maximum", "canberra"]
    t = @elapsed D = dist(XO; metric = m)
    @printf("  dist %-10s: %8.3f s\n", m, t)
end
B = XO .>= 0
t_bin = @elapsed Db = dist(B; metric = "binary")
@printf("  dist %-10s: %8.3f s\n", "binary", t_bin)

D = dist(XO)
iu = [i < j for i in 1:np, j in 1:np]
@printf("  dist sum(checksum)     : %.10e\n", sum(D[iu]))
@printf("  binary sum(checksum)   : %.10e\n", sum(Db[iu]))

# Warm up each method so the first entry does not absorb compilation. The
# fastcluster-ported methods specialise per method (and on the matrix type, so
# the warm-up uses a plain Matrix like `D`, not a view).
for m in ["single", "complete", "average", "mcquitty",
          "ward.D", "centroid", "median", "ward.D2"]
    hclust(D[1:min(20, np), 1:min(20, np)]; method = m)
end

for m in ["single", "complete", "average", "mcquitty",
          "ward.D", "centroid", "median", "ward.D2"]
    t = @elapsed hc = hclust(D; method = m)
    t_cut = @elapsed cutree(hc; k = 10)
    @printf("  hclust %-9s: %8.3f s   cutree k=10: %7.4f s   sum(h)=%.10e\n",
            m, t, t_cut, sum(hc.height))
end
