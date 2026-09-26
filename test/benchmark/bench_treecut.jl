#!/usr/bin/env julia
# Benchmark WGCNA.jl cutreeDynamicTree / cutreeDynamic against the napkin-math
# estimates and the R oracle in test/benchmark/bench_treecut.R. The sweep is over
# object counts, because the interesting claim is about how each method scales:
# the tree method is linear in the dendrogram, the hybrid method is quadratic
# because it materialises every branch and scores every merge.
#
# Run: julia --project=WGCNA.jl WGCNA.jl/test/benchmark/bench_treecut.jl [np ...]

using DelimitedFiles
using Printf
using Random
using WGCNA

sizes = length(ARGS) >= 1 ? parse.(Int, ARGS) : [200, 400, 800, 1600]
nv = 200

# An order-independent but label-sensitive checksum, matching bench_treecut.R.
lblsum(l) = sum(sort(l) .* (1:length(l)))
nmod(l) = length(setdiff(Set(l), 0))

# Pick a cut height from the tree itself, K branches down from the root. Doing
# it this way rather than as a fraction of max(height) matters: on random data
# the height range is narrow, so a fixed fraction lands below the whole dendrogram
# and every size would report no modules and do no work at all. Deriving the cut
# from the merge heights holds the branch count roughly constant, so the sweep
# measures scaling rather than changing workloads.
function pickcut(hc, K)
    h = sort(unique(hc.height))
    h[max(1, length(h) - K + 1)]
end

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

@printf("Julia WGCNA.jl cutreeDynamicTree / hybrid  nv=%d\n", nv)
@printf("%6s %12s %12s %10s %10s %8s %8s %18s %18s\n",
        "np", "hclust(s)", "dist(s)", "tree(s)", "hybrid(s)",
        "tree#", "hyb#", "tree sum", "hybrid sum")

# Warm up both cutreeDynamic paths on a throwaway tree. Without this the first
# sweep row absorbs JIT compilation, which at these sizes is orders of magnitude
# larger than the work being measured and makes the scaling look nonsense.
let D0 = dist(Matrix(randn(MersenneTwister(1), Float64, 8, 20))),
    hc0 = hclust(D0; method = "average"),
    c0 = pickcut(hc0, 4)
    cutreeDynamic(hc0; cutHeight = c0, minClusterSize = 2, method = "tree",
                  deepSplit = true)
    cutreeDynamic(hc0; cutHeight = c0, minClusterSize = 2, method = "hybrid",
                  distM = D0, deepSplit = true)
end

for np in sizes
    datafile = joinpath(@__DIR__, "data", "bench_treecut_$(np).csv")
    X = isfile(datafile) ? readmat(datafile) :
        Matrix(randn(MersenneTwister(42), Float64, np, nv))
    # dist treats COLUMNS as the objects, so transposing the np x nv data gives
    # the same object ordering the patched R dist sees in the rows.
    XO = Matrix(X')

    t_dist = @elapsed D = dist(XO)
    t_hc = @elapsed hc = hclust(D; method = "average")
    cut = pickcut(hc, 20)
    # deepSplit true exercises the refinement pass, the expensive part of the
    # tree method.
    t_tree = @elapsed lt = cutreeDynamic(hc; cutHeight = cut, minClusterSize = 5,
                                         method = "tree", deepSplit = true)
    t_hyb = @elapsed lh = cutreeDynamic(hc; cutHeight = cut, minClusterSize = 5,
                                        method = "hybrid", distM = D, deepSplit = true)
    @printf("%6d %12.3f %12.3f %10.3f %10.3f %8d %8d %18.0f %18.0f\n",
            np, t_hc, t_dist, t_tree, t_hyb, nmod(lt), nmod(lh),
            lblsum(lt), lblsum(lh))
end
