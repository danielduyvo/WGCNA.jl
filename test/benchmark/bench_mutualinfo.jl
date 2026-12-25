# Times of mutualInfoAdjacency on the data written by bench_mutualinfo.R to the folder given.
using WGCNA, DelimitedFiles, Printf
X = readdlm(joinpath(ARGS[1], "mi.txt"))
mutualInfoAdjacency(X[:, 1:10])
for p in (200, 1000)
    @printf("mutualInfoAdjacency 100 x %-5d %8.4f s\n", p, minimum(@elapsed(mutualInfoAdjacency(X[:, 1:p])) for _ in 1:3))
end
