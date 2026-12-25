# Times of the Phase 6 functions, on the data written by bench_screening.R to the folder given.
using WGCNA, DelimitedFiles, Printf, Logging
M = readdlm(joinpath(ARGS[1], "x.txt"))
tm, ev, X = M[:, 1], M[:, 2], M[:, 3:end]
A = abs.(cor(X)) .^ 2
A = (A + A') / 2
function tick(f, k)
    with_logger(NullLogger()) do
        f()
        t = minimum(@elapsed(f()) for _ in 1:3)
        @printf("%-46s %8.4f s\n", k, t)
    end
end
println(Threads.nthreads(), " threads")
tick(() -> standardScreeningNumericTrait(X, X[:, 1] + tm), "standardScreeningNumericTrait 1000")
tick(() -> standardScreeningCensoredTime(tm, ev, X[:, 1:300]; fastCalculation=false), "standardScreeningCensoredTime 300, slow")
tick(() -> networkScreening(tm, X[:, 1:20], X), "networkScreening 1000, 20 ME")
tick(() -> conformityDecomposition(A[1:300, 1:300]), "conformityDecomposition 300")
tick(() -> fundamentalNetworkConcepts(A), "fundamentalNetworkConcepts 1000")
tick(() -> adjacency_polyReg(X[:, 1:60]), "adjacency.polyReg 60")
tick(() -> adjacency_splineReg(X[:, 1:60]), "adjacency.splineReg 60")
tick(() -> adjacency_polyReg(X), "adjacency.polyReg 1000")
genes = unique(vcat((split(l, '\t')[2:end] for l in eachline(joinpath(pkgdir(WGCNA), "data", "genelists", "BrainLists.tsv")))...))
g = genes[round.(Int, range(1, length(genes); length=5000))]
tick(() -> userListEnrichment(g, repeat(labels2colors(1:20), 250); useBrainLists=true, nameOut=nothing), "userListEnrichment 5000 genes, brain")
