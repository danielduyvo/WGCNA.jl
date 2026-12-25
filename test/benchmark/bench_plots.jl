# Times of the plotting functions, on the data written by bench_plots.R to the folder given. Drawings are computed, not rendered.
using WGCNA, DelimitedFiles, Printf, Random
X = readdlm(joinpath(ARGS[1], "x.txt"))
function tick(f, k)
    f()
    @printf("%-40s %8.4f s\n", k, minimum(@elapsed(f()) for _ in 1:3))
end
D = dist(X[:, 1:1000])
h, h1 = hclust(dist(X); method="average"), hclust(D; method="average")
C = [labels2colors(repeat(1:20, 250)) labels2colors(repeat(1:10, 500)) repeat(["red", "white"], 2500)]
N = randn(MersenneTwister(1), 10000, 100)
tick(() -> numbers2colors(N), "numbers2colors 10000 x 100")
p = verboseScatterplot(X[1, 1:500], X[2, 1:500])
tick(() -> labelPoints(p, X[1, 1:500], X[2, 1:500], ["gene$i" for i in 1:500]), "labelPoints 500")
tick(() -> plotDendroAndColors(h, C; dendroLabels=false), "plotDendroAndColors 5000, 3 rows")
tick(() -> TOMplot(D, h1, C[1:1000, 1]), "TOMplot 1000")
