# The data of bench_preservation.R. Run with `julia -t4 --project=.`.
using WGCNA
function sim(seed, n, p, k)
    r = RRNG(seed)
    m = [(i - 1) % (k + 1) for i in 1:p]
    E = reshape(r_rnorm(r, n * (k + 1)), n, k + 1)
    e = reshape(r_rnorm(r, n * p), n, p)
    [round(E[i, m[j] + 1] * (m[j] > 0 ? 0.5 + m[j] / (2k) : 0) + e[i, j]; digits=3) for i in 1:n, j in 1:p]
end
p, k = 4000, 20
ids = ["g$i" for i in 1:p]
md = MultiData([DataSet(sim(1, 60, p, k); colnames=ids), DataSet(sim(2, 60, p, k); colnames=ids)], ["A", "B"])
m = [(i - 1) % (k + 1) for i in 1:p]
f(np; kw...) = modulePreservation(md, [m, m]; nPermutations=np, verbose=0, kw...)
f(2)
r = f(8)
println("Zsummary[1:4] ", round.(r.preservation.Z[1][2].data[1:4, 2]; digits=6))
for nt in (1, Threads.nthreads())
    t = @timed f(100; nThreads=nt)
    println("Julia, $nt thread(s): 100 permutations in $(round(t.time; digits=2)) s, $(round(t.bytes / 2^30; digits=1)) GB allocated, GC $(round(t.gctime; digits=2)) s")
end
println("peak memory ", round(Sys.maxrss() / 2^30; digits=2), " GB")
