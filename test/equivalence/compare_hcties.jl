#!/usr/bin/env julia
# Tie-heavy hclust corpus vs fastcluster::hclust, exact.
# Run: julia --project=. test/equivalence/compare_hcties.jl [dir [prefix]]
#
# Default: the gate corpus in ref/ written by generate_hclust_ties.R. The same
# script reads the `large` and `gateall` profiles from another directory, e.g.
#   Rscript test/equivalence/generate_hclust_ties.R large /tmp/hc
#   julia --project=. test/equivalence/compare_hcties.jl /tmp/hc hcties_large
# Exact means merge and order equal, heights bitwise (===). Methods other than
# the six fastcluster ports (centroid/median, in the non-gate profiles) are
# reported but never fail the run.

using Printf
using DelimitedFiles
using WGCNA
include("hcties.jl")
using .HcTies

dir = length(ARGS) >= 1 ? ARGS[1] : joinpath(@__DIR__, "ref")
prefix = length(ARGS) >= 2 ? ARGS[2] : "hcties"
const PORTED = ("single", "complete", "average", "mcquitty", "ward.D", "ward.D2")

res = HcTies.run(dir, prefix)
exact(r) = r.input_ok && r.merge_ok && r.height_ok && r.order_ok
@printf("input probes: %s\n", all(r.input_ok for r in res) ? "all match" : "MISMATCH")
@printf("%-9s %-14s %-14s %s\n", "method", "tie-heavy", "continuous", "")
for m in unique(r.method for r in res)
    rs = filter(r -> r.method == m, res)
    tie = filter(r -> r.kind != "cont", rs)
    cont = filter(r -> r.kind == "cont", rs)
    @printf("%-9s %4d / %-7d %4d / %-7d %s\n", m, count(exact, tie), length(tie),
            count(exact, cont), length(cont), m in PORTED ? "gated" : "ungated")
end
nfail = count(r -> r.method in PORTED && !exact(r), res)
for r in filter(r -> r.method in PORTED && !exact(r), res)
    println("FAIL ", r)
end
@printf("\nfastcluster tie corpus: %d gated cases, %d failed\n",
        count(r -> r.method in PORTED, res), nfail)
exit(nfail == 0 ? 0 : 1)
