#!/usr/bin/env julia
# R↔Julia equivalence check for adjacency() and TOMsimilarity().
# Run: julia --project=. test/equivalence/compare_network.jl

using Printf
using WGCNA
include("harness.jl")
using .EquivHarness

const FIXTURES = ["dense", "na", "zerovar", "outliers", "tiny", "wide"]

# Build the TOM inputs exactly as generate_fixtures.R does.
function hybrid(X)
    A = cor(X; use = "pairwise.complete.obs")
    c = copy(A)
    for i in eachindex(c)
        c[i] < 0 && (c[i] = 0.0)
    end
    c .^ 6
end

const ADJ_CASES = [
    ("adj_unsigned",  X -> adjacency(X; type="unsigned", power=6)),
    ("adj_signed",    X -> adjacency(X; type="signed", power=6)),
    ("adj_hybrid",    X -> adjacency(X; type="signed hybrid", power=6)),
    ("adj_unsigned1", X -> adjacency(X; type="unsigned", power=1)),
    ("adj_bicor",     X -> adjacency(X; type="unsigned", power=6, corFnc="bicor")),
    ("adj_distance",  X -> adjacency(X; type="distance")),
]

const TOM_CASES = [
    ("tom_unsigned",     X -> TOMsimilarity(hybrid(X); TOMType="unsigned", TOMDenom="min")),
    ("tom_unsigned_mean",X -> TOMsimilarity(hybrid(X); TOMType="unsigned", TOMDenom="mean")),
    ("tom_signed",       X -> TOMsimilarity(hybrid(X); TOMType="signed", TOMDenom="min")),
    ("tom_signed_mean",  X -> TOMsimilarity(hybrid(X); TOMType="signed", TOMDenom="mean")),
    ("tom_nowick",       X -> TOMsimilarity(hybrid(X); TOMType="signed Nowick", TOMDenom="min")),
    ("tom_unsigned2",    X -> TOMsimilarity(hybrid(X); TOMType="unsigned 2", TOMDenom="min")),
    ("tom_signed2",      X -> TOMsimilarity(hybrid(X); TOMType="signed 2", TOMDenom="min")),
    ("tom_nowick2",      X -> TOMsimilarity(hybrid(X); TOMType="signed Nowick 2", TOMDenom="min")),
    ("tom_suppress",     X -> TOMsimilarity(hybrid(X); TOMType="signed", TOMDenom="min",
                                            suppressTOMForZeroAdjacencies=true)),
    ("tom_suppressneg",  X -> TOMsimilarity(hybrid(X); TOMType="signed Nowick", TOMDenom="min",
                                            suppressNegativeTOM=true)),
    ("ks_tom_signed",    X -> TOMsimilarity(hybrid(X) .* 2 .- 1; TOMType="signed", TOMDenom="min")),
]

npass = 0
nfail = 0
for fx in FIXTURES
    for (name, f) in vcat(ADJ_CASES, TOM_CASES)
        r = EquivHarness.check_case(fx, name, f)
        r === nothing && continue
        ma, mr, nn, ok = r
        ok ? (global npass += 1) : (global nfail += 1)
        @printf("%-9s %-16s %-5s maxabs=%.3e maxrel=%.3e nan_mismatch=%d\n",
                fx, name, ok ? "PASS" : "FAIL", ma, mr, nn)
    end
end

println()
@printf("network equivalence: %d passed, %d failed (rtol %.0e, atol %.0e)\n",
        npass, nfail, EquivHarness.RTOL, EquivHarness.ATOL)
exit(nfail == 0 ? 0 : 1)
