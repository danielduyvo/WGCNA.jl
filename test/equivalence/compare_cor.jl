#!/usr/bin/env julia
# R↔Julia equivalence check for cor() / bicor().
# Run: julia --project=. test/equivalence/compare_cor.jl

using Printf
using WGCNA
include("harness.jl")
using .EquivHarness

const FIXTURES = ["dense", "na", "zerovar", "outliers", "tiny", "wide"]

const COR_CASES = [
    ("cor",         X -> cor(X; use = "pairwise.complete.obs")),
    ("cor_all",     X -> cor(X; use = "all.obs")),
    ("bicor",       X -> bicor(X; use = "pairwise.complete.obs")),
    ("bicor_mpo05", X -> bicor(X; use = "pairwise.complete.obs", maxPOutliers = 0.05)),
]

npass = 0
nfail = 0
for fx in FIXTURES, (name, f) in COR_CASES
    r = EquivHarness.check_case(fx, name, f)
    r === nothing && continue
    ma, mr, nn, ok = r
    ok ? (global npass += 1) : (global nfail += 1)
    @printf("%-9s %-14s %-5s maxabs=%.3e maxrel=%.3e nan_mismatch=%d\n",
            fx, name, ok ? "PASS" : "FAIL", ma, mr, nn)
end

println()
@printf("cor/bicor equivalence: %d passed, %d failed (rtol %.0e, atol %.0e)\n",
        npass, nfail, EquivHarness.RTOL, EquivHarness.ATOL)
exit(nfail == 0 ? 0 : 1)
