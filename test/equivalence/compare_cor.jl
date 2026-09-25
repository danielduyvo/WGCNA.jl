#!/usr/bin/env julia
#
# R↔Julia equivalence check for the correlation kernels.
#
# Reads the fixtures and R reference outputs produced by
# `test/equivalence/generate_fixtures.R` and compares Julia's `cor`/`bicor`
# against them, reporting the max absolute/relative error.
#
# Run:  julia --project=WGCNA.jl WGCNA.jl/test/equivalence/compare_cor.jl

using DelimitedFiles
using Printf
using WGCNA

const EQDIR = @__DIR__
const DATADIR = joinpath(EQDIR, "data")
const REFDIR = joinpath(EQDIR, "ref")

# R's write.csv emits "NA" for missing; we map that to NaN to match WGCNA's
# NA_REAL semantics. readdlm with `Any` auto-parses numeric cells to Float64 and
# leaves the literal "NA" as a String, so we accept both representations.
function readmat(path::AbstractString)
    raw, _ = readdlm(path, ',', Any, header = true)
    M = Matrix{Float64}(undef, size(raw, 1), size(raw, 2))
    cell(x) = x === missing ? NaN :
              x isa AbstractString ? (x == "NA" ? NaN : parse(Float64, x)) : Float64(x)
    @inbounds for j in 1:size(raw, 2), i in 1:size(raw, 1)
        M[i, j] = cell(raw[i, j])
    end
    M
end

"Compare two matrices, treating NaN as matching only NaN."
function compare(A::AbstractMatrix, B::AbstractMatrix)
    size(A) == size(B) || error("size mismatch $(size(A)) vs $(size(B))")
    maxabs = 0.0
    maxrel = 0.0
    nan_mismatch = 0
    @inbounds for i in axes(A, 1), j in axes(A, 2)
        a = A[i, j]
        b = B[i, j]
        if isnan(a) && isnan(b)
            continue
        elseif isnan(a) != isnan(b)
            nan_mismatch += 1
        else
            d = abs(a - b)
            maxabs = max(maxabs, d)
            denom = max(abs(a), abs(b))
            if denom > 0
                maxrel = max(maxrel, d / denom)
            end
        end
    end
    maxabs, maxrel, nan_mismatch
end

const TOL = 1e-10

fixtures = ["dense", "na", "zerovar", "outliers", "tiny", "wide"]
ops = [
    ("cor",    (X -> cor(X; use = "pairwise.complete.obs")),   "cor"),
    ("cor_all",(X -> cor(X; use = "all.obs")),                 "cor_all"),
    ("bicor",  (X -> bicor(X; use = "pairwise.complete.obs")), "bicor"),
    ("bicor_mpo05", (X -> bicor(X; use = "pairwise.complete.obs", maxPOutliers = 0.05)),
     "bicor_mpo05"),
]

npass = 0
nfail = 0

for fx in fixtures
    datpath = joinpath(DATADIR, "$(fx).csv")
    isfile(datpath) || (@printf("%-10s SKIP (no fixture)\n", fx); continue)
    X = readmat(datpath)
    for (opname, f, refname) in ops
        refpath = joinpath(REFDIR, "$(fx)_$(refname).csv")
        isfile(refpath) || continue          # e.g. cor_all absent for NA fixtures
        A = try
            f(X)
        catch e
            @printf("%-10s %-13s ERROR %s\n", fx, opname, sprint(showerror, e))
            global nfail += 1
            continue
        end
        B = readmat(refpath)
        maxabs, maxrel, nanmm = compare(A, B)
        ok = nanmm == 0 && maxrel <= TOL
        if ok
            global npass += 1
        else
            global nfail += 1
        end
        @printf("%-10s %-13s %-5s maxabs=%.3e maxrel=%.3e nan_mismatch=%d\n",
                fx, opname, ok ? "PASS" : "FAIL", maxabs, maxrel, nanmm)
    end
end

println()
@printf("equivalence: %d passed, %d failed (tolerance %.0e relative)\n", npass, nfail, TOL)
exit(nfail == 0 ? 0 : 1)
