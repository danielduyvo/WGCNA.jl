#!/usr/bin/env julia
# R↔Julia equivalence check for the M5 label/color layer:
#   normalizeLabels, labels2colors, moduleNumber, cutreeStatic, cutreeStaticColor.
#
# Run: julia --project=. test/equivalence/compare_modulecolor.jl
#
# These outputs are discrete, so the gate is exact equality. A single renumbered
# module or a wrong color is a failure, not a tolerance question.
#
# Requires the references from both generators:
#   Rscript test/equivalence/generate_fixtures.R
#   Rscript test/equivalence/generate_modulecolor.R

using Printf
using WGCNA
include("harness.jl")
using .EquivHarness

npass = 0
nfail = 0

function report(label, nm, ok)
    global npass, nfail
    ok ? (npass += 1) : (nfail += 1)
    @printf("%-34s %-5s (mismatches %d)\n", label, ok ? "PASS" : "FAIL", nm)
end

# --- normalizeLabels ---------------------------------------------------------
# Must reproduce generate_modulecolor.R's lab_cases exactly.

const LAB_CASES = [
    ("simple",   [0, 1, 1, 2, 2, 2, 3]),
    ("ties",     [1, 1, 2, 2, 3, 3]),
    ("ties4",    [9, 9, 4, 4, 7, 7, 1, 1]),
    ("zeros",    [0, 0, 3, 3, 3, 1, 1]),
    ("gaps",     [5, 5, 5, 2, 2, 9]),
    ("negative", [-1, -1, -1, 2, 2, 2, 2]),
    ("single",   [7, 7, 7, 7]),
    ("allzero",  [0, 0, 0]),
]

for (nm, lab) in LAB_CASES, (suffix, keep) in (("keep", true), ("nokeep", false))
    key = "normlabels_$(nm)_$(suffix)"
    r = EquivHarness.check_strings(key) do
        normalizeLabels(lab; keepZero = keep)
    end
    r === nothing && continue
    report(key, r[1], r[2])
end

# --- labels2colors -----------------------------------------------------------

const COLOR_CASES = [
    ("colors_simple",           () -> labels2colors([0, 1, 1, 2, 2, 2, 3])),
    ("colors_zeroIsGrey_false", () -> labels2colors([1, 1, 2, 2, 2]; zeroIsGrey = false)),
    ("colors_overflow",         () -> labels2colors(collect(1:436))),
    ("colors_overflow_gap",     () -> labels2colors([1, 2, 500])),
    ("colors_na",               () -> labels2colors([1.0, NaN, 2.0, 0.0])),
    ("colors_na_custom",        () -> labels2colors([1.0, NaN, 2.0]; naColor = "white")),
    ("colors_char",             () -> labels2colors(["a", "b", "a", "c", "b"])),
    ("colors_palette",          () -> labels2colors([1, 2, 3, 0]; colorSeq = ["red", "green", "blue"])),
    ("colors_matrix_dim",       () -> vec(labels2colors(reshape([1, 2, 2, 0, 1, 3], 2, 3)))),
]

for (key, f) in COLOR_CASES
    r = EquivHarness.check_strings(f, key)
    r === nothing && continue
    report(key, r[1], r[2])
end

# --- moduleNumber / cutreeStatic / cutreeStaticColor -------------------------
#
# Cluster the same R-published dissimilarity the M3 harness uses, then cut at the
# same heights the oracle script chose. Height selection has to mirror the R
# computation exactly, or the case names would silently refer to different cuts.

let
    inpath = joinpath(EquivHarness.REFDIR, "dense_linkage_input.csv")
    if !isfile(inpath)
        println("(skipping moduleNumber: $inpath not found)")
    else
        Din = EquivHarness.readmat(inpath)
        hc = hclust(Din; method = "average")
        hs = sort(unique(hc.height))
        # R: hs[pmax(1, floor(length(hs) * c(0.5, 0.7, 0.9)))]
        idx = max.(1, floor.(Int, length(hs) .* [0.5, 0.7, 0.9]))
        hcuts = hs[idx]

        for hi in 1:3, ms in (1, 2, 3)
            base = "h$(hi)_ms$(ms)"
            r = EquivHarness.check_strings("modnum_$(base)") do
                moduleNumber(hc; cutHeight = hcuts[hi], minSize = ms)
            end
            r !== nothing && report("modnum_$(base)", r[1], r[2])

            r = EquivHarness.check_strings("cutreestatic_$(base)") do
                cutreeStatic(hc; cutHeight = hcuts[hi], minSize = ms)
            end
            r !== nothing && report("cutreestatic_$(base)", r[1], r[2])

            r = EquivHarness.check_strings("cutreecolor_$(base)") do
                cutreeStaticColor(hc; cutHeight = hcuts[hi], minSize = ms)
            end
            r !== nothing && report("cutreecolor_$(base)", r[1], r[2])
        end
    end
end

println()
@printf("modulecolor equivalence: %d passed, %d failed (exact match)\n", npass, nfail)
exit(nfail == 0 ? 0 : 1)
