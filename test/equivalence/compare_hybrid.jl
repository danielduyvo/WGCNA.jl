#!/usr/bin/env julia
# Compare cutree_hybrid / cutreeDynamic(method = "hybrid") against the R oracle.
#
#   julia --project=. test/equivalence/compare_hybrid.jl
#
# Cases come from test/equivalence/ref/hybrid_manifest.csv, which records the
# exact cut height R used, so nothing here depends on re-deriving it or on
# format()-vs-string float round-tripping. Cases marked cutHeightAuto were run by
# R with cutHeight = NULL, so those rows deliberately pass `nothing` and the
# internal 0.99 * (max - refHeight) + refHeight derivation is checked too.
#
# The reference run of this script is 810/810.

using WGCNA
using DelimitedFiles

const REF = joinpath(@__DIR__, "ref")

# write.csv leaves quotes around character fields.
unq(s) = replace(s, '"' => "")

rawcols(f) = DelimitedFiles.readdlm(joinpath(REF, f * ".csv"), ',', Any; header=true)[1]
vec1(f) = vec(rawcols(f))
labels(f) = Int.(vec1(f))
mat2(f) = Int.(Matrix(rawcols(f)))
dmat(f) = Float64.(Matrix(rawcols(f)))
nmod(v) = length(setdiff(Set(v), 0))

const TREES = Dict{String,HclustResult}()
const DISTS = Dict{String,Matrix{Float64}}()

function tree(nm::AbstractString)
    get!(TREES, nm) do
        HclustResult(mat2("$(nm)_merge"), Float64.(vec1("$(nm)_height")),
                     Int.(vec1("$(nm)_order")), String[], "average", nothing)
    end
end

function dist(nm::AbstractString)
    get!(DISTS, nm) do
        dmat("$(nm)_dist")
    end
end

function manifest_rows()
    body, mfh = DelimitedFiles.readdlm(joinpath(REF, "hybrid_manifest.csv"), ',',
                                       String; header=true)
    hdr = [unq(String(x)) for x in vec(mfh)]
    return [Dict{String,String}(hdr[j] => unq(String(body[i, j])) for j in eachindex(hdr))
            for i in axes(body, 1)]
end

function run()
    npass = 0
    nfail = 0
    # Coverage tracking. A corpus that silently degenerated to all-zeros would
    # still pass every equality test while exercising none of the algorithm.
    nmod_counts = Dict{Int,Int}()
    fixtures = Set{String}()
    fail_kinds = Dict{String,Int}()

    for row in manifest_rows()
        nm = row["fixture"]
        mcs = parse(Int, row["minModuleSize"])
        auto = parse(Int, row["cutHeightAuto"]) == 1
        cutstr = row["cutHeight"]
        cut = auto ? nothing : parse(Float64, cutstr)
        dsint = parse(Int, row["deepSplit"])
        dslogical = parse(Int, row["deepSplitIsLogical"]) == 1
        ds = dslogical ? (dsint == 1) : dsint
        pam = parse(Int, row["pamStage"]) == 1
        med = parse(Int, row["useMedoids"]) == 1
        prd = parse(Int, row["pamRespectsDendro"]) == 1
        rsc = parse(Int, row["respectSmallClusters"]) == 1
        # Explicit scatter/gap overrides, when the case used them. R's manifest
        # records NA rather than omitting them, so "NA" means "let the defaults
        # stand" and must be passed as nothing.
        opt(f) = row[f] == "NA" ? nothing : parse(Float64, row[f])
        macs_opt = opt("maxCoreScatter")
        mgap_opt = opt("minGap")
        file = row["file"]

        hc = tree(nm)
        D = dist(nm)
        got = try
            WGCNA.cutree_hybrid(hc, D; cutHeight=cut, minClusterSize=mcs,
                                deepSplit=ds, pamStage=pam, useMedoids=med,
                                pamRespectsDendro=prd, respectSmallClusters=rsc,
                                maxCoreScatter=macs_opt, minGap=mgap_opt).labels
        catch err
            fail_kinds[string(nameof(typeof(err)))] =
                get(fail_kinds, string(nameof(typeof(err))), 0) + 1
            nfail <= 25 && println("THREW ", file, "  ", sprint(showerror, err))
            Int[]
        end
        want = labels(replace(file, ".csv" => ""))

        if got == want
            npass += 1
        else
            nfail += 1
            if nfail <= 25
                if isempty(got)
                    println("FAIL(empty) ", file, "  Rmods=", nmod(want))
                else
                    bad = findall(got .!= want)
                    b = bad[1]
                    println("FAIL ", file, "  n=", length(got),
                            " jlmods=", nmod(got), " Rmods=", nmod(want),
                            " nbad=", length(bad), " first=", b,
                            " jl=", got[b], " R=", want[b])
                end
            end
        end
        k = nmod(want)
        nmod_counts[k] = get(nmod_counts, k, 0) + 1
        push!(fixtures, nm)
    end

    println()
    println("cases: ", npass + nfail, "  pass=", npass, "  fail=", nfail)
    println("fixtures: ", length(fixtures))
    println("module counts (R): ",
            join(["$k=>$(nmod_counts[k])" for k in sort(collect(keys(nmod_counts)))], "  "))
    nonempty = sum(v for (k, v) in nmod_counts if k > 0)
    multi = sum(v for (k, v) in nmod_counts if k > 1)
    println("cases with >=1 module: ", nonempty, "   with >1 module: ", multi)
    isempty(fail_kinds) || println("thrown: ", fail_kinds)

    # Corpus guards: without these a regeneration that produced all-zero labels
    # would pass every equality test while testing nothing.
    (npass + nfail == 810) || error("expected 810 cases, manifest has $(npass + nfail)")
    (multi >= 300) || error("corpus is too degenerate: only $multi multi-module cases")
    nfail == 0 || exit(1)
end

run()
