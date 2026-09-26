#!/usr/bin/env julia
# Compare cutreeDynamicTree / cutreeDynamic against the dynamicTreeCut R oracle.
#
#   julia --project=. test/equivalence/compare_treecut.jl
#
# Cases come from test/equivalence/ref/treecut_manifest.csv, which records the
# exact cut height R used, so nothing depends on re-deriving it here or on
# format()-vs-string float formatting.
#
#   kind "tree" -> cutreeDynamicTree
#   kind "disp" -> cutreeDynamic(method = "tree") through the dispatcher, whose
#                  own default deepSplit is FALSE

using WGCNA
using DelimitedFiles

const REF = joinpath(@__DIR__, "ref")

# write.csv leaves quotes around character fields.
unq(s) = replace(s, '"' => "")

rawcols(f) = DelimitedFiles.readdlm(joinpath(REF, f * ".csv"), ',', Any; header=true)[1]
vec1(f) = vec(rawcols(f))
labels(f) = Int.(vec1(f))
mat2(f) = Int.(Matrix(rawcols(f)))
nmod(v) = length(setdiff(Set(v), 0))

const TREES = Dict{String,HclustResult}()

function tree(nm::AbstractString)
    get!(TREES, nm) do
        HclustResult(mat2("$(nm)_merge"), Float64.(vec1("$(nm)_height")),
                     Int.(vec1("$(nm)_order")), String[], "average", nothing)
    end
end

function manifest_rows()
    body, mfh = DelimitedFiles.readdlm(joinpath(REF, "treecut_manifest.csv"), ',',
                                       String; header=true)
    hdr = [unq(String(x)) for x in vec(mfh)]
    return [Dict{String,String}(hdr[j] => unq(String(body[i, j])) for j in eachindex(hdr))
            for i in axes(body, 1)]
end

function run()
    npass = 0
    nfail = 0
    per_kind = Dict{String,Vector{Int}}("tree" => zeros(3), "disp" => zeros(3))
    # Track coverage explicitly: a suite that silently degenerates to "all zeros"
    # would otherwise pass while testing nothing.
    groups_with_module = Set{String}()
    multi = Set{String}()

    for row in manifest_rows()
        nm = row["fixture"]
        kind = row["kind"]
        # Recorded as a plain number, matching R: integral values stay on the
        # integer path so the pre-existing cases are untouched, and fractional
        # ones exercise the float gates.
        mcsv = parse(Float64, row["minModuleSize"])
        mcs = isinteger(mcsv) ? Int(mcsv) : mcsv
        cutstr = row["cutHeight"]
        cut = cutstr == "NA" ? nothing : parse(Float64, cutstr)
        dsint = parse(Int, row["deepSplit"])
        dslogical = parse(Int, row["deepSplitIsLogical"]) == 1
        file = row["file"]

        hc = tree(nm)
        got = if kind == "tree"
            ds = dslogical ? (dsint == 1) : dsint
            WGCNA.cutree_dynamic_tree(hc, cut, ds, mcs)
        else
            WGCNA.cutreeDynamic(hc; cutHeight=cut, minClusterSize=mcs, method="tree")
        end
        want = labels(replace(file, ".csv" => ""))

        if got == want
            npass += 1
            per_kind[kind][1] += 1
        else
            nfail += 1
            per_kind[kind][2] += 1
            if nfail <= 25
                bad = findall(got .!= want)
                b = isempty(bad) ? 1 : bad[1]
                println("FAIL ", file, "  n=", length(got),
                        " jlmods=", nmod(got), " Rmods=", nmod(want),
                        " nbad=", length(bad), " first=", b,
                        " jl=", got[b], " R=", want[b])
            end
        end
        nmod(want) > 0 && push!(groups_with_module, string(nm, "/", kind, "/mcs", mcs))
        nmod(want) > 1 && push!(multi, string(nm, "/", kind))
    end

    println()
    for k in ("tree", "disp")
        println(rpad(k, 6), " pass=", per_kind[k][1], " fail=", per_kind[k][2])
    end
    println("case groups producing >=1 module: ", length(groups_with_module))
    println("fixture/kind groups producing >1 module: ", length(multi))
    println("total pass=", npass, "  fail=", nfail)
    nfail == 0 || exit(1)
end

run()
