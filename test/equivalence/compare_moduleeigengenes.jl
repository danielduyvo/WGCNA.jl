using WGCNA
using DelimitedFiles

# runtests.jl includes this file into Main, where `EQDIR` is already a const
# that the enclosing top-level block keeps using. Rebinding it to a different
# string (as this file once did) is undefined behaviour: the old object can be
# collected while compiled code still points at it, which surfaced as a
# segfault / a `joinpath(::Vector{LineInfoNode}, ...)` MethodError in the M8
# testset. Spell REFDIR exactly as the sibling compare_*.jl files do, so any
# redefinition is with an egal value and therefore harmless.
const REFDIR = joinpath(@__DIR__, "..", "equivalence", "ref")
readmat(p) = begin
    raw, _ = readdlm(p, ',', Any; header=true)
    M = Matrix{Float64}(undef, size(raw,1), size(raw,2))
    for j in 1:size(raw,2), i in 1:size(raw,1)
        x = raw[i,j]
        M[i,j] = x === missing ? NaN : (x isa AbstractString ? (x=="NA" ? NaN : parse(Float64,x)) : Float64(x))
    end
    M
end
readvec(p) = vec(readmat(p))

# Case definitions: (tag, X, colors, kwargs)
X1 = [1.0 2.0 3.0 4.0 5.0 6.0;
      2.0 1.0 4.0 3.0 6.0 5.0;
      3.0 4.0 1.0 2.0 5.0 6.0;
      4.0 3.0 2.0 1.0 6.0 5.0;
      5.0 6.0 3.0 4.0 1.0 2.0;
      6.0 5.0 4.0 3.0 2.0 1.0]
colors1 = [1,1,1,2,2,2]

X2 = [1.0 2.0;
      2.0 3.0;
      3.0 4.0;
      4.0 5.0;
      5.0 6.0]
colors2 = [1, 2]

X3 = [1.0 2.0 5.0;
      2.0 4.0 5.0;
      3.0 5.0 5.0;
      4.0 8.0 5.0;
      5.0 9.0 5.0]
colors3 = [1, 2, 2]

X4 = [1.0 2.0 3.0 4.0;
      2.0 1.0 4.0 3.0;
      3.0 4.0 1.0 2.0;
      4.0 3.0 2.0 1.0]
colors4 = [0, 0, 1, 1]

cases = [
    ("basic", X1, colors1, NamedTuple()),
    ("align_empty", X1, colors1, (align="",)),
    ("scale_false", X1, colors1, (scale=false,)),
    ("nPC2", X1, colors1, (nPC=2,)),
    ("nPC12", X1, colors1, (nPC=12,)),
    ("single_gene", X2, colors2, NamedTuple()),
    ("constant_subhubs", X3, colors3, (subHubs=true,)),
    ("constant_trap", X3, colors3, (subHubs=false, trapErrors=true)),
    ("return_valid_only", X3, colors3, (subHubs=false, trapErrors=true, returnValidOnly=true)),
    ("exclude_grey", X4, colors4, (excludeGrey=true,)),
]

function cmpmat(got, refname)
    ref = readmat(joinpath(REFDIR, refname * ".csv"))
    if size(got) != size(ref)
        println("  SIZE MISMATCH ", size(got), " vs ", size(ref)); return false
    end
    maxr = 0.0
    maxa = 0.0
    for i in eachindex(got, ref)
        a=got[i]; b=ref[i]
        if isnan(a) && isnan(b); continue; end
        if isnan(a) != isnan(b); println("  NAN MISMATCH"); return false; end
        maxr = max(maxr, abs(a-b)/max(abs(b),1e-300))
    maxa = max(maxa, abs(a-b))
    end
    maxr <= 1e-10 || maxa <= 1e-12
end

npass = 0; nfail = 0
for (tag, X, colors, kw) in cases
    global npass, nfail
    res = if isempty(kw)
        moduleEigengenes(X, colors)
    else
        moduleEigengenes(X, colors; kw...)
    end
    ok = true
    ok &= cmpmat(res.eigengenes, "me_$(tag)_eigengenes")
    ok &= cmpmat(res.averageExpr, "me_$(tag)_averageExpr")
    ok &= cmpmat(res.varExplained, "me_$(tag)_varExplained")
    # metadata vectors
    for (name, got) in [("validMEs", res.validMEs), ("isPC", res.isPC), ("isHub", res.isHub), ("validAEs", res.validAEs)]
        raw, _ = readdlm(joinpath(REFDIR, "me_$(tag)_$(name).csv"), ',', String; header=true)
        ref = [lowercase(strip(x)) == "true" for x in vec(raw)]
        if length(got) != length(ref) || got != ref
            println("  META MISMATCH $name: got $got ref $ref")
            ok = false
        end
    end
    if ok
        npass += 1
        println("PASS $tag")
    else
        nfail += 1
        println("FAIL $tag")
    end
end
println("checked $(npass+nfail) moduleEigengenes oracle cases: $npass passed, $nfail failed")
npass + nfail == length(cases) || error("case count")
nfail == 0 || error("failures present")