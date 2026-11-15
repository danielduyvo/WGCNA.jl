using WGCNA
using DelimitedFiles

const REFDIR = joinpath(@__DIR__, "..", "equivalence", "ref")
function readmat(p)
    raw, _ = readdlm(p, ',', Any; header=true)
    M = Matrix{Float64}(undef, size(raw,1), size(raw,2))
    for j in 1:size(raw,2), i in 1:size(raw,1)
        x = raw[i,j]
        M[i,j] = x === missing ? NaN : (x isa AbstractString ? (x=="NA" ? NaN : parse(Float64,x)) : Float64(x))
    end
    M
end
function readvec(p); vec(readmat(p)); end

X1 = [1.0 2.0 3.0 4.0 5.0 6.0;
      2.0 1.0 4.0 3.0 6.0 5.0;
      3.0 4.0 1.0 2.0 5.0 6.0;
      4.0 3.0 2.0 1.0 6.0 5.0]
X2 = [5.0 6.0 1.0 2.0 3.0 4.0;
      6.0 5.0 2.0 1.0 4.0 3.0;
      1.0 2.0 5.0 6.0 3.0 4.0;
      2.0 1.0 6.0 5.0 4.0 3.0]

function cmpmat(got, refname)
    ref = readmat(joinpath(REFDIR, refname * ".csv"))
    size(got) != size(ref) && (println("  SIZE MISMATCH ", size(got), " vs ", size(ref)); return false)
    maxr = 0.0; maxa = 0.0
    for i in eachindex(got, ref)
        a=got[i]; b=ref[i]
        if isnan(a) && isnan(b); continue; end
        if isnan(a) != isnan(b); println("  NAN MISMATCH"); return false; end
        maxr = max(maxr, abs(a-b)/max(abs(b),1e-300))
        maxa = max(maxa, abs(a-b))
    end
    maxr <= 1e-10 || maxa <= 1e-12
end

ok = true
ok &= cmpmat(pmean(X1, X2), "md_pmean")
ok &= cmpmat(pmean(X1, X2; weights=[2.0,1.0]), "md_pmean_w")
ok &= cmpmat(pquantile(0.3, X1, X2), "md_pquantile")
ok &= cmpmat(pmedian(X1, X2), "md_pmedian")

# minWhichMin
for (tag, byRow) in [("row", true), ("col", false)]
    res = minWhichMin(X1; byRow=byRow)
    refmin = readvec(joinpath(REFDIR, "md_minwhich_$(tag)_min.csv"))
    refwhich = readvec(joinpath(REFDIR, "md_minwhich_$(tag)_which.csv"))
    if res.min != refmin
        println("  MIN MISMATCH $tag"); ok = false
    end
    if res.which != refwhich
        println("  WHICH MISMATCH $tag"); ok = false
    end
end

ok || error("multidata oracle failures")
println("checked multidata oracle cases: PASS")