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
function readstrs(p)
    raw, _ = readdlm(p, ',', String; header=true)
    vec(raw)
end

X = [1.0 2.0 5.0 3.0;
     2.0 3.0 5.0 4.0;
     3.0 4.0 5.0 5.0;
     4.0 5.0 5.0 6.0;
     5.0 6.0 5.0 7.0]
colors = ["grey","blue","blue","turquoise"]
ME = moduleEigengenes(X, colors)

function cmpmat(got, refname)
    ref = readmat(joinpath(REFDIR, refname * ".csv"))
    size(got) != size(ref) && (println("  SIZE MISMATCH ", size(got), " vs ", size(ref)); return false)
    maxr=0.0; maxa=0.0
    for i in eachindex(got, ref)
        a=got[i]; b=ref[i]
        if isnan(a)&&isnan(b); continue; end
        if isnan(a)!=isnan(b); println("  NAN MISMATCH"); return false; end
        maxr=max(maxr, abs(a-b)/max(abs(b),1e-300)); maxa=max(maxa, abs(a-b))
    end
    maxr <= 1e-10 || maxa <= 1e-12
end

ok = true
# removeGrey
MErg = removeGreyME(ME)
ok &= cmpmat(MErg.eigengenes, "me2_rg_eigengenes")
rg_levels = readstrs(joinpath(REFDIR, "me2_rg_levels.csv"))
if String.(MErg.levels) != rg_levels
    println("  LEVELS MISMATCH rg"); ok=false
end

# orderMEs
MEord = orderMEs(ME)
ok &= cmpmat(MEord.eigengenes, "me2_ord_eigengenes")
ok &= cmpmat(MEord.averageExpr, "me2_ord_averageExpr")
ok &= cmpmat(MEord.varExplained, "me2_ord_varExplained")
ord_levels = readstrs(joinpath(REFDIR, "me2_ord_levels.csv"))
if String.(MEord.levels) != ord_levels
    println("  LEVELS MISMATCH ord"); ok=false
end

ok || error("removeGrey/orderMEs oracle failures")
println("checked removeGrey/orderMEs oracle cases: PASS")