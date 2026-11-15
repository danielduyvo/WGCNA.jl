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

raw, _ = readdlm(joinpath(@__DIR__, "..", "equivalence", "data", "tiny.csv"), ',', Any; header=true)
X = Float64.(raw)
colors = ["grey","blue","blue","turquoise"]

ok = true

# single set
ME1 = moduleEigengenes(X, colors)
MEs1 = [ME1]
D1 = consensusMEDissimilarity(MEs1; useAbs=false, method="consensus")
ok &= cmpmat(D1, "cs_single_diss")
MEo1 = consensusOrderMEs(MEs1; useAbs=false, greyLast=true)
ok &= cmpmat(MEo1[1].eigengenes, "cs_single_ord_eigengenes")
lv1 = readstrs(joinpath(REFDIR, "cs_single_ord_levels.csv"))
if String.(MEo1[1].levels) != lv1
    println("  LEVELS MISMATCH single"); ok=false
end

# multi set
X1 = X; X2 = X .* 2
MEa = moduleEigengenes(X1, colors)
MEb = moduleEigengenes(X2, colors)
MEs2 = [MEa, MEb]
Dc = consensusMEDissimilarity(MEs2; useAbs=false, method="consensus")
Dm = consensusMEDissimilarity(MEs2; useAbs=false, method="majority")
Da = consensusMEDissimilarity(MEs2; useAbs=true, method="consensus")
ok &= cmpmat(Dc, "cs_multi_diss_consensus")
ok &= cmpmat(Dm, "cs_multi_diss_majority")
ok &= cmpmat(Da, "cs_multi_diss_abs")
MEo2 = consensusOrderMEs(MEs2; useAbs=false, greyLast=true)
ok &= cmpmat(MEo2[1].eigengenes, "cs_multi_ord_eigengenes")
lv2 = readstrs(joinpath(REFDIR, "cs_multi_ord_levels.csv"))
if String.(MEo2[1].levels) != lv2
    println("  LEVELS MISMATCH multi"); ok=false
end

ok || error("consensusME oracle failures")
println("checked consensusME oracle cases: PASS")