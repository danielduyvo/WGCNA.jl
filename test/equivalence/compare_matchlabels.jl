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

labels1 = [1,1,2,2,3,3,4,4]
labels2 = [1,2,2,2,3,4,4,4]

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
    maxr <= 1e-8 || maxa <= 1e-10
end

ot = overlapTable(labels1, labels2)
ok = true
ok &= cmpmat(ot.countTable, "ml_countTable")
ok &= cmpmat(ot.pTable, "ml_pTable")
ok &= cmpmat(ot.expected, "ml_expected")
ok &= cmpmat(ot.fraction, "ml_fraction")

# matchLabels
src = reshape(Float64.(labels1), :, 1)
ml = matchLabels(src, Float64.(labels2))
refml = readmat(joinpath(REFDIR, "ml_matchLabels.csv"))
if size(ml) != size(refml)
    println("  SIZE MISMATCH matchLabels ", size(ml), " vs ", size(refml)); ok=false
else
    local maxa = 0.0
    for i in eachindex(ml, refml)
        maxa = max(maxa, abs(ml[i]-refml[i]))
    end
    if maxa > 1e-9
        println("  matchLabels maxdiff ", maxa); ok=false
    end
end

ok || error("matchLabels/overlapTable oracle failures")
println("checked matchLabels/overlapTable oracle cases: PASS")