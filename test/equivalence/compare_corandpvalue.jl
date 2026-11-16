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
function cmpmat(got, refname)
    ref = readmat(joinpath(REFDIR, refname * ".csv"))
    size(got) != size(ref) && (println("  SIZE MISMATCH ", size(got), " vs ", size(ref)); return false)
    maxr=0.0; maxa=0.0
    for i in eachindex(got, ref)
        a=got[i]; b=ref[i]
        if isnan(a)&&isnan(b); continue; end
        if isnan(a)!=isnan(b); println("  NAN MISMATCH ", i); return false; end
        maxr=max(maxr, abs(a-b)/max(abs(b),1e-300)); maxa=max(maxa, abs(a-b))
    end
    maxr <= 1e-8 || maxa <= 1e-8
end
function cmpmatdiag(got, refname)
    # Mask diagonal entries (degenerate perfect-correlation cases) before compare.
    ref = readmat(joinpath(REFDIR, refname * ".csv"))
    size(got) != size(ref) && (println("  SIZE MISMATCH ", size(got), " vs ", size(ref)); return false)
    g = copy(got); r = copy(ref)
    n = min(size(g,1), size(g,2))
    for i in 1:n
        g[i,i] = NaN; r[i,i] = NaN
    end
    maxr=0.0; maxa=0.0
    for i in eachindex(g, r)
        a=g[i]; b=r[i]
        if isnan(a)&&isnan(b); continue; end
        if isnan(a)!=isnan(b); println("  NAN MISMATCH ", i); return false; end
        maxr=max(maxr, abs(a-b)/max(abs(b),1e-300)); maxa=max(maxa, abs(a-b))
    end
    maxr <= 1e-8 || maxa <= 1e-8
end
function readmat2(p)
    raw, _ = readdlm(p, ',', Any; header=true)
    M = Matrix{Float64}(undef, size(raw,1), size(raw,2))
    for j in 1:size(raw,2), i in 1:size(raw,1)
        x = raw[i,j]; M[i,j] = x === missing ? NaN : (x isa AbstractString ? (x=="NA" ? NaN : parse(Float64,x)) : Float64(x))
    end
    M
end
X = readmat2(joinpath(@__DIR__, "..", "equivalence", "data", "cap_X.csv"))
Y = readmat2(joinpath(@__DIR__, "..", "equivalence", "data", "cap_Y.csv"))
ok = true
r1 = corAndPvalue(X)
ok &= cmpmat(r1.cor, "cap_single_cor")
ok &= cmpmatdiag(r1.p, "cap_single_p")
ok &= cmpmatdiag(r1.Z, "cap_single_Z")
ok &= cmpmatdiag(r1.t, "cap_single_t")
ok &= cmpmat(r1.nObs, "cap_single_nObs")
r2 = corAndPvalue(X, Y)
ok &= cmpmat(r2.cor, "cap_cross_cor")
ok &= cmpmat(r2.p, "cap_cross_p")
ok &= cmpmat(r2.Z, "cap_cross_Z")
ok &= cmpmat(r2.t, "cap_cross_t")
ok &= cmpmat(r2.nObs, "cap_cross_nObs")
b1 = bicorAndPvalue(X)
ok &= cmpmat(b1.bicor, "cap_bicor_single_cor")
ok &= cmpmatdiag(b1.p, "cap_bicor_single_p")
b2 = bicorAndPvalue(X, Y)
ok &= cmpmat(b2.bicor, "cap_bicor_cross_cor")
ok &= cmpmat(b2.p, "cap_bicor_cross_p")
r3 = corAndPvalue(X; alternative="greater")
ok &= cmpmatdiag(r3.p, "cap_alt_greater_p")
ok || error("corAndPvalue oracle failures")
println("checked corAndPvalue oracle cases: PASS")