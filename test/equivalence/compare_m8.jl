using WGCNA
using DelimitedFiles
# Same spelling as the sibling compare_*.jl files: runtests.jl includes them all
# into Main, and a const rebound to a non-egal value is undefined behaviour.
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
function cmpvec(got, refname)
    ref = readmat(joinpath(REFDIR, refname * ".csv"))
    g = collect(got)
    if length(g) != length(ref)
        println("  SIZE MISMATCH ", length(g), " vs ", length(ref)); return false
    end
    maxr=0.0; maxa=0.0
    for i in eachindex(g)
        a=g[i]; b=ref[i]
        if isnan(a)&&isnan(b); continue; end
        if isnan(a)!=isnan(b); println("  NAN MISMATCH at ", i); return false; end
        maxr=max(maxr, abs(a-b)/max(abs(b),1e-300)); maxa=max(maxa, abs(a-b))
    end
    ok = (maxr <= 1e-8) || (maxa <= 1e-10)
    ok || println("  $refname maxrel=$maxr maxabs=$maxa")
    ok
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
    ok = (maxr <= 1e-8) || (maxa <= 1e-10)
    ok || println("  $refname maxrel=$maxr maxabs=$maxa")
    ok
end

ok = true
mat = readmat(joinpath(REFDIR, "m8_input_mat.csv"))
mn = matrixToNetwork(mat; symmetrizeMethod="average", signed=true, power=2, diagEntry=1)
ok &= cmpmat(mn, "m8_matrixToNetwork")

sim = readmat(joinpath(REFDIR, "m8_input_sim.csv"))
af = adjacency_fromSimilarity(sim; type="unsigned", power=6)
ok &= cmpmat(af, "m8_adjacencyFromSimilarity")

datExpr = readmat(joinpath(REFDIR, "m8_input_datExpr.csv"))
sc = softConnectivity(datExpr; type="unsigned", power=6, blockSize=100)
ok &= cmpvec(sc, "m8_softConnectivity")

scs = softConnectivity_fromSimilarity(sim; type="unsigned", power=6)
ok &= cmpvec(scs, "m8_softConnectivityFromSimilarity")

colors = vcat(fill("turquoise",3), fill("blue",3), "grey", "turquoise")
adj = adjacency(datExpr[:,1:7]; type="unsigned", power=6)
ic = intramodularConnectivity(adj, colors[1:7])
ok &= cmpvec(ic.kTotal, "m8_intramodularConnectivity_kTotal")
ok &= cmpvec(ic.kWithin, "m8_intramodularConnectivity_kWithin")
ok &= cmpvec(ic.kOut, "m8_intramodularConnectivity_kOut")
ok &= cmpvec(ic.kDiff, "m8_intramodularConnectivity_kDiff")

ice = intramodularConnectivity_fromExpr(datExpr[:,1:7], colors[1:7]; networkType="unsigned", power=6)
ok &= cmpvec(ice.kTotal, "m8_icFromExpr_kTotal")
ok &= cmpvec(ice.kWithin, "m8_icFromExpr_kWithin")

datME = moduleEigengenes(datExpr, colors).eigengenes
sk = signedKME(datExpr, datME)
ok &= cmpmat(sk, "m8_signedKME")

# pickSoftThreshold
datExpr2 = readmat(joinpath(REFDIR, "m8_input_datExpr2.csv"))
ps = pickSoftThreshold(datExpr2; powerVector=[1,2,3,4,5,6], networkType="unsigned", verbose=0)
psfit = readmat(joinpath(REFDIR, "m8_pickSoftThreshold_fit.csv"))
ok &= cmpmat(ps.fitIndices, "m8_pickSoftThreshold_fit")

# pickHardThreshold
datExpr3 = readmat(joinpath(REFDIR, "m8_input_datExpr3.csv"))
ph = pickHardThreshold(datExpr3; cutVector=collect(0.3:0.1:0.7))
ok &= cmpmat(ph.fitIndices, "m8_pickHardThreshold_fit")

ok || error("M8 oracle failures")
println("checked M8 oracle cases: PASS")
