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
function cmpscalar(got, refname)
    ref = readmat(joinpath(REFDIR, refname * ".csv"))
    a = got; b = ref[1]
    if isnan(a)&&isnan(b); return true; end
    if isnan(a)!=isnan(b); return false; end
    abs(a-b) <= 1e-10 || abs(a-b)/max(abs(b),1e-300) <= 1e-10
end
X = reshape(collect(0.1:0.1:3.0), 10, 3)
b1 = [1]; b2 = [2,3]
ok = true
ok &= cmpscalar(branchEigengeneDissim(X, b1, b2; signed=true), "be_dissim_signed")
ok &= cmpscalar(branchEigengeneDissim(X, b1, b2; signed=false), "be_dissim_unsigned")
# branchEigengeneSimilarity uses defaults (Pearson cor) matching R's cor
s1 = branchEigengeneSimilarity(X, b1, b2; networkType="unsigned", returnDissim=true)
ok &= cmpscalar(s1, "be_sim_dissim")
s2 = branchEigengeneSimilarity(X, b1, b2; networkType="unsigned", returnDissim=false)
ok &= cmpscalar(s2, "be_sim_sim")
s3 = branchEigengeneSimilarity(X, b1, b2; networkType="signed", returnDissim=true)
ok &= cmpscalar(s3, "be_sim_signed_dissim")
ok || error("branchsplit oracle failures")
println("checked branchsplit oracle cases: PASS")