using WGCNA
using DelimitedFiles
const REFDIR = joinpath(@__DIR__, "..", "equivalence", "ref")
function readstrs(p)
    raw, _ = readdlm(p, ',', String; header=true)
    vec(raw)
end
ok = true
for n in [4,10,50]
    got = rgcolors_func(n)
    ref = readstrs(joinpath(REFDIR, "rgcolors_$(n).csv"))
    if got != ref
        println("MISMATCH rgcolors $n"); ok=false
    end
end
ok || error("rgcolors oracle failures")
println("checked rgcolors oracle cases: PASS")