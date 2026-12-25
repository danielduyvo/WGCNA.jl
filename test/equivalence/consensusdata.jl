# The data sets of consensusdata.R, read from consensus.tsv.
isdefined(@__MODULE__, :EquivHarness) || include(joinpath(@__DIR__, "harness.jl"))
using .EquivHarness: loadcases, matches
const CIN = loadcases("consensus")["in"]
const SETS = ["a", "b", "c"]
const GENES = ["g$i" for i in 1:300]
const D = MultiData([DataSet(CIN["X$s"]; colnames=GENES) for s in SETS], SETS)
const DB = MultiData([DataSet(CIN["B$s"]; colnames=GENES) for s in SETS], SETS)
const DW = MultiData([DataSet(CIN["W$s"]) for s in SETS], SETS)
const STAB, MOD = Int.(CIN["sl"]), Int.(vec(CIN["mod"]))
pick_sets(d, names) = MultiData([d[findfirst(==(n), SETS)] for n in names], names)
quietly(f) = with_logger(f, NullLogger())
co(; kw...) = newConsensusOptions(; kw...)
tr(o, i; kw...) = newConsensusTree(i; consensusOptions=o, kw...)
zeroNA(v) = replace(Float64.(v), 0.0 => NaN)
function checker(C)
    function chk(case, k, got; kw...)
        haskey(C[case], k) || error("no reference $case $k")
        ok = matches(got, C[case][k]; kw...)
        ok || println("    in $case $k")
        @test ok
    end
end
