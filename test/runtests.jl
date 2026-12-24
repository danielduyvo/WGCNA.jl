# Test groups. With no arguments all of them run. Each is independent, so they can also
# run at the same time in separate processes:
#
#   julia --project=. -e 'using Pkg; Pkg.test(test_args=["core"])'
#
#   core       kernels, clustering and tree cutting (test/core.jl)
#   oracles    every test/equivalence/compare_*.jl, or only those named after it:
#              test_args=["oracles", "impute", "qvalue"]
#   structure  undefined globals and the API manifest (test/structure.jl)
using Test

const GROUPS = isempty(ARGS) ? ["core", "oracles", "structure"] : [ARGS[1]]
const ONLY = ARGS[2:end]
all(in(("core", "oracles", "structure")), GROUPS) || error("unknown test group $(GROUPS[1])")

"""
Run a comparator script in a module of its own, so that scripts cannot redefine each
other's constants. `exit(0)` in a script means success and any other code is a failure.
"""
function run_isolated(path)
    m = Module(Symbol(splitext(basename(path))[1]))
    Core.eval(m, :(include(p) = Base.include($m, p)))
    Core.eval(m, :(exit(code=0) = code == 0 ? nothing : error("comparator reported failures")))
    Core.eval(m, :(const ARGS = String[]))
    Base.include(m, path)
    true
end

@testset "WGCNA.jl $g" for g in GROUPS
    if g == "oracles"
        dir = joinpath(@__DIR__, "equivalence")
        found = [m[1] for m in match.(r"^compare_(.+)\.jl$", readdir(dir)) if m !== nothing]
        names = isempty(ONLY) ? found : ONLY
        @testset "$n" for n in names
            @test run_isolated(joinpath(dir, "compare_$n.jl"))
        end
    else
        include("$g.jl")
    end
end
