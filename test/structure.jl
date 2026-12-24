# Checks on the package as a whole rather than on any one result.
using WGCNA, Test

# Globals of WGCNA that a lowered method body refers to but nothing defines. Such a
# method loads without complaint and fails only when that line runs.
function undefined_globals(mod::Module)
    bad = Set{Tuple{Symbol,Symbol}}()
    scan(x, f) = nothing
    scan(x::GlobalRef, f) = x.mod === mod && !isdefined(mod, x.name) && push!(bad, (f, x.name))
    scan(x::Expr, f) = foreach(a -> scan(a, f), x.args)
    scan(x::Core.CodeInfo, f) = foreach(a -> scan(a, f), x.code)
    scan(x::Core.ReturnNode, f) = isdefined(x, :val) && scan(x.val, f)
    scan(x::Core.GotoIfNot, f) = scan(x.cond, f)
    nmethods = 0
    for n in names(mod; all=true)
        isdefined(mod, n) || continue
        f = getfield(mod, n)
        f isa Union{Function,Type} || continue
        for m in methods(f)
            (m.module === mod && isdefined(m, :source)) || continue
            scan(Base.uncompressed_ast(m), n)
            nmethods += 1
        end
    end
    bad, nmethods
end

module UndefinedGlobalProbe
broken(x) = x > 0 ? not_defined_anywhere(x) : x
end

@testset "no undefined globals" begin
    @test undefined_globals(UndefinedGlobalProbe)[1] == Set([(:broken, :not_defined_anywhere)])
    bad, n = undefined_globals(WGCNA)
    @test n > 300
    @test isempty(bad)
end

@testset "API manifest" begin
    rows = [split(l, '\t') for l in eachline(joinpath(@__DIR__, "api.tsv")) if !startswith(l, "#")]
    @test length(rows) == 274 && allunique(first.(rows))
    exported = Set(string.(names(WGCNA)))
    for (r, j, state) in rows
        ok = state == "ported" ? j in exported :
             state == "throws" ? isdefined(WGCNA, Symbol(j)) && !(j in exported) :
             state == "todo" && !isdefined(WGCNA, Symbol(j))
        ok || println("    $r is listed as $state, which no longer matches the package")
        @test ok
    end
end
