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

# Keyword arguments that a function of the package accepts but whose name its body never mentions. One used
# only in the default of a later argument counts as used.
function ignored_keywords(ex, out=Tuple{Symbol,Symbol}[])
    ex isa Expr || return out
    names_in(x) = x isa Symbol ? [x] : x isa Expr ? reduce(vcat, map(names_in, x.args); init=Symbol[]) : Symbol[]
    argname(a) = a isa Symbol ? a : argname(a.args[1])
    if ex.head in (:function, :(=)) && length(ex.args) == 2
        sig = ex.args[1]
        while sig isa Expr && sig.head in (:where, :(::))
            sig = sig.args[1]
        end
        if sig isa Expr && sig.head == :call && length(sig.args) > 1 && sig.args[2] isa Expr && sig.args[2].head == :parameters
            kws = sig.args[2].args
            for (i, kw) in enumerate(kws)
                later = [k.args[2] for k in kws[(i + 1):end] if k isa Expr && k.head == :kw]
                argname(kw) in names_in(Expr(:block, ex.args[2], later...)) || push!(out, (Symbol(sig.args[1]), argname(kw)))
            end
        end
    end
    foreach(a -> ignored_keywords(a, out), ex.args)
    out
end

@testset "no silently ignored arguments" begin
    @test ignored_keywords(:(f(x; a=1, b=a, c::Int=2) = x + b)) == [(:f, :c)]
    # Without effect on the result, or ignored by R as well; each is documented.
    allowed = Set([(:_col_median, :dims), (:_scalar_cor, :use), (:GOenrichmentAnalysis, :kwargs), (:binarizeCategoricalVariable, :checkNames), (:branchEigengeneDissim, :consensusQuantile),
                   (:branchEigengeneDissim, :reproduceQuantileError), (:formatLabels, :capitalMultiplier),
                   (:goodGenesMS, :minNSamples), (:labels2colors, :zeroIsGrey), (:networkScreeningGS, :blockSize),
                   (:orderMEs, :orderBy), (:orderMEs, :useSets), (:softConnectivity_fromSimilarity, :blockSize)])
    found = Set{Tuple{Symbol,Symbol}}()
    for dir in ("src", "ext"), f in readdir(joinpath(@__DIR__, "..", dir); join=true)
        endswith(f, ".jl") && union!(found, ignored_keywords(Meta.parseall(read(f, String))))
    end
    filter!(p -> !(p[2] in (:verbose, :indent)), found)
    @test found == allowed
end
