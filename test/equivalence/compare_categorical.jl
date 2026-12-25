using WGCNA, Test, Logging
isdefined(@__MODULE__, :EquivHarness) || include(joinpath(@__DIR__, "harness.jl"))
using .EquivHarness: loadcases, matches

const C = loadcases("categorical")
const I = C["in"]
quietly(f) = with_logger(f, NullLogger())
function same(case, k, got; kw...)
    ok = matches(got, C[case][k]; kw...)
    ok || println("    in $case $k")
    @test ok
end
text(k) = Union{Missing,String}[v == "NA" ? missing : v for v in vec(I[k])]

@testset "categorical variables and gene lists" begin
    V = Dict(k => k == "num" ? vec(I[k]) : text(k) for k in ("abc", "rare", "two", "num", "one", "na"))
    @testset "one variable" begin
        spec = C["bin"]["spec"]
        for i in axes(spec, 1)
            k, o, ig, mc, v1, v2, pw, va, dr, un, sp, all_ = spec[i, :]
            r = binarizeCategoricalVariable(V[k]; levelOrder=(nothing, ["c", "v", "10", "b"], "nothing")[parse(Int, o) + 1],
                ignore=ig == "1" ? ["a", "x"] : nothing, minCount=parse(Int, mc), val1=parse(Float64, v1), val2=parse(Float64, v2),
                includePairwise=pw == "TRUE", includeLevelVsAll=va == "TRUE", dropFirstLevelVsAll=dr in ("TRUE", "FALSE") ? dr == "TRUE" : dr,
                dropUninformative=un == "TRUE", namePrefix=sp == "1" ? "p." : "", levelSep=sp == "2" ? "_" : nothing, nameForAll=all_)
            @test (r === nothing) == (C["bin"]["$i/null"][1] == 1)
            r === nothing && continue
            same("bin", "$i/v", r.data)
            same("bin", "$i/names", r.names)
            @test (r.includedLevels === nothing) == !haskey(C["bin"], "$i/levels")
            r.includedLevels === nothing || same("bin", "$i/levels", r.includedLevels)
        end
        b(x; kw...) = binarizeCategoricalVariable(x; minCount=1, includeLevelInformation=false, kw...)
        # A single level and no level at all are errors in R with some options.
        @test b(["q", "q"]; includeLevelVsAll=true).names == ["q.vs.all"]
        @test b(String[]; includeLevelVsAll=true, dropFirstLevelVsAll=true) === nothing
        @test b(["u", "v"]).includedLevels === nothing
        f = Factor(["b", "a", missing, "b"]; levels=["b", "a", "unused"])
        @test isequal(collect(f), ["b", "a", missing, "b"]) && f.codes == [1, 2, 0, 1]
        @test b(f; includePairwise=false, includeLevelVsAll=true).names == ["b.vs.all", "a.vs.all"]
        @test_throws ArgumentError b(["u", "v"]; dropFirstLevelVsAll="some")
    end

    n = 40
    flag = Union{Missing,Bool}[(true, false, false, missing)[mod1(i, 4)] for i in 1:n]
    few = [(1.0, 2.0, NaN, 1.0)[mod1(i, 4)] for i in 1:n]
    D = (; :sex => repeat(["M", "F"], 20), Symbol("my group") => V["abc"], :dose => V["num"], :age => vec(I["age"]), :const => fill("k", n),
         :gone => Vector{Missing}(missing, n), :few => few, :flag => flag, :rare => V["rare"], :half => vcat(NaN, fill(4.0, n - 1)))
    @testset "tables" begin
        code(c) = nonmissingtype(eltype(c)) <: Real && !(nonmissingtype(eltype(c)) <: Bool) ? c :
            [ismissing(v) ? NaN : Float64(findfirst(==(v), sort(unique(skipmissing(c))))) for v in c]
        function tb(k, r)
            same("tab", "$k/names", r.names)
            same("tab", "$k/v", reduce(hcat, code.(r.columns)))
            @test (r.includedLevels === nothing) == !haskey(C["tab"], "$k/levels")
            r.includedLevels === nothing || same("tab", "$k/levels", r.includedLevels)
        end
        ord = Any[nothing for _ in 1:10]
        ord[2], ord[1] = ["c", "a"], "M"
        B = binarizeCategoricalColumns
        tb("basic", B(D))
        tb("info", B(D; includeLevelInformation=true, includePairwise=true, dropFirstLevelVsAll=false, minCount=1))
        tb("keep", B(D; dropUninformative=false, checkNames=true))
        tb("order", B(D; levelOrder=ord, includePrefix=false, val1=-1, val2=3))
        tb("names", B(D; convertColumns=["sex", "age"], minCount=2))
        tb("index", B(D; convertColumns=[2, 3], prefixSep="_", levelSep="/"))
        tb("consider", B(D; considerColumns=["sex", "dose"]))
        tb("considerindex", B(D; considerColumns=2:4, maxOrdinalLevels=1))
        tb("logical", B(D; convertColumns=repeat([true, false], 5), considerColumns=repeat([true, true, false, true, true], 2)))
        for (f, g) in (("forRegression", binarizeCategoricalColumns_forRegression), ("forPlots", binarizeCategoricalColumns_forPlots),
                       ("pairwise", binarizeCategoricalColumns_pairwise))
            tb(f, g(D))
            tb("$f 2", g(D; maxOrdinalLevels=5, considerColumns=[1:3; 7:9], levelOrder=ord, val1=2, val2=5, prefixSep="-", checkNames=f == "pairwise"))
        end
        tb("miss", B((a=repeat([1.0, 2.0, 3.0, NaN], 10), b=repeat([1, 2, 3, 1], 10))))
        M = Any[V["two"] V["two"]]
        tb("dup", B(M; colNames=["a", "a"], checkNames=true, convertColumns=[true, true]))
        @test B(M).names == ["V1.v.vs.all", "V2.v.vs.all"]
        @test_throws ArgumentError B(D; convertColumns="nosuch")
        @test_throws ArgumentError B(D; considerColumns=11)
        @test_throws ArgumentError B(M; colNames=["a"])
        @test_throws ArgumentError binarizeCategoricalColumns_forPlots(D; minCount=2)
        same("misc", "made", WGCNA._make_names.(vec(C["misc"]["raw"])))
    end

    @testset "column types" begin
        for k in ("ok", "bad", "none", "hex", "empty", "odd", "under", "plus", "flag", "num")
            x = Union{Missing,String}[v == "missing" ? missing : v for v in vec(C["num"]["$k in"])]
            k == "flag" && (x = Union{Missing,Bool}[ismissing(v) ? missing : v == "TRUE" for v in x])
            k == "num" && (x = parse.(Int, x))
            r = convertNumericColumnsToNumeric((a=x,)).a
            @test (nonmissingtype(eltype(r)) <: Real) == (C["num"]["$k isnum"][1] == 1)
            haskey(C["num"], "$k v") ? same("num", "$k v", r) : @test(isequal(r, x))
        end
        # R ignores this argument.
        @test isequal(convertNumericColumnsToNumeric((a=["1", "none"],); naStrings="none").a, [1.0, NaN])
        @test convertNumericColumnsToNumeric((a=["1", "NULL"],); naStrings="none").a == ["1", "NULL"]
        f = factorizeNonNumericColumns(D)
        same("fac", "is", [c isa Factor for c in values(f)])
        for k in (1, 2, 8, 9)
            same("fac", "$k codes", [v == 0 ? NaN : v for v in f[k].codes])
            same("fac", "$k levels", f[k].levels)
        end
        kept = convertNumericColumnsToNumeric((a=Factor(["30", "4", "4"]),); unFactor=false).a
        @test kept isa Factor
        same("fac", "kept", kept)
        @test convertNumericColumnsToNumeric((a=Factor(["30", "4"]),)).a == [30, 4]
        @test convertNumericColumnsToNumeric(["1" "x"; "2" "y"]; colNames=["p", "q"]) == (p=[1.0, 2.0], q=["x", "y"])
    end

    @testset "gene lists" begin
        genes, mod, modn = vec(I["genes"]), vec(I["mod"]), Int.(vec(I["modn"]))
        dir = mktempdir()
        files = joinpath.(dir, ["one.csv", "two.csv", "three.txt", "four.csv"])
        foreach(i -> write(files[i], join(replace.(vec(I["file$i"]), "!" => "|"), "\n") * "\n"), 1:4)
        out = joinpath(dir, "out.csv")
        function enr(k, args...; kw...)
            r = quietly(() -> userListEnrichment(genes, args...; nameOut=out, kw...))
            E, d = C["enr"], r.pValues
            same("enr", "$k n", length(d.Pvalues))
            keep = Int.(vec(E["$k keep"]))
            same("enr", "$k text", string.(hcat(d.InputCategories, d.UserDefinedCategories, d.Type)[keep, :]))
            same("enr", "$k v", hcat(d.NumOverlap, d.Pvalues, d.CorrectedPvalues)[keep, :])
            same("enr", "$k ov", join.(r.ovGenes[keep], ","))
            same("enr", "$k sum", sum(d.Pvalues))
            s = r.sigOverlaps
            same("enr", "$k sig", string.(hcat(s[1], s[2], s[3])))
            same("enr", "$k sigp", s[4])
            @test isfile(out) == haskey(E, "$k file")
            if isfile(out)
                # Numbers in the file agree to rounding of the last digit.
                cells(l) = [something(tryparse(Float64, c), c) for c in split(l, ",")]
                got, ref = readlines(out), vec(E["$k file"])
                @test length(got) == length(ref)
                @test all(all(a isa Float64 && b isa Float64 ? isapprox(a, b; rtol=1e-9) : a == b for (a, b) in zip(cells(x), cells(y))) for (x, y) in zip(got, ref))
                rm(out)
            end
            r
        end
        ABC = ["A", "B", "C"]
        enr("files", mod; fnIn=files[1:3], catNmIn=ABC, outputGenes=true)
        enr("raw", mod; fnIn=files[1:3], catNmIn=ABC, outputCorrectedPvalues=false, outputGenes=true, minGenesInCategory=4, omitCategories=["grey", "red"])
        enr("numeric", modn; fnIn=files[[1, 3]], catNmIn=["A", "C"], omitCategories=6)
        enr("brain", mod; useBrainLists=true, useBloodAtlases=true)
        enr("rest", mod; fnIn=files[1], catNmIn="A", useStemCellLists=true, useBrainRegionMarkers=true, useImmunePathwayLists=true)
        enr("rawbrain", mod; useBrainLists=true, outputCorrectedPvalues=false, minGenesInCategory=12)
        enr("clash", mod; fnIn=files[4], catNmIn="MO", useBrainLists=true)
        enr("pw", mod; usePalazzoloWang=true)
        r = quietly(() -> userListEnrichment(["x", "y"], [1, 2]; fnIn=files[1], nameOut=nothing))      # nothing in common: an error in R
        @test isempty(r.pValues.Pvalues) && isempty(r.ovGenes)
        @test quietly(() -> userListEnrichment(genes, mod; fnIn=files[1:3], catNmIn="A", nameOut=nothing)).pValues.UserDefinedCategories ⊇ ["alpha__A", "delta__" * files[3]]
        @test_throws ArgumentError userListEnrichment(genes, mod)
        @test_throws ArgumentError userListEnrichment(genes, mod[1:3]; useBrainLists=true)

        function sets(k, d)
            same("sets", "$k names", sort(collect(keys(d))))
            pick(x) = (m = min(3, length(x)); [x[floor(Int, 1 + (length(x) - 1) * (i / max(m - 1, 1)))] for i in 0:(m - 1)])
            same("sets", "$k genes", [join(vcat(string(length(d[n])), pick(d[n]), d[n][end]), ",") for n in sort(collect(keys(d)))])
        end
        sets("files", returnGeneSetsAsList(; fnIn=files[1:3], catNmIn=ABC))
        sets("subset", returnGeneSetsAsList(; fnIn=files[1], catNmIn="A", useBrainLists=true, geneSubset=genes[1:300]))
        sets("all", returnGeneSetsAsList(; useBrainLists=true, useBloodAtlases=true, useStemCellLists=true, useBrainRegionMarkers=true, useImmunePathwayLists=true))
        @test_throws ArgumentError returnGeneSetsAsList(; useBrainLists=true, geneSubset=["nosuch"])
        @test_throws ErrorException GOenrichmentAnalysis(1; a=2)
    end
end
