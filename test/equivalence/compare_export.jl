using WGCNA, Test
isdefined(@__MODULE__, :EquivHarness) || include(joinpath(@__DIR__, "harness.jl"))
using .EquivHarness: loadcases, matches

@testset "network export" begin
    C = loadcases("export")
    I = C["input"]
    A, nm, tab = I["A"], vec(I["names"]), I["table"]
    n = length(nm)
    vis = ["vis" => (threshold=0.2,), "vis.low" => (threshold=0,), "vis.unw" => (threshold=0.2, weighted=false),
           "vis.max" => (threshold=0.1, maxNConnections=6), "vis.tie" => (threshold=0.1, maxNConnections=3),
           "vis.gene" => (threshold=0.2, probeToGene=tab)]
    at = (1:n) ./ 3
    cyt = ["cyt" => (threshold=0.3,), "cyt.low" => (threshold=0,),
           "cyt.alt" => (threshold=0.3, altNodeNames=uppercase.(nm), nodeAttr=at),
           "cyt.attr" => (threshold=0.3, nodeAttr=(u=at, v=string.('a':'z')[1:n]), includeColNames=false),
           "cyt.unw" => (threshold=0.6, weighted=false)]
    @test Set(vcat(first.(vis), first.(cyt), "input")) == Set(keys(C))
    f, g = tempname(), tempname()
    lines(p) = replace.(readlines(p), "\t" => " ")
    for (k, kw) in vis
        r = exportNetworkToVisANT(A; file=f, nodeNames=nm, kw...)
        @testset "$k" begin
            @test r.from == vec(C[k]["from"]) && r.to == vec(C[k]["to"])
            @test matches(r.weight, C[k]["weight"])
            @test lines(f) == vec(C[k]["file"])
        end
    end
    for (k, kw) in cyt
        r = exportNetworkToCytoscape(A; edgeFile=f, nodeFile=g, nodeNames=nm, kw...)
        @testset "$k" begin
            @test r.edgeData.fromNode == vec(C[k]["fromNode"]) && r.edgeData.toNode == vec(C[k]["toNode"])
            @test matches(r.edgeData.weight, C[k]["weight"])
            @test r.nodeData.nodeName == vec(C[k]["nodeName"])
            @test lines(f) == vec(C[k]["edgeFile"])
            @test lines(g) == vec(C[k]["nodeFile"])
        end
    end
end
