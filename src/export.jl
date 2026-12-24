# exportNetworkToVisANT / exportNetworkToCytoscape (R/exportFunctions.R).

# Entries of R's as.dist(adjMat), the lower triangle by column, with missing set to 0.
# R labels an edge from its column to its row.
function _network_edges(adjMat::AbstractMatrix{<:Real})
    A = Matrix{Float64}(adjMat)
    A[isnan.(A)] .= 0.0
    checkAdjMat(A; min=-1, max=1)
    n = size(A, 1)
    [(from=j, to=i, weight=A[i, j]) for j in 1:(n - 1) for i in (j + 1):n]
end

function _node_names(names, n)
    names === nothing && return string.(1:n)
    length(names) == n || throw(ArgumentError("expected $n node names, got $(length(names))."))
    string.(names)
end

function _write_table(file, columns, header; sep)
    open(file, "w") do io
        header === nothing || println(io, join(header, sep))
        for row in zip(columns...)
            println(io, join((_r_num2str(v) for v in row), sep))
        end
    end
end

"""
    exportNetworkToVisANT(adjMat; file=nothing, weighted=true, threshold=0.5,
                          maxNConnections=nothing, probeToGene=nothing, nodeNames=nothing)

Edges with absolute weight above `threshold`, optionally only the `maxNConnections`
strongest, as columns `(from, to, direction, method, weight)`. `probeToGene` is a
two-column table translating node names. Nodes default to their indices.
"""
function exportNetworkToVisANT(adjMat::AbstractMatrix{<:Real}; file=nothing, weighted::Bool=true,
                               threshold::Real=0.5, maxNConnections=nothing, probeToGene=nothing,
                               nodeNames=nothing)
    e = _network_edges(adjMat)
    names = _node_names(nodeNames, size(adjMat, 1))
    if probeToGene !== nothing
        tr = Dict{String,String}()
        for r in axes(probeToGene, 1)
            get!(tr, string(probeToGene[r, 1]), string(probeToGene[r, 2]))
        end
        all(nm -> haskey(tr, nm), names) ||
            throw(ArgumentError("some probe names could not be translated to gene names."))
        names = [tr[nm] for nm in names]
    end
    keep = abs.(getfield.(e, :weight)) .> threshold
    if maxNConnections !== nothing
        strongest = sortperm(e; by=x -> -abs(x.weight))
        keep[strongest[(min(maxNConnections, length(e)) + 1):end]] .= false
    end
    e = e[keep]
    out = (from=[names[x.from] for x in e], to=[names[x.to] for x in e],
           direction=zeros(Int, length(e)), method=fill("M0039", length(e)),
           weight=[weighted ? x.weight : 1.0 for x in e])
    file === nothing || _write_table(file, values(out), nothing; sep=" ")
    out
end

"""
    exportNetworkToCytoscape(adjMat; edgeFile=nothing, nodeFile=nothing, weighted=true,
        threshold=0.5, nodeNames=nothing, altNodeNames=nothing, nodeAttr=nothing,
        includeColNames=true)

Returns `(edgeData, nodeData)`, each a NamedTuple of columns. `nodeAttr` is a vector, or a
NamedTuple of vectors, with one entry per node. Nodes default to their indices, where R
requires names.
"""
function exportNetworkToCytoscape(adjMat::AbstractMatrix{<:Real}; edgeFile=nothing, nodeFile=nothing,
                                  weighted::Bool=true, threshold::Real=0.5, nodeNames=nothing,
                                  altNodeNames=nothing, nodeAttr=nothing, includeColNames::Bool=true)
    n = size(adjMat, 1)
    e = [x for x in _network_edges(adjMat) if abs(x.weight) > threshold]
    names = _node_names(nodeNames, n)
    alt = altNodeNames === nothing ? fill("NA", n) : _node_names(altNodeNames, n)
    attrs = nodeAttr === nothing ? (nodeAttribute=fill(NaN, n),) :
            nodeAttr isa NamedTuple ? nodeAttr : (nodeAttribute=nodeAttr,)
    all(a -> length(a) == n, attrs) || throw(ArgumentError("nodeAttr must have one entry per node."))
    edgeData = (fromNode=[names[x.from] for x in e], toNode=[names[x.to] for x in e],
                weight=[weighted ? x.weight : 1.0 for x in e], direction=fill("undirected", length(e)),
                fromAltName=[alt[x.from] for x in e], toAltName=[alt[x.to] for x in e])
    present = falses(n)
    for x in e
        present[x.from] = present[x.to] = true
    end
    nodeData = merge((nodeName=names[present], altName=alt[present]), map(a -> a[present], attrs))
    header(d) = includeColNames ? keys(d) : nothing
    if edgeFile !== nothing
        _write_table(edgeFile, values(edgeData), header(edgeData); sep="\t")
    end
    if nodeFile !== nothing
        # R names a lone attribute column after the expression that produced it.
        h = includeColNames ? (length(attrs) == 1 ? ("nodeName", "altName", "nodeAttr[nodesPresent, ]") : keys(nodeData)) : nothing
        _write_table(nodeFile, values(nodeData), h; sep="\t")
    end
    (edgeData=edgeData, nodeData=nodeData)
end
