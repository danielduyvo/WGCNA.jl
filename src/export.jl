# exportNetworkToVisANT / exportNetworkToCytoscape (exportFunctions.R)
# R's as.dist ordering: lower-triangle column-major: pairs (i,j) with i>j in
# column-major order of the upper triangle? R's as.dist returns vector in order
# (2,1),(3,1),(3,2),... We replicate.

function _asdist_indices(n)
    # returns vector of (row,col) pairs in R's as.dist order
    pairs = Tuple{Int,Int}[]
    for j in 2:n
        for i in 1:(j-1)
            push!(pairs, (i, j))
        end
    end
    pairs
end

function _rank_ties_first(vals)
    # rank(-abs(vals)) with ties.method="first": rank descending by abs, ties broken by first occurrence
    n = length(vals)
    order_idx = sortperm(vals; by=x->-abs(x), rev=false)
    # Actually need rank of -abs: sort ascending of -abs = descending abs
    rnk = zeros(Int, n)
    sorted = sortperm(collect(1:n); by=i->(-abs(vals[i]), i))
    for (rank, idx) in enumerate(sorted)
        rnk[idx] = rank
    end
    rnk
end

function exportNetworkToVisANT(adjMat::AbstractMatrix{Float64};
                             file=nothing, weighted::Bool=true, threshold::Real=0.5,
                             maxNConnections=nothing, probeToGene=nothing)
    A = Matrix{Float64}(copy(adjMat))
    A[isnan.(A)] .= 0.0
    nRow = size(A,1)
    checkAdjMat(A; min=-1, max=1)
    probes = [string(i) for i in 1:nRow]
    # probeToGene not fully supported; ignore
    pairs = _asdist_indices(nRow)
    adjDst = [A[p[1], p[2]] for p in pairs]
    dstRows = [p[1] for p in pairs]
    dstCols = [p[2] for p in pairs]
    if maxNConnections === nothing
        maxNConnections = length(adjDst)
    end
    ranks = _rank_ties_first(adjDst)
    edges = [abs(adjDst[i]) > threshold && ranks[i] <= maxNConnections for i in eachindex(adjDst)]
    nEdges = sum(edges)
    fromv = [probes[dstRows[i]] for i in 1:length(adjDst) if edges[i]]
    tov = [probes[dstCols[i]] for i in 1:length(adjDst) if edges[i]]
    wts = weighted ? [adjDst[i] for i in 1:length(adjDst) if edges[i]] : fill(1.0, nEdges)
    # build matrix output (from, to, direction, method, weight)
    out = Matrix{Any}(undef, nEdges, 5)
    for i in 1:nEdges
        out[i,1] = fromv[i]
        out[i,2] = tov[i]
        out[i,3] = 0
        out[i,4] = "M0039"
        out[i,5] = wts[i]
    end
    if file !== nothing
        # write
        open(file, "w") do io
            for i in 1:nEdges
                println(io, join([out[i,j] for j in 1:5], " "))
            end
        end
    end
    out
end

function exportNetworkToCytoscape(adjMat::AbstractMatrix{Float64};
                                 edgeFile=nothing, nodeFile=nothing,
                                 weighted::Bool=true, threshold::Real=0.5,
                                 nodeNames=nothing, altNodeNames=nothing,
                                 nodeAttr=nothing, includeColNames::Bool=true)
    A = Matrix{Float64}(copy(adjMat))
    A[isnan.(A)] .= 0.0
    nRow = size(A,1)
    checkAdjMat(A; min=-1, max=1)
    if nodeNames === nothing
        nodeNames = [string(i) for i in 1:nRow]
    end
    pairs = _asdist_indices(nRow)
    adjDst = [A[p[1], p[2]] for p in pairs]
    dstRows = [p[1] for p in pairs]
    dstCols = [p[2] for p in pairs]
    edges = [abs(adjDst[i]) > threshold for i in eachindex(adjDst)]
    nEdges = sum(edges)
    edgeFrom = [nodeNames[dstRows[i]] for i in 1:length(adjDst) if edges[i]]
    edgeTo = [nodeNames[dstCols[i]] for i in 1:length(adjDst) if edges[i]]
    edgeW = weighted ? [adjDst[i] for i in 1:length(adjDst) if edges[i]] : fill(1.0, nEdges)
    # node presence
    present = falses(nRow)
    for i in 1:length(adjDst)
        if edges[i]
            present[dstRows[i]] = true
            present[dstCols[i]] = true
        end
    end
    nodeNamesOut = [nodeNames[i] for i in 1:nRow if present[i]]
    # nodeData matrix
    nNodes = length(nodeNamesOut)
    # edge data as matrix of Any
    edgeData = Matrix{Any}(undef, nEdges, 6)
    for i in 1:nEdges
        edgeData[i,1] = edgeFrom[i]
        edgeData[i,2] = edgeTo[i]
        edgeData[i,3] = edgeW[i]
        edgeData[i,4] = "undirected"
        edgeData[i,5] = altNodeNames === nothing ? "NA" : string(altNodeNames[dstRows[findfirst(==(edgeFrom[i]), edgeFrom)]])
        edgeData[i,6] = altNodeNames === nothing ? "NA" : string(altNodeNames[dstCols[findfirst(==(edgeTo[i]), edgeTo)]])
    end
    # simplify alt names handling: just NA if nothing
    if altNodeNames === nothing
        for i in 1:nEdges
            edgeData[i,5] = "NA"
            edgeData[i,6] = "NA"
        end
    end
    if edgeFile !== nothing
        open(edgeFile, "w") do io
            if includeColNames
                println(io, join(["fromNode","toNode","weight","direction","fromAltName","toAltName"], "\t"))
            end
            for i in 1:nEdges
                println(io, join([edgeData[i,j] for j in 1:6], "\t"))
            end
        end
    end
    if nodeFile !== nothing
        open(nodeFile, "w") do io
            if includeColNames
                println(io, "nodeName")
            end
            for nm in nodeNamesOut
                println(io, nm)
            end
        end
    end
    (edgeData=edgeData, nodeData=nodeNamesOut)
end
