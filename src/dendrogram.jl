# Dendrogram adjustment helpers (dendrogramAdjustmentFunctions.R)

function _getBranchMembers(hc::HclustResult, ind::Int, members::Vector{Int})
    if ind < 0
        return vcat(members, -ind)
    end
    m1 = hc.merge[ind, 1]
    m2 = hc.merge[ind, 2]
    if m1 > 0
        members = _getBranchMembers(hc, m1, members)
    else
        members = vcat(members, -m1)
    end
    if m2 > 0
        members = _getBranchMembers(hc, m2, members)
    else
        members = vcat(members, -m2)
    end
    members
end

function _minTreeHeight(hc::HclustResult, l1::Int, l2::Int)
    if l1 < 0 || l2 < 0
        return 2.0
    end
    len = length(hc.height)
    # tree1
    tree1 = Int[]
    ti = findfirst(x -> x == -l1, hc.merge[:,1])
    # find index where merge == -l1
    # R: which(hierTOM$merge == (-l1)) %% len  (column-major? R matrix column-major; Julia is column-major too)
    idxs = findall(hc.merge .== -l1)
    # convert to row indices (step index)
    steps = [div(i-1, size(hc.merge,1)) + 1 == 0 ? 0 : 0 for i in idxs]  # placeholder
    # R's `which(merge == -l1) %% len`: positions in column-major flattened, mod len. For a (n-1)x2 matrix, position p (1-based) -> step = ((p-1) mod (n-1)) + 1
    pos1 = [((p-1) % len) + 1 for p in idxs]
    tree1 = sort(unique(pos1))
    # walk up
    cur = tree1
    # Actually R builds tree1 by starting with the step where -l1 appears, then walking parents.
    # Reimplement properly:
    # find initial step
    init1 = -1
    for s in 1:len
        if hc.merge[s,1] == -l1 || hc.merge[s,2] == -l1
            init1 = s; break
        end
    end
    tree1 = Int[init1]
    continue_flag = true
    while continue_flag
        last = tree1[end]
        # find steps where merge == last (as a child reference: merge value == last means this step's child is step `last`; in R merge stores step index for internal nodes)
        nextInds = Int[]
        for s in 1:len
            if hc.merge[s,1] == last || hc.merge[s,2] == last
                push!(nextInds, s)
            end
        end
        if isempty(nextInds)
            continue_flag = false
        else
            push!(tree1, nextInds[1])
        end
    end
    # tree2
    init2 = -1
    for s in 1:len
        if hc.merge[s,1] == -l2 || hc.merge[s,2] == -l2
            init2 = s; break
        end
    end
    tree2 = Int[init2]
    continue_flag = true
    while continue_flag
        last = tree2[end]
        nextInds = Int[]
        for s in 1:len
            if hc.merge[s,1] == last || hc.merge[s,2] == last
                push!(nextInds, s)
            end
        end
        if isempty(nextInds)
            continue_flag = false
        else
            push!(tree2, nextInds[1])
        end
    end
    minTreeLen = min(length(tree1), length(tree2))
    t1 = tree1[(length(tree1)-minTreeLen+1):end]
    t2 = tree2[(length(tree2)-minTreeLen+1):end]
    treeInd = t1[findfirst(i -> t1[i] == t2[i], 1:length(t1))]
    if treeInd === nothing
        treeInd = t1[end]
    end
    if treeInd == 0
        treeInd = len
    end
    hc.height[treeInd]
end

function selectBranch(hc::HclustResult, g1, g2)
    # convert to unordered indices
    if g1 isa Integer
        g1 = hc.order[g1]
    end
    if g2 isa Integer
        g2 = hc.order[g2]
    end
    if !(g1 isa Integer)
        # find in labels
        pos = findfirst(==(string(g1)), hc.labels)
        g1 = pos === nothing ? 0 : pos
    end
    if !(g2 isa Integer)
        pos = findfirst(==(string(g2)), hc.labels)
        g2 = pos === nothing ? 0 : pos
    end
    if g1 == 0 || g2 == 0 || max(g1,g2) > length(hc.labels)
        return hc
    end
    len = length(hc.height)
    # tree1 for g1
    tree1 = Int[]
    init1 = -1
    for s in 1:len
        if hc.merge[s,1] == -g1 || hc.merge[s,2] == -g1
            init1 = s; break
        end
    end
    push!(tree1, init1)
    continue_flag = true
    while continue_flag
        last = tree1[end]
        nextInds = Int[]
        for s in 1:len
            if hc.merge[s,1] == last || hc.merge[s,2] == last
                push!(nextInds, s)
            end
        end
        if isempty(nextInds)
            continue_flag = false
        else
            push!(tree1, nextInds[1])
        end
    end
    branchIndex = 0
    for s in 1:len
        if hc.height[s] == _minTreeHeight(hc, g1, g2)
            branchIndex = s; break
        end
    end
    branch = (hc.merge[branchIndex,1], hc.merge[branchIndex,2])
    b1 = Int[]
    if branch[1] in tree1
        b1 = _getBranchMembers(hc, branch[1], b1)
    else
        b1 = _getBranchMembers(hc, branch[2], b1)
    end
    b1
end

function reflectBranch(hc::HclustResult, g1, g2; both::Bool=false)
    b1 = selectBranch(hc, g1, g2)
    if both
        b2 = selectBranch(hc, g2, g1)
        b1 = vcat(b1, b2)
    end
    ord = copy(hc.order)
    i1 = findall(in(b1), ord)
    # b range
    bidx = 1:(minimum(i1)-1)
    if length(bidx) > 0 && bidx[end] < bidx[1]
        bidx = Int[]
    end
    eidx = (maximum(i1)+1):length(ord)
    if length(eidx) > 0 && eidx[1] > length(ord)
        eidx = Int[]
    end
    neword = vcat(ord[bidx], ord[sort(i1, rev=true)], ord[eidx])
    hc.order = neword
    hc
end

function swapTwoBranches(hc::HclustResult, g1, g2)
    if g1 isa Integer
        g1 = hc.order[g1]
    end
    if g2 isa Integer
        g2 = hc.order[g2]
    end
    if !(g1 isa Integer)
        pos = findfirst(==(string(g1)), hc.labels)
        g1 = pos === nothing ? 0 : pos
    end
    if !(g2 isa Integer)
        pos = findfirst(==(string(g2)), hc.labels)
        g2 = pos === nothing ? 0 : pos
    end
    if g1 == 0 || g2 == 0 || max(g1,g2) > length(hc.labels)
        return hc
    end
    branchIndex = 0
    for s in 1:length(hc.height)
        if hc.height[s] == _minTreeHeight(hc, g1, g2)
            branchIndex = s; break
        end
    end
    b1 = Int[]; b2 = Int[]
    b1 = _getBranchMembers(hc, hc.merge[branchIndex,1], b1)
    b2 = _getBranchMembers(hc, hc.merge[branchIndex,2], b2)
    ord = copy(hc.order)
    i1 = findall(in(b1), ord)
    i2 = findall(in(b2), ord)
    if minimum(i1) > minimum(i2)
        tmp = i1; i1 = i2; i2 = tmp
        tmp = b1; b1 = b2; b2 = tmp
    end
    bidx = 1:(minimum(i1)-1)
    if length(bidx) > 0 && bidx[end] < bidx[1]
        bidx = Int[]
    end
    eidx = (maximum(i2)+1):length(ord)
    if length(eidx) > 0 && eidx[1] > length(ord)
        eidx = Int[]
    end
    neword = vcat(ord[bidx], ord[i2], ord[i1], ord[eidx])
    hc.order = neword
    hc
end

function chooseTopHubInEachModule(datExpr::AbstractMatrix{Float64}, colorh;
                                 omitColors="grey", power::Real=2, type::AbstractString="signed")
    modules = sort(unique(collect(colorh)))
    if omitColors !== nothing && !(omitColors isa AbstractVector{<:Missing})
        om = omitColors isa AbstractVector ? omitColors : [omitColors]
        modules = [m for m in modules if !(m in om)]
    end
    isIndex = colnames(datExpr) === nothing
    hubs = Dict{Any,Any}()
    for m in modules
        cols = findall(colorh .== m)
        sub = datExpr[:, cols]
        adj = adjacency(sub; type=type, power=power)
        hub_idx = argmax(vec(sum(adj, dims=1)))
        hub_name = size(datExpr,2) >= 1 ? (names(datExpr) === nothing ? cols[hub_idx] : names(datExpr)[cols[hub_idx]]) : cols[hub_idx]
        hubs[m] = hub_name
    end
    hubs
end

function chooseOneHubInEachModule(datExpr::AbstractMatrix{Float64}, colorh;
                                 numGenes::Int=100, omitColors="grey", power::Real=2, type::AbstractString="signed")
    numGenes = max(round(Int, numGenes), 2)
    modules = sort(unique(collect(colorh)))
    if omitColors !== nothing
        om = omitColors isa AbstractVector ? omitColors : [omitColors]
        modules = [m for m in modules if !(m in om)]
    end
    colorCounts = Dict(m => count(==(m), colorh) for m in modules)
    keep = Int[]
    for m in modules
        inMod = findall(colorh .== m)
        num = min(numGenes, length(inMod))
        # sample without replacement
        sampled = inMod[randperm(length(inMod))[1:num]]
        append!(keep, sampled)
    end
    colorh2 = colorh[keep]
    datExpr2 = datExpr[:, keep]
    chooseTopHubInEachModule(datExpr2, colorh2; omitColors=omitColors, power=power, type=type)
end

function orderBranchesUsingHubGenes(hc::HclustResult; datExpr=nothing, colorh=nothing, type::AbstractString="signed",
                                    adj=nothing, iter=nothing, useReflections::Bool=false, allowNonoptimalSwaps::Bool=false)
    hGenes = hc.labels
    if adj === nothing
        genes = chooseOneHubInEachModule(datExpr, colorh; type=type)
        # genes is dict mod->hub; collect hub gene names
        geneList = collect(values(genes))
        adj = adjacency(datExpr[:, [findfirst(==(g), hc.labels) for g in geneList]], type=type, power=(type=="unsigned" ? 2 : 1))  # placeholder
    end
    hc  # return unchanged skeleton; full iterative optimization not ported
end
