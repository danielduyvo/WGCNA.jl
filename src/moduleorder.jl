# Strip a leading "ME" prefix so callers can pass either "MEgrey" or "grey".
function _strip_me_prefix(s::AbstractString)
    t = String(s)
    startswith(t, "ME") ? t[3:end] : t
end

function _clustOrder(distM::AbstractMatrix{<:Real}, levels::Vector{String};
                    greyLast::Bool=true, greyName::AbstractString="MEgrey")
    greyName = _strip_me_prefix(greyName)
    n = size(distM, 1)
    greyInd = findfirst(==(greyName), levels)
    if greyLast && greyInd !== nothing
        clusterMEs = [i != greyInd for i in 1:n]
        if sum(clusterMEs) > 1
            sub = Matrix{Float64}(distM[clusterMEs, clusterMEs])
            hc = hclust(sub; method="average")
            order = hc.order
            if any(order .>= greyInd)
                order[order .>= greyInd] .+= 1
            end
            order = vcat(order, greyInd)
            return order
        elseif n > 1
            if greyInd == 1
                return [2, 1]
            else
                return collect(1:n)
            end
        else
            return collect(1:n)
        end
    else
        if length(distM) > 1
            hc = hclust(Matrix{Float64}(distM); method="average")
            return hc.order
        else
            return collect(1:n)
        end
    end
end

function removeGreyME(MEs::ModuleEigengenes; greyMEName::AbstractString="MEgrey")
    greyLevel = _strip_me_prefix(greyMEName)
    idx = findfirst(==(greyLevel), MEs.levels)
    if idx === nothing
        @warn "removeGreyME: The given grey ME name was not found among the names of given MEs."
        return MEs
    end
    keep = [i for i in 1:size(MEs.eigengenes, 2) if i != idx]
    ModuleEigengenes(MEs.eigengenes[:, keep], MEs.averageExpr[:, keep],
                     MEs.varExplained[:, keep], MEs.nPC,
                     MEs.validMEs[keep], MEs.validColors, MEs.allOK, MEs.allPC,
                     MEs.isPC[keep], MEs.isHub[keep], MEs.validAEs[keep],
                     MEs.allAEOK, MEs.levels[keep])
end

# Single-set orderMEs
function orderMEs(MEs::ModuleEigengenes; greyLast::Bool=true,
                  greyName::AbstractString="MEgrey", orderBy::Int=1,
                  order=nothing, useSets=nothing)
    greyName = _strip_me_prefix(greyName)
    if order === nothing
        corPC = cor(MEs.eigengenes; use="pairwise.complete.obs")
        disPC = 1 .- corPC
        ord = _clustOrder(disPC, MEs.levels; greyLast=greyLast, greyName=greyName)
    else
        ord = Int.(order)
    end
    if length(ord) != size(MEs.eigengenes, 2)
        throw(ArgumentError("orderMEs: given MEs and order have incompatible dimensions."))
    end
    ModuleEigengenes(MEs.eigengenes[:, ord], MEs.averageExpr[:, ord],
                     MEs.varExplained[:, ord], MEs.nPC,
                     MEs.validMEs[ord], MEs.validColors, MEs.allOK, MEs.allPC,
                     MEs.isPC[ord], MEs.isHub[ord], MEs.validAEs[ord],
                     MEs.allAEOK, MEs.levels[ord])
end

# Multi-set orderMEs
function orderMEs(MEs::AbstractVector{ModuleEigengenes}; greyLast::Bool=true,
                  greyName::AbstractString="MEgrey", orderBy::Int=1,
                  order=nothing, useSets=nothing)
    greyName = _strip_me_prefix(greyName)
    nSets = length(MEs)
    if useSets === nothing
        useSets = collect(1:nSets)
    else
        useSets = Int.(useSets)
    end
    if isempty(useSets)
        useSets = collect(1:nSets)
    end
    if !(orderBy in useSets)
        orderBy = useSets[1]
    end
    if order === nothing
        corPC = cor(MEs[orderBy].eigengenes; use="pairwise.complete.obs")
        disPC = 1 .- corPC
        levels = MEs[orderBy].levels
        ord = _clustOrder(disPC, levels; greyLast=greyLast, greyName=greyName)
    else
        ord = Int.(order)
    end
    if length(ord) != size(MEs[orderBy].eigengenes, 2)
        throw(ArgumentError("orderMEs: given MEs and order have incompatible dimensions."))
    end
    ordered = [MEs[s] for s in 1:nSets]
    for set in useSets
        m = MEs[set]
        ordered[set] = ModuleEigengenes(m.eigengenes[:, ord], m.averageExpr[:, ord],
                         m.varExplained[:, ord], m.nPC,
                         m.validMEs[ord], m.validColors, m.allOK, m.allPC,
                         m.isPC[ord], m.isHub[ord], m.validAEs[ord],
                         m.allAEOK, m.levels[ord])
    end
    return ordered
end
