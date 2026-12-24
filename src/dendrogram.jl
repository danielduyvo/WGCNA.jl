# Dendrogram adjustment and hub genes (R/dendrogramAdjustmentFunctions.R).

# Resolve a gene given by label, or by position in the plotted order, to its leaf.
function _leaf(hc::HclustResult, g)
    n = length(hc.order)
    if g isa Integer
        1 <= g <= n || throw(ArgumentError("gene position $g is not between 1 and $n."))
        return hc.order[g]
    end
    i = findfirst(==(string(g)), hc.labels)
    i === nothing && throw(ArgumentError("gene \"$g\" is not among the tree labels."))
    i
end

function _branch_members(hc::HclustResult, node::Int)
    node < 0 && return [-node]
    out, stack = Int[], [hc.merge[node, 2], hc.merge[node, 1]]
    while !isempty(stack)
        k = pop!(stack)
        k < 0 ? push!(out, -k) : push!(stack, hc.merge[k, 2], hc.merge[k, 1])
    end
    out
end

# Merge steps from a leaf to the root.
function _ancestors(hc::HclustResult, leaf::Int)
    path, node = Int[], -leaf
    for s in axes(hc.merge, 1)       # a parent always comes after its children
        if hc.merge[s, 1] == node || hc.merge[s, 2] == node
            push!(path, s)
            node = s
        end
    end
    path
end

# The step joining two leaves. R searches for the joining *height* and breaks when
# heights tie; the step itself is unambiguous.
function _joining_step(hc::HclustResult, a::Int, b::Int)
    a == b && throw(ArgumentError("the two genes must differ."))
    pb = Set(_ancestors(hc, b))
    first(s for s in _ancestors(hc, a) if s in pb)
end

_with_order(hc::HclustResult, order) =
    HclustResult(hc.merge, hc.height, order, hc.labels, hc.method, hc.distmethod)

"""
    selectBranch(hierTOM, g1, g2) -> leaves

Leaves of the branch containing `g1` at the point where `g1` and `g2` join. Genes are
tree labels, or integer positions in the plotted order; the result indexes the original
objects. Unlike R, an unlabelled tree works and an unknown gene is an error.

As in R, when `g1` itself is a single leaf joined at that point, the *other* branch is
returned (see `docs/upstream_bugs.md`).
"""
function selectBranch(hierTOM::HclustResult, g1, g2)
    a, b = _leaf(hierTOM, g1), _leaf(hierTOM, g2)
    s = _joining_step(hierTOM, a, b)
    left, right = hierTOM.merge[s, 1], hierTOM.merge[s, 2]
    _branch_members(hierTOM, left in _ancestors(hierTOM, a) ? left : right)
end

"""
    reflectBranch(hierTOM, g1, g2; both=false) -> HclustResult

Reverse the plotted order of the branch [`selectBranch`](@ref) returns, or, with `both`,
of the whole branch joining `g1` and `g2`.
"""
function reflectBranch(hierTOM::HclustResult, g1, g2; both::Bool=false)
    b = Set(selectBranch(hierTOM, g1, g2))
    both && union!(b, selectBranch(hierTOM, g2, g1))
    ord = copy(hierTOM.order)
    i = findall(in(b), ord)
    ord[i] = ord[reverse(i)]
    _with_order(hierTOM, ord)
end

"""
    swapTwoBranches(hierTOM, g1, g2) -> HclustResult

Exchange the two branches that meet where `g1` and `g2` join.
"""
function swapTwoBranches(hierTOM::HclustResult, g1, g2)
    s = _joining_step(hierTOM, _leaf(hierTOM, g1), _leaf(hierTOM, g2))
    left = Set(_branch_members(hierTOM, hierTOM.merge[s, 1]))
    right = Set(_branch_members(hierTOM, hierTOM.merge[s, 2]))
    ord = copy(hierTOM.order)
    i1, i2 = findall(in(left), ord), findall(in(right), ord)
    first(i1) > first(i2) && ((i1, i2) = (i2, i1))
    ord[first(i1):last(i2)] = ord[vcat(i2, i1)]
    _with_order(hierTOM, ord)
end

function _hub_modules(colorh, omitColors)
    omit = omitColors === nothing ? () : omitColors isa AbstractVector ? omitColors : (omitColors,)
    [m for m in sort(unique(colorh)) if !(m in omit)]
end

"""
    chooseTopHubInEachModule(datExpr, colorh; omitColors="grey", power=2, type="signed",
                             geneNames=nothing, kwargs...) -> Vector{Pair}

The most connected gene of each module, as `module => gene`, where a gene is its column
number or its entry in `geneNames`. Further keywords go to [`adjacency`](@ref). A module
with a single gene returns that gene, where R fails.
"""
function chooseTopHubInEachModule(datExpr::AbstractMatrix{<:Real}, colorh::AbstractVector;
                                  omitColors="grey", power::Real=2, type::AbstractString="signed",
                                  geneNames=nothing, kwargs...)
    X = Matrix{Float64}(datExpr)
    length(colorh) == size(X, 2) || throw(ArgumentError("colorh must have one entry per column of datExpr."))
    ids = geneNames === nothing ? collect(1:size(X, 2)) : collect(geneNames)
    map(_hub_modules(colorh, omitColors)) do m
        cols = findall(==(m), colorh)
        length(cols) == 1 && return m => ids[cols[1]]
        hub = _which_max(vec(sum(adjacency(X[:, cols]; power=power, type=type, kwargs...); dims=2)))
        hub == 0 && throw(ArgumentError("connectivity is undefined for every gene of module $m."))
        m => ids[cols[hub]]
    end
end

"""
    chooseOneHubInEachModule(datExpr, colorh; numGenes=100, omitColors="grey", power=2,
                             type="signed", geneNames=nothing, rng=54321, kwargs...)

[`chooseTopHubInEachModule`](@ref) on at most `numGenes` random genes per module. `rng`
is a seed or an [`RRNG`](@ref); R uses its global stream, so `rng=s` matches `set.seed(s)`.
"""
function chooseOneHubInEachModule(datExpr::AbstractMatrix{<:Real}, colorh::AbstractVector;
                                  numGenes::Real=100, omitColors="grey", power::Real=2,
                                  type::AbstractString="signed", geneNames=nothing,
                                  rng::Union{Integer,RRNG}=54321, kwargs...)
    r = _as_rrng(rng)
    num = max(round(Int, numGenes), 2)
    keep = Int[]
    for m in _hub_modules(colorh, omitColors)
        idx = findall(==(m), colorh)
        append!(keep, idx[r_sample(r, length(idx), min(num, length(idx)))])
    end
    ids = geneNames === nothing ? keep : collect(geneNames)[keep]
    chooseTopHubInEachModule(datExpr[:, keep], colorh[keep]; omitColors=omitColors, power=power,
                             type=type, geneNames=ids, kwargs...)
end

# sum(diag(adj[1:(n-1), 2:n])). For n == 2 R's diag() receives a scalar and returns an
# identity matrix of that size, hence the floor.
_superdiagonal_sum(A) =
    size(A, 1) == 2 ? floor(A[1, 2]) : sum(A[i, i + 1] for i in 1:(size(A, 1) - 1); init=0.0)

"""
    orderBranchesUsingHubGenes(hierTOM; datExpr=nothing, colorh=nothing, type="signed",
        adj=nothing, genes=nothing, iter=nothing, useReflections=false,
        allowNonoptimalSwaps=false, rng=54321)

Randomly swap (or reflect) branches of a labelled tree so that hub genes with high mutual
adjacency end up adjacent. Give either `datExpr` and `colorh`, whose columns follow the
tree labels, or `adj` with the `genes` labelling it. Returns `(geneTree, changeLog)`; the
log is empty if nothing improved, where R fails.
"""
function orderBranchesUsingHubGenes(hierTOM::HclustResult; datExpr=nothing, colorh=nothing,
        type::AbstractString="signed", adj=nothing, genes=nothing, iter=nothing,
        useReflections::Bool=false, allowNonoptimalSwaps::Bool=false,
        rng::Union{Integer,RRNG}=54321)
    labels = hierTOM.labels
    isempty(labels) && throw(ArgumentError("hierTOM must have labels."))
    r = _as_rrng(rng)
    if adj === nothing
        datExpr === nothing || colorh === nothing ?
            throw(ArgumentError("give either adj and genes, or datExpr and colorh.")) : nothing
        size(datExpr, 2) == length(labels) ||
            throw(ArgumentError("columns of datExpr must correspond to the tree labels."))
        cols = last.(chooseOneHubInEachModule(datExpr, colorh; type=type, rng=r))
        genes = labels[cols]
        adj = adjacency(Matrix{Float64}(datExpr[:, cols]); type=type, power=type == "unsigned" ? 1 : 2)
    else
        genes === nothing && throw(ArgumentError("genes must label the rows of adj."))
        genes = string.(genes)
    end
    issubset(genes, labels) || throw(ArgumentError("All genes in the adjacency must also be in the gene tree."))
    length(genes) >= 2 || throw(ArgumentError("at least two hub genes are needed."))

    at = Dict(g => i for (i, g) in enumerate(genes))
    genes = [g for g in labels if haskey(at, g)]
    pos = [at[g] for g in genes]             # current order, as rows of adj
    A = Matrix{Float64}(adj)
    niter = iter === nothing ? length(genes)^2 : Int(iter)
    log = NamedTuple{(:iter, :swap, :gene1, :gene2, :oldScore, :newScore),
                     Tuple{Int,String,String,String,Float64,Float64}}[]
    tree = hierTOM
    for i in 1:niter
        swap = useReflections ? r_sample(r, 2, 1)[1] == 2 : true
        g = genes[r_sample(r, length(genes), 2)]
        new = swap ? swapTwoBranches(tree, g[1], g[2]) : reflectBranch(tree, g[1], g[2]; both=true)
        npos = [at[labels[k]] for k in new.order if haskey(at, labels[k])]
        old, score = _superdiagonal_sum(A[pos, pos]), _superdiagonal_sum(A[npos, npos])
        anyway = allowNonoptimalSwaps ? (1 - i / niter)^3 / 3 + 0.001 : 0.0
        lucky = r_sample(r, 1000, 1)[1] / 1000 < anyway      # always drawn, as in R
        if score > old || lucky
            tree, pos = new, npos
            push!(log, (iter=i, swap=swap ? "Swap" : "Reflect", gene1=g[1], gene2=g[2],
                        oldScore=old, newScore=score))
        end
    end
    (geneTree=tree, changeLog=log)
end
