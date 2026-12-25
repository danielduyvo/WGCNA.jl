# Network concepts and conformity (R/networkConcepts.R, R/conformityDecomposition.R): Dong and
# Horvath, BMC Systems Biology 2007, 1:24, and Horvath and Dong, PLoS Comput Biol 2008, 4:e1000117.

# A checked copy of an adjacency matrix with zero diagonal.
function _concept_adjacency(adj)
    A = Matrix{Float64}(adj)
    any(isnan, A) && throw(ArgumentError("There are missing values in the adjacency matrix."))
    checkAdjMat(A; max=Inf)
    size(A, 1) < 3 && throw(ArgumentError("The adjacency matrix has fewer than 3 rows. This network is trivial and will not be evaluated."))
    _setdiag!(A, 0.0)
end

# The vector c for which c*c' best fits `A` (zero diagonal) off the diagonal. R's iteration,
# with its starting point and stopping rule. All 0 for a network without connections.
function _conformity(A::Matrix{Float64}; tol=1e-10)
    maximum(A) < tol && return zeros(size(A, 1))
    k = vec(sum(A; dims=1))
    v = k ./ sqrt(sum(k))
    B, w = copy(A), similar(v)
    while true
        _setdiag!(B, v .^ 2)
        u = _top_eigenvector!(copy(B))
        lambda = dot(u, mul!(w, B, u)) / dot(u, u)
        new = sqrt(lambda) .* abs.(u) ./ norm(u)
        change = maximum(abs, new .- v)
        v = new
        change > tol || return v
    end
end

# Sum of squared differences between `A` and s*a*b', without the diagonal if `same`.
_misfit(A, a, b, s, same) = sum(abs2(A[i, j] - (same && i == j ? 0.0 : s * a[i] * b[j])) for j in axes(A, 2) for i in axes(A, 1))
_factorizability(A, c) = 1 - _misfit(A, c, c, 1.0, true) / sum(abs2, A)

"""
    conformityDecomposition(adj, Cl=nothing)

Approximate a network by a product of node conformities: `A[i,j] ≈ CF[i] * CF[j]`. Returns `A_CF` (the
approximation), `Conformity`, `IntermodularAdjacency` (1) and `Factorizability` (1 for a perfect fit, `NaN` for a
network without connections).

With modules `Cl` conformities are found within each, and the adjacency between modules is a constant times their
product: `IntermodularAdjacency`. This adds `Cl_level` (module names), `IntramodularFactorizability` and
`listConformity`, one entry per module. Single nodes have conformity 0.

R fails if all nodes belong to one module, or if any module lacks connections.
"""
function conformityDecomposition(adj::AbstractMatrix{<:Real}, Cl=nothing)
    A = _concept_adjacency(adj)
    n = size(A, 1)
    if Cl === nothing
        c = _conformity(A)
        return (A_CF=_setdiag!(c * c', 1.0), Conformity=c, IntermodularAdjacency=1.0, Factorizability=_factorizability(A, c))
    end
    length(Cl) == n || throw(ArgumentError("The length of the class assignment Cl does not equal the number of rows of the adjacency matrix."))
    any(_ismiss, Cl) && throw(ArgumentError("Cl must not contain missing values."))
    names, labels = _label_levels(Cl), _r_string.(Cl)
    members = [findall(==(l), labels) for l in names]
    m = length(names)
    parts = map(members) do g
        length(g) == 1 ? [0.0] : length(g) == 2 ? fill(sqrt(A[g[1], g[2]]), 2) : _conformity(A[g, g])
    end
    between, approx, misfit = _setdiag!(zeros(m, m), 1.0), zeros(n, n), 0.0
    for i in 1:m, j in i:m
        B = A[members[i], members[j]]
        if i < j
            scale = (sum(parts[i]) / length(parts[i])) * (sum(parts[j]) / length(parts[j]))
            scale != 0 && (between[i, j] = between[j, i] = sum(B) / length(B) / scale)
        end
        s = between[i, j]
        misfit += (i == j ? 1 : 2) * _misfit(B, parts[i], parts[j], s, i == j)
        approx[members[i], members[j]] = s .* parts[i] .* parts[j]'
        approx[members[j], members[i]] = approx[members[i], members[j]]'
    end
    conformity = zeros(n)
    foreach((g, c) -> conformity[g] = c, members, parts)
    (A_CF=_setdiag!(approx, 1.0), Conformity=conformity, IntermodularAdjacency=between, Factorizability=1 - misfit / sum(abs2, A),
     Cl_level=names, IntramodularFactorizability=[_factorizability(A[g, g], c) for (g, c) in zip(members, parts)], listConformity=parts)
end

# Density, centralization and heterogeneity follow from connectivities alone.
function _global_concepts(k)
    n, s = length(k), sum(k)
    (Density=s / (n * (n - 1)), Centralization=n * (maximum(k) - s / n) / ((n - 1) * (n - 2)),
     Heterogeneity=sqrt(max(n * sum(abs2, k) / s^2 - 1, 0.0)))
end

function _fundamental(A)
    k = vec(sum(A; dims=1))
    merge((Connectivity=k, ScaledConnectivity=k ./ maximum(k), ClusterCoef=clusterCoef(A), MAR=vec(sum(abs2, A; dims=1)) ./ k),
          _global_concepts(k))
end

# Concepts of the network c*c' with zero diagonal, and of the same with diagonal c^2.
function _conformity_concepts(c)
    n = length(c)
    others(f, i) = sum(f(c[j]) for j in 1:n if j != i)
    k = [c[i] * others(identity, i) for i in 1:n]
    cc = map(1:n) do i
        s2 = others(abs2, i)
        (s2^2 - others(x -> x^4, i)) / (others(identity, i)^2 - s2)
    end
    s, sq = sum(c), sum(abs2, c)
    exact = merge((Conformity=c, Connectivity=k, ClusterCoef=cc, MAR=[c[i] * others(abs2, i) / others(identity, i) for i in 1:n]),
                  _global_concepts(k))
    approximate = merge((Conformity=c, Connectivity=s .* c, ClusterCoef=fill((sq / s)^2, n), MAR=c .* (sq / s)), _global_concepts(s .* c))
    exact, approximate
end

function _node_significance(GS, K)
    length(GS) == length(K) || throw(ArgumentError("The length of the node significance GS does not equal the number of rows of the adjacency matrix."))
    g = _numbers(GS)
    (NetworkSignificance=_mean_narm(g), HubNodeSignificance=sum(_nn(g .* K)) / sum(abs2, _nn(K)))
end

"""
    fundamentalNetworkConcepts(adj, GS=nothing)

`Connectivity`, `ScaledConnectivity`, `ClusterCoef` and `MAR` (maximum adjacency ratio) of each node, and `Density`,
`Centralization` and `Heterogeneity` of the network. With node significances `GS`, also `NetworkSignificance`, their mean, and
`HubNodeSignificance`, their slope on scaled connectivity. The diagonal of `adj` is ignored.
"""
function fundamentalNetworkConcepts(adj::AbstractMatrix{<:Real}, GS=nothing)
    f = _fundamental(_concept_adjacency(adj))
    GS === nothing ? f : merge(f, _node_significance(GS, f.ScaledConnectivity))
end

"""
    conformityBasedNetworkConcepts(adj, GS=nothing)
        -> (Factorizability, fundamentalNCs, conformityBasedNCs, approximateConformityBasedNCs)

The concepts of [`fundamentalNetworkConcepts`](@ref) next to those of the approximating network of
[`conformityDecomposition`](@ref), exactly and in the simplified form for large networks. All three groups use the same field
names, where R adds `.CF` and `.CF.App`. The significances from `GS` are in `fundamentalNCs`; R puts them in a separate
`FundamentalNC`. For a network without connections R fails, and here ratios are `NaN`.
"""
function conformityBasedNetworkConcepts(adj::AbstractMatrix{<:Real}, GS=nothing)
    A = _concept_adjacency(adj)
    f, c = _fundamental(A), _conformity(A)
    GS === nothing || (f = merge(f, _node_significance(GS, f.ScaledConnectivity)))
    exact, approximate = _conformity_concepts(c)
    (Factorizability=_factorizability(A, c), fundamentalNCs=f, conformityBasedNCs=exact, approximateConformityBasedNCs=approximate)
end

"""
    networkConcepts(datExpr; power=1, trait=nothing, networkType="unsigned")

Concepts of the network of the genes in `datExpr`, usually one module. `Summary` is a matrix whose rows are density,
centralization, heterogeneity, mean cluster coefficient and mean connectivity, and whose columns are the fundamental concept and
its versions based on the eigengene, on conformity, and approximately on conformity (names in `SummaryRows` and
`SummaryColumns`). Also `Size`, `Factorizability`, `Eigengene`, `VarExplained`, `Conformity`, `ClusterCoef`, `Connectivity`, `MAR` and
`ConformityE`, the correlation with the eigengene to the given power.

A sample `trait` adds `GS`, `GSE`, and `Significance`: module, hub gene and eigengene significance (rows), fundamental and based on
the eigengene (columns).

`VarExplained` is the proportion of variance explained by the eigengene; R returns the average expression under that name.
"""
function networkConcepts(datExpr::AbstractMatrix{<:Real}; power::Real=1, trait=nothing, networkType::AbstractString="unsigned")
    networkType in ("unsigned", "signed", "signed hybrid") || throw(ArgumentError(
        "Unrecognized networkType \"$networkType\"; use \"unsigned\", \"signed\" or \"signed hybrid\"."))
    X = Matrix{Float64}(datExpr)
    n = size(X, 2)
    C = _cor(X)
    A = networkType == "unsigned" ? abs.(C) .^ power : networkType == "signed" ? ((C .+ 1) ./ 2) .^ power : max.(C, 0.0) .^ power
    A = _concept_adjacency(A)
    f, c = _fundamental(A), _conformity(A)
    exact, approximate = _conformity_concepts(c)
    me = moduleEigengenes(X, ones(Int, n))
    E = me.eigengenes[:, 1:1]
    e = abs.(vec(_cor(X, E))) .^ power
    kE = sum(e) .* e
    byEigengene = merge((Connectivity=kE, ClusterCoef=[(sum(abs2, e) / sum(e))^2]), _global_concepts(kE))
    average(v) = sum(v) / length(v)
    column(x) = [x.Density, x.Centralization, x.Heterogeneity, average(x.ClusterCoef), average(x.Connectivity)]
    out = (Summary=reduce(hcat, column.((f, byEigengene, exact, approximate))),
           SummaryRows=["Density", "Centralization", "Heterogeneity", "Mean ClusterCoef", "Mean Connectivity"],
           SummaryColumns=["Fundamental", "Eigengene-based", "Conformity-Based", "Approximate Conformity-based"],
           Size=n, Factorizability=_factorizability(A, c), Eigengene=vec(E), VarExplained=me.varExplained[1, 1], Conformity=c,
           ClusterCoef=f.ClusterCoef, Connectivity=f.Connectivity, MAR=f.MAR, ConformityE=e)
    trait === nothing && return out
    y = _colmat(_numbers(trait))
    es = abs(_cor(y, E)[1])^power
    GS = abs.(vec(_cor(X, y))) .^ power
    GSE = e .* es
    hub(g, k) = (K = k ./ maximum(k); sum(g .* K) / sum(abs2, K))
    merge(out, (GS=GS, GSE=GSE, Significance=[average(GS) average(GSE); hub(GS, f.Connectivity) hub(GSE, kE); es NaN]))
end
