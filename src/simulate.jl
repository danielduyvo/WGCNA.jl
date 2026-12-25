# Simulated expression data with a known module structure (R/Functions.R).
#
# Every function draws from R's own random stream, in R's order, so
# `simulateX(...; rng=7)` reproduces `set.seed(7); simulateX(...)`.

const _Rng = Union{RRNG,Integer}

_random_seed() = rand(Int32)

# R indexes matrices with truncated reals; layer positions can be fractional.
_r_index(x::Real) = trunc(Int, x)

"""
    simulateEigengeneNetwork(causeMat, anchorIndex, anchorVectors; noise=1, rng)
        -> (eigengenes, causeMat, levels, anchorIndex)

Vectors that follow the causal relations in `causeMat`, where `causeMat[j, i]` is the effect
of vector `i` on vector `j`. All start as noise of standard deviation `noise` (one value or
one per vector); `anchorVectors` (samples x anchors) are added at `anchorIndex` and their
effects are propagated level by level.

A cycle reachable from the anchors is an error; R never returns. When the anchors have no
children, vectors with other parents are still updated once, as in R.
"""
function simulateEigengeneNetwork(causeMat::AbstractMatrix{<:Real}, anchorIndex, anchorVectors::AbstractVecOrMat{<:Real};
                                  noise=1, rng::_Rng=_random_seed(), verbose::Integer=0, indent::Integer=0)
    r = _as_rrng(rng)
    anchors = collect(Int, anchorIndex)
    A = _colmat(anchorVectors)
    nNodes, nSamples = size(causeMat, 1), size(A, 1)
    length(anchors) == size(A, 2) ||
        throw(ArgumentError("Length of anchorIndex must equal the number of vectors in anchorVectors."))
    sd = length(noise) == 1 ? fill(Float64(first(noise)), nNodes) : Float64.(noise)
    length(sd) == nNodes || throw(ArgumentError("Length of noise must equal the number of nodes in causeMat."))
    N = Matrix{Float64}(undef, nSamples, nNodes)
    for i in 1:nNodes
        N[:, i] = r_rnorm(r, nSamples; sd=sd[i])
    end

    levels = zeros(Int, nNodes)
    children(parents) = [j for j in 1:nNodes if any(p -> causeMat[j, p] != 0, parents)]
    level, next = 0, children(anchors)
    while !isempty(next)
        level += 1
        level > nNodes && throw(ArgumentError("causeMat has a cycle reachable from the anchors."))
        levels[next] .= level
        next = children(next)
    end

    verbose > 0 && println("  "^indent, "Calculating network with ", level, " levels")
    N[:, anchors] = N[:, anchors] .+ A
    for l in (level == 0 ? (1, 0) : 1:level), child in findall(==(l), levels), parent in 1:nNodes
        causeMat[child, parent] == 0 && continue
        N[:, child] = _r_scale(reshape(N[:, child] .+ causeMat[child, parent] .* N[:, parent], :, 1))
    end
    (eigengenes=N, causeMat=causeMat, levels=levels, anchorIndex=anchors)
end

# Signs of `n` genes, every (1/prop)-th negative; R's as.integer(seq(1/prop, by = 1/prop, ...)).
function _gene_signs(n::Int, prop::Real, signed::Bool, len::Real=n)
    s = ones(n)
    (signed || prop == 0) && return s
    for k in 0:(ceil(Int, len * prop) - 1)
        i = trunc(Int, 1 / prop + k * (1 / prop))
        1 <= i <= n && (s[i] = -1.0)
    end
    s
end

"""
    simulateModule(ME, nGenes, nNearGenes=0; minCor=0.3, maxCor=1, corPower=1, signed=false,
                   propNegativeCor=0.3, geneMeans=nothing, rng) -> (datExpr, trueKME)

A module around eigengene `ME`: `nGenes` genes whose correlation with `ME` falls from
`maxCor` to `minCor`, faster for higher `corPower`, then `nNearGenes` with correlation from
0 up to `minCor`. Unless `signed`, a proportion `propNegativeCor` of the genes is negatively
correlated. Columns are standardized, then shifted to `geneMeans`.

`trueKME` holds the simulated correlations (an attribute of the matrix in R). As in R, sign
flips never reach the near-module genes: only their noise is flipped.
"""
function simulateModule(ME::AbstractVector{<:Real}, nGenes::Integer, nNearGenes::Real=0; minCor::Real=0.3,
                        maxCor::Real=1, corPower::Real=1, signed::Bool=false, propNegativeCor::Real=0.3,
                        geneMeans=nothing, rng::_Rng=_random_seed(), verbose::Integer=0, indent::Integer=0)
    nGenes >= 0 && nNearGenes >= 0 || throw(ArgumentError("gene counts must be non-negative."))
    0 <= propNegativeCor <= 1 || throw(ArgumentError("propNegativeCor must be between 0 and 1."))
    r = _as_rrng(rng)
    nSamples = length(ME)
    total = _r_index(nGenes + nNearGenes)
    # simulateSmallLayer can ask for a fractional number of near genes.
    draws = r_rnorm(r, _r_index((nGenes + nNearGenes) * nSamples))
    X = reshape(draws[1:(total * nSamples)], nSamples, total)
    v = var(ME)
    noise(c) = sqrt(v * (1 - c^2) / c^2)

    kME = [maxCor - (i / nGenes)^(1 / corPower) * (maxCor - minCor) for i in 1:nGenes]
    s = _gene_signs(Int(nGenes), propNegativeCor, signed)
    for g in 1:nGenes
        X[:, g] = s[g] .* (ME .+ r_rnorm(r, nSamples; sd=noise(kME[g])))
    end
    near = [i / nNearGenes * minCor for i in 1:_r_index(nNearGenes)]
    s = _gene_signs(length(near), propNegativeCor, signed, nNearGenes)
    for g in eachindex(near)
        X[:, nGenes + g] = ME .+ s[g] .* r_rnorm(r, nSamples; sd=noise(near[g]))
    end
    X = _r_scale(X)
    if geneMeans !== nothing
        m = _gene_means(geneMeans, total)
        X .+= m'
    end
    (datExpr=X, trueKME=vcat(kME, near))
end

function _gene_means(geneMeans, n)
    m = geneMeans === nothing ? zeros(n) : Float64.(vec(collect(geneMeans)))
    length(m) == n || throw(ArgumentError("'geneMeans' must have one entry per gene ($n)."))
    any(isnan, m) && throw(ArgumentError("All entries of 'geneMeans' must be finite."))
    m
end

"""
    simulateSmallLayer(order, nSamples; minCor=0.3, maxCor=0.5, corPower=1, averageModuleSize,
                       averageExpr, moduleSpacing, rng) -> Matrix

A layer of small, weakly expressed modules placed along the genes in `order`. Sizes and
expression strengths are exponentially distributed; `moduleSpacing` is the distance between
module starts in units of module size.
"""
function simulateSmallLayer(order::AbstractVector{<:Integer}, nSamples::Integer; minCor::Real=0.3, maxCor::Real=0.5,
                            corPower::Real=1, averageModuleSize::Real, averageExpr::Real, moduleSpacing::Real,
                            rng::_Rng=_random_seed(), verbose::Integer=0, indent::Integer=0)
    moduleSpacing > 0 || throw(ArgumentError("moduleSpacing must be positive."))
    r = _as_rrng(rng)
    nGenes = length(order)
    X = zeros(Int(nSamples), nGenes)
    verbose > 0 && println("  "^indent, "simulateSmallLayer: average module size ", averageModuleSize,
                           ", average expression ", averageExpr, ", spacing ", moduleSpacing)
    index = 0.0
    while index < nGenes
        size = max(trunc(r_rexp(r; rate=1 / averageModuleSize)), 3.0)
        index + size > nGenes && (size = nGenes - index)
        if size > 2
            strength = r_rexp(r; rate=1 / averageExpr)
            ME = r_rnorm(r, nSamples; sd=strength)
            inside = trunc(Int, size * 2 / 3)
            m = simulateModule(ME, inside, size - inside; minCor=minCor * maxCor, maxCor=maxCor, corPower=corPower, rng=r)
            X[:, [order[_r_index(index + k)] for k in 1:Base.size(m.datExpr, 2)]] = strength .* m.datExpr
        end
        index += size * moduleSpacing
    end
    X
end

"""
    simulateDatExpr(eigengenes, nGenes, modProportions; minCor=0.3, maxCor=1, corPower=1,
                    signed=false, propNegativeCor=0.3, geneMeans=nothing, backgroundNoise=0.1,
                    leaveOut=nothing, nSubmoduleLayers=0, nScatteredModuleLayers=0,
                    averageNGenesInSubmodule=10, averageExprInSubmodule=0.2,
                    submoduleSpacing=2, rng)
        -> (datExpr, setLabels, allLabels, labelOrder, trueKME, trueKME_whichMod)

Expression data (samples x `nGenes`) with one module per column of `eigengenes`.
`modProportions` gives the share of genes in each module, plus a last entry for genes in
none. Part of the rest become near-module genes. `leaveOut` lists modules (indices or a
mask) to replace by noise; `allLabels` still marks them. Labels are ranked by module size,
0 for genes outside modules. The extra layers come from [`simulateSmallLayer`](@ref).
"""
function simulateDatExpr(eigengenes::AbstractMatrix{<:Real}, nGenes::Integer, modProportions::AbstractVector{<:Real};
                         minCor=0.3, maxCor=1, corPower::Real=1, signed::Bool=false, propNegativeCor::Real=0.3,
                         geneMeans=nothing, backgroundNoise::Real=0.1, leaveOut=nothing,
                         nSubmoduleLayers::Integer=0, nScatteredModuleLayers::Integer=0,
                         averageNGenesInSubmodule::Real=10, averageExprInSubmodule::Real=0.2,
                         submoduleSpacing::Real=2, rng::_Rng=_random_seed(), verbose::Integer=1, indent::Integer=0)
    r = _as_rrng(rng)
    nMods, nSamples = length(modProportions) - 1, size(eigengenes, 1)
    perModule(x, name) = length(x) == 1 ? fill(Float64(first(x)), nMods) : length(x) == nMods ? Float64.(x) :
        throw(ArgumentError("$name must have one entry, or one fewer than modProportions."))
    lo, hi = perModule(minCor, "minCor"), perModule(maxCor, "maxCor")
    nMods >= 1 && size(eigengenes, 2) == nMods || throw(ArgumentError(
        "modProportions must have one more entry than 'eigengenes' has columns."))
    means = _gene_means(geneMeans, nGenes)
    Float64(sum(big.(Float64.(modProportions)))) > 1 &&
        throw(ArgumentError("the sum of modProportions must not exceed 1."))

    sizes = trunc.(Int, nGenes .* modProportions)
    proper = sizes[1:nMods]
    near = sum(proper) == 0 ? zeros(Int, nMods) : trunc.(Int, (nGenes - sum(sizes)) .* proper ./ sum(proper))
    simulated = trues(nMods)
    leaveOut === nothing || (simulated[leaveOut] .= false)
    labelOrder = vcat(invperm(sortperm(-modProportions[1:nMods])), 0)     # rank, ties by position

    verbose > 0 && println("  "^indent, "simulateDatExpr: simulating ", nGenes, " genes in ", nMods, " modules.")
    setLabels, allLabels = zeros(Int, nGenes), zeros(Int, nGenes)
    trueKME, whichMod = fill(NaN, nGenes), zeros(Int, nGenes)
    X = reshape(r_rnorm(r, nGenes * nSamples), nSamples, Int(nGenes))
    at = 0
    for mod in 1:nMods
        inside = (at + 1):(at + sizes[mod])
        if simulated[mod]
            all_ = (at + 1):(at + sizes[mod] + near[mod])
            m = simulateModule(eigengenes[:, mod], sizes[mod], near[mod]; minCor=lo[mod], maxCor=hi[mod],
                               corPower=corPower, signed=signed, propNegativeCor=propNegativeCor, rng=r)
            X[:, all_] = m.datExpr
            trueKME[all_] = m.trueKME
            whichMod[all_] .= mod
            setLabels[inside] .= labelOrder[mod]
        end
        allLabels[inside] .= labelOrder[mod]
        at += sizes[mod] + near[mod]
    end

    layer(order) = simulateSmallLayer(order, nSamples; minCor=lo[1], maxCor=hi[1], corPower=corPower,
        averageModuleSize=averageNGenesInSubmodule, averageExpr=averageExprInSubmodule,
        moduleSpacing=submoduleSpacing, rng=r, verbose=verbose - 1, indent=indent + 1)
    for _ in 1:nSubmoduleLayers
        X .+= layer(1:nGenes)
    end
    for _ in 1:nScatteredModuleLayers
        X .+= layer(r_sample(r, nGenes))
    end
    for i in eachindex(X)
        X[i] += r_rnorm(r; sd=backgroundNoise)
    end
    X .+= means' .- mean(X; dims=1)
    (datExpr=X, setLabels=setLabels, allLabels=allLabels, labelOrder=labelOrder,
     trueKME=trueKME, trueKME_whichMod=whichMod)
end

"""
    simulateMultiExpr(eigengenes, nGenes, modProportions; minCor=0.5, leaveOut=nothing,
                      geneMeans=nothing, rng, kwargs...)
        -> (multiExpr, setLabels, allLabels, labelOrder)

[`simulateDatExpr`](@ref) for each set of `eigengenes` (a [`MultiData`](@ref), standardized
first). `leaveOut` is a modules x sets matrix of `Bool`. The labels are matrices with one
column per set. `geneMeans` has one entry per gene, or one column per set; R accepts it
and then ignores it.
"""
function simulateMultiExpr(eigengenes::MultiData, nGenes::Integer, modProportions::AbstractVector{<:Real};
                           minCor=0.5, maxCor=1, corPower::Real=1, backgroundNoise::Real=0.1, leaveOut=nothing,
                           signed::Bool=false, propNegativeCor::Real=0.3, geneMeans=nothing,
                           nSubmoduleLayers::Integer=0, nScatteredModuleLayers::Integer=0,
                           averageNGenesInSubmodule::Real=10, averageExprInSubmodule::Real=0.2,
                           submoduleSpacing::Real=2, rng::_Rng=_random_seed(), verbose::Integer=1, indent::Integer=0)
    r = _as_rrng(rng)
    dims = checkSets(eigengenes)
    n, nMods = dims.nSets, dims.nGenes
    length(modProportions) - 1 == nMods ||
        throw(ArgumentError("Incompatible numbers of modules in 'eigengenes' and 'modProportions'."))
    G = geneMeans === nothing ? zeros(nGenes, n) : _colmat(geneMeans)
    size(G, 2) == 1 && (G = repeat(G, 1, n))
    size(G) == (nGenes, n) || throw(ArgumentError(
        "'geneMeans' must have one row per gene, and one column or one per set."))
    out = leaveOut === nothing ? falses(nMods, n) : leaveOut
    size(out) == (nMods, n) || throw(ArgumentError("'leaveOut' must be a modules x sets matrix."))
    res = [simulateDatExpr(_r_scale(eigengenes[k].data), nGenes, modProportions; minCor=minCor, maxCor=maxCor,
               corPower=corPower, signed=signed, propNegativeCor=propNegativeCor, geneMeans=G[:, k],
               backgroundNoise=backgroundNoise, leaveOut=findall(==(true), out[:, k]),
               nSubmoduleLayers=nSubmoduleLayers, nScatteredModuleLayers=nScatteredModuleLayers,
               averageNGenesInSubmodule=averageNGenesInSubmodule, averageExprInSubmodule=averageExprInSubmodule,
               submoduleSpacing=submoduleSpacing, rng=r, verbose=verbose - 1, indent=indent + 1) for k in 1:n]
    genes = ["Gene.$i" for i in 1:nGenes]
    sets = [DataSet(x.datExpr; rownames=["Sample.$i" for i in axes(x.datExpr, 1)], colnames=genes) for x in res]
    columns(f) = reduce(hcat, [getfield(x, f) for x in res])
    (multiExpr=MultiData(sets, eigengenes.names), setLabels=columns(:setLabels), allLabels=columns(:allLabels),
     labelOrder=columns(:labelOrder))
end

"""
    simulateDatExpr5Modules(; nGenes=2000, colorLabels=["turquoise", "blue", "brown", "yellow", "green"],
        simulateProportions=[0.10, 0.08, 0.06, 0.04, 0.02], MEturquoise, MEblue, MEbrown,
        MEyellow, MEgreen, SDnoise=1, backgroundCor=0.3, rng) -> (datExpr, truemodule, datME)

Five modules around the given eigengenes, the remaining genes being `"grey"` noise that
follows `MEturquoise` with strength `backgroundCor`. Module sizes are rounded and grey
takes what is left; R rounds grey as well and fails when the sizes then do not add up to
`nGenes`.
"""
function simulateDatExpr5Modules(; nGenes::Integer=2000,
        colorLabels=["turquoise", "blue", "brown", "yellow", "green"],
        simulateProportions=[0.10, 0.08, 0.06, 0.04, 0.02], MEturquoise, MEblue, MEbrown, MEyellow, MEgreen,
        SDnoise::Real=1, backgroundCor::Real=0.3, rng::_Rng=_random_seed())
    r = _as_rrng(rng)
    mes = Vector{Float64}[MEturquoise, MEblue, MEbrown, MEyellow, MEgreen]
    allequal(length.(mes)) || throw(ArgumentError("Numbers of samples in module eigengenes (MEs) are not consistent."))
    length(simulateProportions) == 5 == length(colorLabels) ||
        throw(ArgumentError("simulateProportions and colorLabels must have five entries."))
    Float64(sum(big.(Float64.(simulateProportions)))) > 1 &&
        throw(ArgumentError("Sum of module proportions is larger than 1."))
    sizes = round.(Int, nGenes .* simulateProportions)
    sum(sizes) <= nGenes || throw(ArgumentError("the rounded module sizes exceed nGenes."))
    nSamples = length(mes[1])
    X = reshape(r_rnorm(r, nSamples * nGenes; sd=SDnoise), nSamples, Int(nGenes))
    bg = backgroundCor === true ? 0.3 : Float64(backgroundCor)
    bg > 0 && (X .+= bg .* mes[1])
    truemodule, at = fill("grey", nGenes), 0
    for (i, me) in enumerate(mes)
        idx = (at + 1):(at + sizes[i])
        X[:, idx] = simulateModule(me, sizes[i]; corPower=2.5, rng=r).datExpr
        truemodule[idx] .= string(colorLabels[i])
        at += sizes[i]
    end
    (datExpr=X, truemodule=truemodule, datME=reduce(hcat, mes))
end
