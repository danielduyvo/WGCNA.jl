# Module preservation (R/modulePreservation.R): statistics of how well the modules of a
# reference network hold together in a test network, with permutation Z scores.
#
# R draws every random number of the serial calculation from one stream, and none of the
# draws depend on the data. So all index sets are drawn first, in R's order, and the
# permutations then run on any number of threads with the same results as serial R.

const _QUALITY_EXPR = ["propVarExplained", "meanSignAwareKME", "separability", "meanSignAwareCorDat", "meanAdj", "meanClusterCoeff", "meanMAR"]
const _QUALITY_ADJ = ["propVarExplained", "meanKIM", "separability", "meanSignAwareCorDat", "meanAdj", "meanClusterCoeff", "meanMAR"]
const _ACCURACY = ["accuracy", "minusLogFisherP", "coClustering"]
const _N_REG = 20       # 7 quality + 7 density + 6 connectivity statistics

# ----------------------------------------------------------------------------
# Labels against labels
# ----------------------------------------------------------------------------

# R's choose(n, k) for a whole number n >= 0.
function _choose(n::Real, k::Integer)
    r = 1.0
    for j in 1:k
        r *= (n - j + 1) / j
    end
    round(r)
end

_codes(labels, levels) = (at = Dict(l => i for (i, l) in enumerate(levels)); Int[at[l] for l in labels])

function _count_table(a::Vector{Int}, b::Vector{Int}, na::Int, nb::Int)
    T = zeros(Int, na, nb)
    for i in eachindex(a, b)
        T[a[i], b[i]] += 1
    end
    T
end

# Accuracy, -log10 of the best Fisher p-value and co-clustering of each reference module.
# `greyT`, `greyR` index the unassigned level, or are 0.
function _accuracy(test::Vector{Int}, ref::Vector{Int}, nT::Int, nR::Int, greyT::Int, greyR::Int, tuplet::Int)
    T = _count_table(test, ref, nT, nR)
    rows, sizes, n = vec(sum(T; dims=2)), vec(sum(T; dims=1)), length(ref)
    minusLogP(i, j) = -log10(max(T[i, j] > 0 ? _phyper_upper(T[i, j] - 1, rows[i], n - rows[i], sizes[j]) : 1.0, 1e-200))
    A = fill(NaN, nR, 3)
    proper = [i for i in 1:nT if i != greyT]
    for j in 1:nR
        best = 0
        if j != greyR && !isempty(proper)
            best = maximum(T[i, j] for i in proper)
            A[j, 2] = maximum(minusLogP(i, j) for i in proper)
            A[j, 3] = sum(_choose(T[i, j], tuplet) for i in proper) / _choose(sizes[j], tuplet)
        elseif j == greyR && greyT != 0
            best = T[greyT, j]
            A[j, 2] = minusLogP(greyT, j)
            A[j, 3] = _choose(best, tuplet) / _choose(sizes[j], tuplet)
        end
        A[j, 1] = best / sizes[j]
    end
    A
end

# ----------------------------------------------------------------------------
# Numeric kernels
# ----------------------------------------------------------------------------

# Correlation of two vectors exactly as `cor` computes it.
function _vector_cor(x::AbstractVector{Float64}, y::AbstractVector{Float64})
    (any(isnan, x) || any(isnan, y)) && return clamp(_basic2varCor(x, y)[1], -1.0, 1.0)
    a, _, badx = _prepareColCor(x)
    b, _, bady = _prepareColCor(y)
    badx || bady ? NaN : clamp(dot(a, b), -1.0, 1.0)
end

# Adjacency of a correlation, with R's fixed powers: 6, or 12 for a signed network.
function _adj_of!(A::AbstractMatrix{Float64}, C::AbstractMatrix{Float64}, type::Int)
    if type == 1
        @inbounds @simd for i in eachindex(A, C)
            r2 = C[i] * C[i]
            A[i] = r2 * r2 * r2
        end
    elseif type == 2
        @inbounds @simd for i in eachindex(A, C)
            s = (1 + C[i]) / 2
            s3 = s * s * s
            A[i] = (s3 * s3) * (s3 * s3)
        end
    else
        @inbounds @simd for i in eachindex(A, C)
            r = C[i]
            r2 = r * r
            A[i] = ifelse(r < 0, 0.0, r2 * r2 * r2)
        end
    end
    A
end

# Mean of the entries below the diagonal, without missing ones.
function _lower_mean(M::AbstractMatrix{Float64})
    s, n, k = 0.0, 0, size(M, 1)
    @inbounds for j in 1:k
        t, c = 0.0, 0
        @simd for i in (j + 1):k
            v = M[i, j]
            ok = !isnan(v)
            t += ifelse(ok, v, 0.0)
            c += ok
        end
        s += t
        n += c
    end
    n == 0 ? NaN : s / n
end

# For a correlation matrix C and reference R: the mean below the diagonal of sign(R) * C.
function _lower_mean_signed(R::AbstractMatrix{Float64}, C::AbstractMatrix{Float64})
    s, n, k = 0.0, 0, size(C, 1)
    @inbounds for j in 1:k
        t, c = 0.0, 0
        @simd for i in (j + 1):k
            r, v = R[i, j], C[i, j]
            ok = !(isnan(v) | isnan(r))
            t += ifelse(ok & (r != 0), copysign(1.0, r) * v, 0.0)
            c += ok
        end
        s += t
        n += c
    end
    n == 0 ? NaN : s / n
end

# Pearson correlation of the entries below the diagonals.
function _lower_cor(X::AbstractMatrix{Float64}, Y::AbstractMatrix{Float64})
    k = size(X, 1)
    n = 0
    sx = sy = sxx = syy = sxy = 0.0
    @inbounds for j in 1:k
        c = 0
        a = b = aa = bb = ab = 0.0
        @simd for i in (j + 1):k
            x, y = X[i, j], Y[i, j]
            ok = !(isnan(x) | isnan(y))
            x, y = ifelse(ok, x, 0.0), ifelse(ok, y, 0.0)
            c += ok
            a += x; b += y
            aa += x * x; bb += y * y; ab += x * y
        end
        n += c
        sx += a; sy += b; sxx += aa; syy += bb; sxy += ab
    end
    n < 2 && return NaN
    vx, vy = sxx - sx * sx / n, syy - sy * sy / n
    vx > 0 && vy > 0 ? clamp((sxy - sx * sy / n) / sqrt(vx * vy), -1.0, 1.0) : NaN
end
_lower_entries(M) = [M[i, j] for j in axes(M, 2) for i in (j + 1):size(M, 1)]

# Connectivity (column sums without the diagonal and missing entries) and the maximum adjacency
# ratio sum(a^2) / sum(a). R sums with the diagonal, taken to be 1, and then subtracts 1, losing
# the digits of small adjacencies; as there, the ratio is missing when they vanish next to 1.
function _connectivity_and_mar(A::AbstractMatrix{Float64})
    k = size(A, 1)
    s, q = zeros(k), zeros(k)
    @inbounds for i in 1:k
        @simd for j in 1:k
            a = ifelse(i == j, 0.0, A[j, i])
            s[j] += a
            q[j] += a * a
        end
    end
    mar = [1 + d == 1 ? NaN : q[j] / d for (j, d) in enumerate(s)]
    # A gene without any correlations, not even its own, still loses the 1.
    any(isnan, s) && (s = [sum(A[i, j] for i in 1:k if i != j && !isnan(A[i, j]); init=0.0) - isnan(A[j, j]) for j in 1:k])
    s, mar
end

# Clustering coefficients. Paths may use the gene's own unit diagonal, as in R, which adds the
# diagonal in first and removes part of it afterwards, again losing digits.
function _cluster_coeff(A::AbstractMatrix{Float64})
    A0 = copy(A)
    _setdiag!(A0, 0.0)
    B = A0 * A0
    map(axes(A, 2)) do j
        a, d = view(A0, :, j), A[j, j]
        s, q = sum(a), sum(abs2, a)
        edges = s^2 + 2d * s - q
        edges == 0 ? 0.0 : (dot(view(B, :, j), a) + 2d * q) / edges
    end
end

# The eigenvector for the largest eigenvalue of a symmetric positive semidefinite matrix.
# Lanczos with full reorthogonalization; the matrix is overwritten only by the fallback.
function _top_eigenvector!(G::AbstractMatrix{Float64})
    k = size(G, 1)
    k > 60 && (v = _lanczos_top(G); v === nothing || return v)
    vec(LinearAlgebra.LAPACK.syevr!('V', 'I', 'U', G, 0.0, 0.0, k, k, -1.0)[2])
end
function _lanczos_top(G::AbstractMatrix{Float64}; maxit::Int=48)
    k = size(G, 1)
    Q, w = Matrix{Float64}(undef, k, maxit + 1), Vector{Float64}(undef, k)
    # Start from the column of the largest diagonal entry, which leans towards the answer.
    q = Q[:, 1] = G[:, argmax(view(G, LinearAlgebra.diagind(G)))]
    nrm = norm(q)
    (isfinite(nrm) && nrm > 0) || return nothing
    Q[:, 1] ./= nrm
    al, be = Float64[], Float64[]
    for m in 1:maxit
        LinearAlgebra.BLAS.symv!('U', 1.0, G, view(Q, :, m), 0.0, w)
        push!(al, dot(view(Q, :, m), w))
        P = view(Q, :, 1:m)
        for _ in 1:2
            mul!(w, P, P' * w, -1.0, 1.0)
        end
        b = norm(w)
        if m >= 8 && m % 4 == 0 || b <= 1e-15 * al[1]
            E = LinearAlgebra.eigen(LinearAlgebra.SymTridiagonal(copy(al), copy(be)))
            y = E.vectors[:, m]
            gap = m > 1 ? E.values[m] - E.values[m - 1] : E.values[m]
            # Error of the vector: residual over the distance to the next eigenvalue.
            b * abs(y[m]) <= 2e-15 * max(gap, 0.0) && b > 1e-15 * al[1] && return P * y
            b <= 1e-15 * al[1] && return nothing        # invariant subspace: let LAPACK decide
        end
        push!(be, b)
        @views Q[:, m + 1] .= w ./ b
    end
    nothing
end

# ----------------------------------------------------------------------------
# One pair of networks
# ----------------------------------------------------------------------------

# Expression data of one set, with its columns standardized once.
struct _ExprSide
    X::Matrix{Float64}
    W::Union{Nothing,Matrix{Float64}}
    plain::Vector{Bool}                 # columns with variance and without missing entries
    Z::Matrix{Float64}                  # centred columns of unit length, for the eigengenes
    prep                                # columns as the correlation function prepares them, or nothing
    fewSamples::Vector{Int}             # genes seen in fewer than 4 samples
end

struct _PreservationOptions
    fn::Function
    fnOptions::NamedTuple
    isCor::Bool                         # Pearson correlation with its default options
    fnName::String
    quick::Float64
    type::Int                           # 1 unsigned, 2 signed, 3 signed hybrid
    densityOnly::Bool
    allKIM::Bool
    clusterCoeff::Bool
    exact::Bool                         # expression (true) or adjacency input
end

# Whether correlations of any columns follow from columns prepared one at a time.
_preparable(o) = o.isCor || (o.fn === bicor && !_all_obs(get(o.fnOptions, :use, "p")) && issubset(keys(o.fnOptions), (:use, :maxPOutliers, :pearsonFallback)) &&
    get(o.fnOptions, :pearsonFallback, "individual") != "all")

function _ExprSide(X::Matrix{Float64}, W, o::_PreservationOptions)
    P = _cor_prepare(X, nothing, false)
    prep = !_preparable(o) ? nothing : o.fn === cor ? (W === nothing ? P : _cor_prepare(X, W, false)) :
        _bicor_prepare(X, Float64(get(o.fnOptions, :maxPOutliers, 1)),
                       _bicor_args("pairwise.complete.obs", 1, get(o.fnOptions, :pearsonFallback, "individual"), 0, false), false, 1)
    few = [j for j in axes(X, 2) if count(!isnan, view(X, :, j)) < 4]
    _ExprSide(X, W, (P.nNA .== 0) .& .!P.invalid, P.M, prep, few)
end

function _clamp_cor!(C::Matrix{Float64})
    @inbounds @simd for i in eachindex(C)
        v = C[i]
        C[i] = ifelse(v > 1, 1.0, ifelse(v < -1, -1.0, v))
    end
    C
end

# Correlations among the columns `idx`. The diagonal is made exactly 1, or it would spoil the
# connectivities of genes with very small adjacencies.
function _module_cor(s::_ExprSide, idx, o)
    C = _module_cor_raw(s, idx, o)
    for i in axes(C, 1)
        isnan(C[i, i]) || (C[i, i] = 1.0)
    end
    C
end
function _module_cor_raw(s::_ExprSide, idx, o)
    if s.prep !== nothing && all(j -> s.prep.nNA[j] <= trunc(Int, o.quick * size(s.X, 1)), idx)
        P = s.prep.M[:, idx]
        C = Matrix{Float64}(undef, length(idx), length(idx))
        mul!(C, transpose(P), P)
        _clamp_cor!(C)
        for (i, j) in enumerate(idx)
            s.prep.invalid[j] && (C[i, :] .= NaN; C[:, i] .= NaN)
        end
        return C
    end
    s.W === nothing ? _pairwise(o.fn)(s.X[:, idx]; o.fnOptions..., quick=o.quick) :
                      _pairwise(o.fn)(s.X[:, idx]; o.fnOptions..., quick=o.quick, weights_x=s.W[:, idx])
end

# Eigengene of the genes `idx`, equal to that of `moduleEigengenes`.
function _module_eigengene(s::_ExprSide, idx)
    all(view(s.plain, idx)) || return moduleEigengenes(s.X[:, idx], fill("m", length(idx))).eigengenes[:, 1]
    Z = s.Z[:, idx]
    n, k = size(Z)
    G = k < n ? transpose(Z) * Z : Z * transpose(Z)
    v = _top_eigenvector!(G)
    k < n && (v = Z * v)
    v ./= norm(v)
    dot(vec(sum(Z; dims=2)), v) < 0 ? -v : v
end

# Correlation of every gene with the eigengenes, as signedKME gives it.
function _kme(s::_ExprSide, ME::Matrix{Float64}, o)
    K = if s.prep !== nothing && s.W === nothing
        E = o.fn === cor ? _cor_prepare(ME, nothing, false) :
            _bicor_prepare(ME, Float64(get(o.fnOptions, :maxPOutliers, 1)), s.prep.fallback, false, 1)
        R = Matrix{Float64}(undef, size(s.X, 2), size(ME, 2))
        mul!(R, transpose(s.prep.M), E.M)
        o.fn === cor ? _cor_slow!(R, s.X, ME, nothing, nothing, s.prep, E, false, false, 0, true, 1) :
            _bicor_slow!(R, s.X, ME, s.prep, E, Float64(get(o.fnOptions, :maxPOutliers, 1)), 0, true, 1)
        _finalize_cross!(R, s.prep.invalid, E.invalid)
    else
        s.W === nothing ? _pairwise(o.fn)(s.X, ME; o.fnOptions...) : _pairwise(o.fn)(s.X, ME; o.fnOptions..., weights_x=s.W)
    end
    isempty(s.fewSamples) || (K[s.fewSamples, :] .= NaN)
    K
end

_assoc(o, x, y) = o.isCor ? _vector_cor(x, y) : _pairwise(o.fn)(_colmat(x), _colmat(y); o.fnOptions...)[1]
_assoc_lower(o, X, Y) = o.isCor ? _lower_cor(X, Y) : size(X, 1) < 2 ? NaN : _assoc(o, _lower_entries(X), _lower_entries(Y))

# The genes behind each position of the three data sets that R assembles for one
# evaluation: the module genes, then those of the random "gold" module.
struct _Draw
    acc1::Vector{Int}       # permutations of the labels for the accuracy statistics
    acc2::Vector{Int}
    ref::Vector{Int}
    refP::Vector{Int}
    test::Vector{Int}
    code::Vector{Int}       # module of each position
end

# Draw one evaluation in R's order. `code` gives each gene's module, and `order` the modules
# (without gold) in the order in which R cuts down large ones.
function _draw(rng, code::Vector{Int}, order::Vector{Int}, gold::Int, goldSize::Int, maxModuleSize::Int, permute::Bool)
    p = length(code)
    acc1 = permute ? r_sample(rng, p) : collect(1:p)
    acc2 = permute ? acc1[r_sample(rng, p)] : acc1
    goldR = r_sample(rng, p, goldSize)
    goldT = permute ? r_sample(rng, p, goldSize) : goldR
    kept = trues(p)
    for m in order
        genes = findall(==(m), code)
        if length(genes) > maxModuleSize
            kept[genes] .= false
            kept[genes[r_sample(rng, length(genes), maxModuleSize)]] .= true
        end
    end
    keep = findall(kept)
    if permute
        perm = r_sample(rng, length(keep))
        refP = keep[perm]
        # If any module was cut down, R permutes the first genes of the test data here,
        # not the kept ones.
        test = perm
    else
        refP = test = keep
    end
    _Draw(acc1, acc2, vcat(keep, goldR), vcat(refP, goldT), vcat(test, goldT), vcat(code[keep], fill(gold, goldSize)))
end

# What the reference contributes to the connectivity statistics of one module. It is the
# same in every permutation unless the module itself is sampled.
function _reference_module(ref::_ExprSide, idx, o)
    me = _module_eigengene(ref, idx)
    length(idx) > 1 || return (me=me, kme=vec(_kme(ref, _colmat(me), o)), C=zeros(0, 0), kIM=Float64[], mar=Float64[], cc=Float64[])
    C = _module_cor(ref, idx, o)
    A = _adj_of!(similar(C), C, o.type)
    kIM, mar = _connectivity_and_mar(A)
    (me=me, kme=vec(_kme(ref, _colmat(me), o)), C=C, kIM=kIM, mar=mar, cc=o.clusterCoeff ? _cluster_coeff(A) : Float64[])
end

# All 20 statistics (columns) for every module (rows), from expression data.
# `proper` marks modules other than grey and gold; `fixed` holds reference modules or nothing.
function _core_stats(ref::_ExprSide, test::_ExprSide, d::_Draw, positions, proper, fixed, o)
    M = length(positions)
    S = fill(NaN, M, _N_REG)
    R = o.densityOnly ? nothing : [fixed[m] === nothing ? _reference_module(ref, d.ref[positions[m]], o) : fixed[m] for m in 1:M]
    ME = [reduce(hcat, [_module_eigengene(s, idx[pos]) for pos in positions]) for (s, idx) in ((ref, d.refP), (test, d.test))]
    K = (_kme(ref, ME[1], o), _kme(test, ME[2], o))
    for side in 1:2
        E = _pairwise(o.fn)(ME[side]; o.fnOptions...)
        for m in 1:M
            top = -Inf
            for j in 1:M
                v = j == m ? 0.0 : E[m, j]
                proper[j] && v > top && (top = v)
            end
            S[m, 7(side - 1) + 3] = 1 - top
        end
    end
    for m in 1:M
        pos = positions[m]
        length(pos) > 1 || continue
        k2, k3 = K[1][d.refP[pos], m], K[2][d.test[pos], m]
        S[m, 1], S[m, 8] = _mean_narm(k2 .^ 2), _mean_narm(k3 .^ 2)
        if o.densityOnly
            S[m, 2], S[m, 9] = o.type == 1 ? (_mean_narm(abs.(k2)), _mean_narm(abs.(k3))) :
                                             (abs(_mean_narm(k2)), abs(_mean_narm(k3)))
        else
            k1 = R[m].kme[d.ref[pos]]
            S[m, 2], S[m, 9] = _mean_narm(abs.(k2)), abs(_mean_narm(sign.(k1) .* k3))
            S[m, 16] = abs(_assoc(o, k1, k3))
            S[m, 17] = abs(_assoc(o, R[m].kme[d.ref], K[2][d.test, m]))
        end
        for (side, s, idx) in ((0, ref, d.refP), (7, test, d.test))
            C = _module_cor(s, idx[pos], o)
            if side == 7 && !o.densityOnly
                S[m, 11] = _lower_mean_signed(R[m].C, C)
                S[m, 18] = _assoc_lower(o, R[m].C, C)
            end
            A = side == 7 || o.type != 1 ? similar(C) : C
            if side == 0 || o.densityOnly
                S[m, side + 4] = o.type == 1 ? _lower_mean_abs(C) : _lower_mean(C)
            end
            _adj_of!(A, C, o.type)
            kIM, mar = _connectivity_and_mar(A)
            S[m, side + 5] = _lower_mean(A)
            S[m, side + 7] = mean(mar)
            cc = o.clusterCoeff ? _cluster_coeff(A) : Float64[]
            o.clusterCoeff && (S[m, side + 6] = mean(cc))
            if side == 7 && !o.densityOnly
                S[m, 15] = _assoc(o, R[m].kIM, kIM)
                S[m, 20] = _assoc(o, R[m].mar, mar)
                o.clusterCoeff && (S[m, 19] = _assoc(o, R[m].cc, cc))
            end
        end
    end
    S
end

function _lower_mean_abs(M::AbstractMatrix{Float64})
    s, n, k = 0.0, 0, size(M, 1)
    @inbounds for j in 1:k
        t, c = 0.0, 0
        @simd for i in (j + 1):k
            v = M[i, j]
            ok = !isnan(v)
            t += ifelse(ok, abs(v), 0.0)
            c += ok
        end
        s += t
        n += c
    end
    n == 0 ? NaN : s / n
end

# The same statistics from adjacency matrices: singular vectors and values take the place
# of eigengenes, and connectivities that of correlations with them.
struct _AdjSide
    A::Matrix{Float64}
    symmetric::Bool
end
_AdjSide(A) = _AdjSide(A, LinearAlgebra.issymmetric(A))
_ExprOrAdjSide(X, W, o) = o.exact ? _ExprSide(X, W, o) : _AdjSide(X)

# Leading singular vector (of positive sum) and its share of all singular values.
function _leading_svd(A::Matrix{Float64})
    any(isnan, A) && (A = impute_knn(A))
    if LinearAlgebra.issymmetric(A)     # singular values are absolute eigenvalues
        # Powers of correlations usually give a positive definite matrix, whose eigenvalues sum
        # to its trace. A Cholesky factorization tells, at a fraction of the cost of eigenvalues.
        if issuccess(cholesky(Symmetric(A); check=false))
            u = _top_eigenvector!(copy(A))
            return dot(u, A, u) / LinearAlgebra.tr(A), sum(u) < 0 ? -u : u
        end
        l = LinearAlgebra.eigvals(Symmetric(A))
        if l[end] >= -l[1]
            u = _top_eigenvector!(copy(A))
            return l[end] / sum(abs, l), sum(u) < 0 ? -u : u
        end
    end
    F = svd(A)
    u = F.U[:, 1]
    F.S[1] / sum(F.S), sum(u) < 0 ? -u : u
end

# Connectivity of every gene to the genes `idx` (or only among them), without itself.
function _kim(s::_AdjSide, idx, all_::Bool)
    k = zeros(size(s.A, 1))
    for j in idx
        a = view(s.A, :, j)
        @inbounds @simd for i in eachindex(k, a)
            k[i] += ifelse(isnan(a[i]), 0.0, a[i])
        end
    end
    all_ || (inside = Set(idx); foreach(i -> i in inside || (k[i] = NaN), eachindex(k)))
    k
end

function _reference_module(ref::_AdjSide, idx, o)
    A = ref.A[idx, idx]
    kIM, mar = _connectivity_and_mar(A)
    (u=o.densityOnly ? Float64[] : _leading_svd(A)[2], C=A, kIM=kIM, mar=mar,
     all=o.allKIM ? _kim(ref, idx, true) : Float64[], cc=o.clusterCoeff ? _cluster_coeff(A) : Float64[])
end

function _core_stats(ref::_AdjSide, test::_AdjSide, d::_Draw, positions, proper, fixed, o)
    M = length(positions)
    S = fill(NaN, M, _N_REG)
    gold = M == 0 ? 0 : d.code[end]
    R = [fixed[m] === nothing ? _reference_module(ref, d.ref[positions[m]], o) : fixed[m] for m in 1:M]
    n = length(d.code)
    inGold = d.code .== gold
    # Connectivity over all positions. R joins the gold genes as a separate block, so between
    # them and the rest the adjacency is 0.
    function spread(all_, idx, m)
        k = [inGold[i] == (m == gold) ? all_[idx[i]] : 0.0 for i in 1:n]
        k[positions[m]] .-= 1
        k
    end
    for m in 1:M
        pos = positions[m]
        for (side, s, idx) in ((0, ref, d.refP), (7, test, d.test))
            genes = idx[pos]
            A = s.A[genes, genes]
            share, u = _leading_svd(A)
            S[m, side + 1] = share
            length(pos) > 1 || continue
            kIM, mar = _connectivity_and_mar(A)
            S[m, side + 2] = _mean_narm(kIM)
            S[m, side + 5] = _lower_mean(A)
            S[m, side + 7] = mean(mar)
            cc = o.clusterCoeff ? _cluster_coeff(A) : Float64[]
            o.clusterCoeff && (S[m, side + 6] = mean(cc))
            side == 7 || continue
            if !o.densityOnly
                S[m, 15] = _assoc(o, R[m].kIM, kIM)
                S[m, 16] = abs(_assoc(o, R[m].u, u))
                o.allKIM && (S[m, 17] = _assoc(o, spread(R[m].all, d.ref, m), spread(_kim(test, genes, true), d.test, m)))
                S[m, 18] = _assoc_lower(o, R[m].C, A)
            end
            S[m, 20] = _assoc(o, R[m].mar, mar)
            o.clusterCoeff && (S[m, 19] = _assoc(o, R[m].cc, cc))
        end
    end
    # Separability: mean adjacency between modules, relative to those within.
    for (side, s, idx) in ((0, ref, d.refP), (7, test, d.test))
        B = _between_means(s, idx[.!inGold], d.code[.!inGold], M)
        for m in 1:M
            m == gold && continue
            top = -Inf
            for j in 1:M
                # A module of one gene has no mean adjacency, so it only counts if it comes before
                # the one it is compared with and there is no adjacency between them.
                (j == gold || j == m || length(positions[max(m, j)]) < 2) && continue
                between = B[max(m, j), min(m, j)]
                v = between == 0 ? 0.0 : between / _root(S[m, side + 5] * S[j, side + 5])
                v > top && (top = v)
            end
            S[m, side + 3] = 1 - top
        end
    end
    S
end

# Mean of the adjacencies between each two modules, without missing ones; entry [m, j] for
# m > j has the genes of m in rows.
function _between_means(side::_AdjSide, genes, code, M)
    A, p = side.A, size(side.A, 1)
    module_ = fill(M + 1, p)            # M + 1 collects the genes left out
    module_[genes] .= code
    total, n = zeros(M + 1, M + 1), zeros(Int, M + 1, M + 1)
    t, c = zeros(M + 1), zeros(Int, M + 1)
    for j in 1:p
        b = module_[j]
        b > M && continue
        fill!(t, 0.0)
        fill!(c, 0)
        @inbounds for i in (side.symmetric ? j + 1 : 1):p
            v, m = A[i, j], module_[i]
            ok = !isnan(v)
            t[m] += ifelse(ok, v, 0.0)
            c[m] += ok
        end
        @views total[:, b] .+= t
        @views n[:, b] .+= c
    end
    side.symmetric && (total = total + total'; n = n + n')
    total ./ n
end

# ----------------------------------------------------------------------------
# Observed and permuted statistics of one reference-test pair
# ----------------------------------------------------------------------------

_drop_missing_label(l) = !_ismiss(l)

function _make_unique(names)        # R's make.unique
    out = String.(names)
    seen, count_ = Set(out), Dict{String,Int}()
    first_ = Set{String}()
    for (i, s) in enumerate(names)
        if s in first_
            k = get(count_, s, 0) + 1
            while "$s.$k" in seen
                k += 1
            end
            count_[s] = k
            out[i] = "$s.$k"
            push!(seen, out[i])
        else
            push!(first_, s)
        end
    end
    out
end

# Module names sorted as text, as R does after joining the labels with the gold one.
function _levels_with_gold(names, gold)
    gold in names && throw(ArgumentError(
        "the label \"$gold\" is used for a module; set 'goldName' to a label that is not in 'multiColor'."))
    sort!(push!(unique(names), gold))
end

function _evaluate(ref, test, code, levels, gold, proper, draws, accuracy, o, nThreads)
    M = length(levels)
    pos1 = [findall(==(m), draws[1].code) for m in 1:M]
    sameModule(m) = m != gold && all(d -> length(d.code) == length(draws[1].code) && d.ref[pos1[m]] == draws[1].ref[pos1[m]], draws)
    fixed = Vector{Any}(nothing, M)
    if !(o.densityOnly && o.exact) && length(draws) > 1
        todo = filter(sameModule, 1:M)
        _parallel(length(todo), nThreads) do next
            while (i = next()) != 0
                fixed[todo[i]] = _reference_module(ref, draws[1].ref[pos1[todo[i]]], o)
            end
        end
    end
    reg, acc = Vector{Matrix{Float64}}(undef, length(draws)), Vector{Matrix{Float64}}(undef, length(draws))
    _parallel(length(draws), nThreads) do next
        while (i = next()) != 0
            d = draws[i]
            positions = [findall(==(m), d.code) for m in 1:M]
            reg[i] = _core_stats(ref, test, d, positions, proper, fixed, o)
            acc[i] = accuracy(d)
        end
    end
    (reg=reg, acc=acc, sizes=length.(pos1))
end

# Several Julia tasks calling a multi-threaded BLAS get in each other's way.
function _with_single_blas(f, nTasks)
    old = LinearAlgebra.BLAS.get_num_threads()
    nTasks > 1 && old > 1 || return f()
    LinearAlgebra.BLAS.set_num_threads(1)
    try
        f()
    finally
        LinearAlgebra.BLAS.set_num_threads(old)
    end
end

# Labels for a permutation analysis with artificial modules of evenly spaced (log) sizes,
# or nothing when the genes do not suffice.
function _interpolation_sizes(sizes, nGenes, maxModuleSize)
    n = 10
    sizes = max.(sizes, 3)
    logmin, logmax = log(minimum(sizes)), log(min(maxModuleSize, maximum(sizes)))
    while true
        logmin >= logmax && (logmax = logmin + n / 2)
        by = (logmax - logmin) / (n - 1)
        s = [trunc(Int, exp(i == n - 1 ? logmax : logmin + i * by)) for i in 0:(n - 1)]
        sum(s) < nGenes && return s
        if n > 5
            n -= 1
            step = (logmax - logmin) / n
            step > log(2) && (logmax -= step)
        elseif logmin > 3
            logmin = min(logmin - 1, 3)
        else
            return nothing
        end
    end
end

# Natural cubic spline regression with `df - 1` inner knots at the quantiles of `x`: the
# model of lm(y ~ ns(x, df)). Returns the fitted function.
function _natural_spline_fit(x::Vector{Float64}, y::Vector{Float64}, df::Int)
    knots = [quantile_type7(x, q) for q in range(0, 1; length=df + 1)]
    lo, width = knots[1], knots[end] - knots[1]
    k = (knots .- lo) ./ width
    cube(u) = max(u, 0.0)^3
    d(u, i) = (cube(u - k[i]) - cube(u - k[end])) / (k[end] - k[i])
    basis(u) = vcat(1.0, u, [d(u, i) - d(u, df) for i in 1:(df - 1)])
    row(v) = basis((v - lo) / width)
    b = _lm_coef(reduce(vcat, [row(v)' for v in x]), _colmat(y))
    replace!(b, NaN => 0.0)
    v -> dot(row(v), b)
end

const _LOG_MEAN = [i in (1, 8) for i in 1:_N_REG]
# Of the connectivity statistics, interpolation meets only the last two, from adjacency input.
const _DF_MEAN = vcat(repeat([2, 2, 2, 1, 1, 1, 1], 2), fill(2, 6))

# Mean and SD of each statistic for the given module sizes, predicted from the artificial
# modules; NaN where a statistic was not calculated.
function _interpolate(reg, names, sizes, wanted, omit)
    use = [!(n in omit) for n in names]
    x = log.(sizes[use])
    at = log.(wanted)
    means, sds = fill(NaN, length(wanted), _N_REG), fill(NaN, length(wanted), _N_REG)
    for s in 1:_N_REG
        m = [_mean_narm([r[i, s] for r in reg]) for i in findall(use)]
        sd = [_sd_narm([r[i, s] for r in reg]) for i in findall(use)]
        (any(isnan, m) || any(isnan, sd)) && continue
        fm = _natural_spline_fit(x, _LOG_MEAN[s] ? log.(max.(m, 1e-5)) : m, _DF_MEAN[s])
        fs = _natural_spline_fit(x, log.(max.(sd, 1e-10)), 2)
        means[:, s] = _LOG_MEAN[s] ? exp.(fm.(at)) : fm.(at)
        sds[:, s] = exp.(fs.(at))
    end
    means, sds
end

# ----------------------------------------------------------------------------
# Tables of results
# ----------------------------------------------------------------------------

_ptable(modules, names, data) = (modules=modules, names=names, data=data)
_take(t, cols) = _ptable(t.modules, t.names[cols], t.data[:, cols])
_row_median(M) = [(v = _nn(r); isempty(v) ? NaN : median(v)) for r in eachrow(M)]

# rank(-x) with ties averaged and missing values left missing.
function _descending_ranks(M)
    R = fill(NaN, size(M))
    for j in axes(M, 2)
        ok = findall(!isnan, view(M, :, j))
        R[ok, j] = _rank_average(-M[ok, j])
    end
    R
end

_rename(names, prefix) = vcat(names[1], [replace(n, "Z" => prefix; count=1) for n in names[2:end]])

# log10 p-values of Z scores; the summary columns become medians of the columns they summarize.
function _log_p(t, summaries; bonf::Bool=false)
    P = copy(t.data)
    n = size(P, 1)
    for j in 2:size(P, 2), i in 1:n
        p = (logerfc(P[i, j] / sqrt(2)) - log(2)) / log(10)
        P[i, j] = bonf ? min(p + log10(n), 0.0) : p
    end
    for (col, from) in summaries
        P[:, col] = _row_median(P[:, from])
    end
    _ptable(t.modules, _rename(t.names, bonf ? "log.p.Bonf" : "log.p"), P)
end

function _q_from_p(t, summaries)
    Q = copy(t.data)
    for j in 2:size(Q, 2)
        Q[:, j] = try
            qvalue(10 .^ t.data[:, j]).qvalues
        catch e
            e isa InterruptException && rethrow()
            fill(NaN, size(Q, 1))
        end
    end
    for (col, from) in summaries
        Q[:, col] = 10 .^ _row_median(max.(log10.(Q[:, from]), -1000.0))
    end
    _ptable(t.modules, vcat(t.names[1], [replace(n, "log.p" => "q"; count=1) for n in t.names[2:end]]), Q)
end

_valid_columns(t) = _take(t, [any(!isnan, c) for c in eachcol(t.data)])

# Observed statistics, Z scores and p-values of one reference-test pair.
function _summarize(obs, accuracy, names, sizes, means, sds, accMeans, accSds, hasTest, o; includeAll, restrict, wantQ, discard)
    M = length(names)
    Zreg = (obs .- means) ./ sds
    Zacc = hasTest ? (accuracy .- accMeans) ./ accSds : fill(NaN, size(accuracy))
    base = o.exact ? _QUALITY_EXPR : _QUALITY_ADJ
    inter = o.fnName .* (o.exact ? [".kIM", ".kME", ".kMEall", "." * o.fnName, ".clusterCoeff", ".MAR"] :
                                   [".kIM", ".kME", ".kIMall", ".adj", ".clusterCoeff", ".MAR"])
    withSize(cols...) = hcat(Float64.(sizes), cols...)
    general = o.exact || !restrict
    density = general ? (1:4) : (4:4)
    connect = !general ? [7, 10] : includeAll ? [7, 8, 9, 10] : [7, 8, 10]
    noSep = [1, 2, 4, 5, 6, 7]
    qnames, pnames = base[noSep] .* ".qual", vcat(base[noSep] .* ".pres", inter)
    q, pr = obs[:, noSep], obs[:, vcat(noSep .+ 7, 15:20)]
    zq, zp = Zreg[:, noSep], Zreg[:, vcat(noSep .+ 7, 15:20)]
    rd, rc = _descending_ranks(pr[:, density]), _descending_ranks(pr[:, connect])
    zd, zc = _row_median(zp[:, density]), _row_median(zp[:, connect])
    tables = (
        quality=(_ptable(names, vcat("moduleSize", "medianRank.qual", qnames), withSize(_row_median(_descending_ranks(q[:, density])), q)),
                 _ptable(names, vcat("moduleSize", "Zsummary.qual", "Z." .* qnames), withSize(_row_median(zq[:, density]), zq)),
                 [2 => 3:6]),
        preservation=(_ptable(names, vcat("moduleSize", "medianRank.pres", "medianRankDensity.pres", "medianRankConnectivity.pres", pnames),
                              withSize(_row_median(hcat(rd, rc)), _row_median(rd), _row_median(rc), pr)),
                      _ptable(names, vcat("moduleSize", "Zsummary.pres", "Zdensity.pres", "Zconnectivity.pres", "Z." .* pnames),
                              withSize([_mean_narm([a, b]) for (a, b) in zip(zd, zc)], zd, zc, zp)),
                      [3 => 5:8, 4 => connect .+ 4, 2 => 3:4]),
        accuracy=(_ptable(names, vcat("moduleSize", _ACCURACY), withSize(accuracy)),
                  _ptable(names, vcat("moduleSize", "Z." .* _ACCURACY), withSize(Zacc)), []),
        referenceSeparability=(_ptable(names, ["moduleSize", "separability.qual"], withSize(obs[:, 3])),
                               _ptable(names, ["moduleSize", "Z.separability.qual"], withSize(Zreg[:, 3])), []),
        testSeparability=(_ptable(names, ["moduleSize", "separability.pres"], withSize(obs[:, 10])),
                          _ptable(names, ["moduleSize", "Z.separability.pres"], withSize(Zreg[:, 10])), []))
    map(tables) do (observed, Z, summaries)
        p = _log_p(Z, summaries)
        (observed=discard ? _valid_columns(observed) : observed, Z=discard ? _valid_columns(Z) : Z, log_p=p,
         log_pBonf=_log_p(Z, summaries; bonf=true), q=wantQ ? _q_from_p(p, summaries) : nothing)
    end
end

# ----------------------------------------------------------------------------
# Arguments
# ----------------------------------------------------------------------------

_set_labels(::Nothing, set) = nothing
function _set_labels(l, set)
    l isa AbstractVector || throw(ArgumentError("the labels of set $set must be a vector."))
    length(l) == 1 && _ismiss(l[1]) ? nothing : l
end

function _colors_by_set(multiColor, names)
    n = length(names)
    if multiColor isa Union{AbstractDict,NamedTuple}
        given = Dict(string(k) => v for (k, v) in pairs(multiColor))
        issubset(keys(given), names) || throw(ArgumentError("Entries of 'multiColor' must name-match entries in 'multiData'."))
        return Any[_set_labels(get(given, s, nothing), s) for s in names]
    end
    (multiColor isa Union{AbstractVector,Tuple} && length(multiColor) == n) || throw(ArgumentError(
        "'multiColor' must have one entry per set (nothing for a set without labels), or map set names to labels."))
    Any[_set_labels(l, s) for (l, s) in zip(multiColor, names)]
end

_check_good(X, what) = goodSamplesGenes(X; verbose=0).allOK || throw(ArgumentError(
    "$what contain genes or samples with zero variance or excessive counts of missing entries. " *
    "Use goodSamplesGenes on each set to find them, and remove them first."))

_preservation_fn_name(f) = f isa Function ? string(nameof(f)) : String(f)

"""
    modulePreservation(multiData, multiColor; multiWeights=nothing, dataIsExpr=true, networkType="unsigned",
        corFnc="cor", corOptions=(;), referenceNetworks=1, testNetworks=nothing, nPermutations=100,
        includekMEallInSummary=false, restrictSummaryForGeneralNetworks=true, calculateQvalue=false,
        randomSeed=12345, maxGoldModuleSize=1000, maxModuleSize=1000, quickCor=1, ccTupletSize=2,
        calculateCor_kIMall=false, calculateClusterCoeff=false, useInterpolation=false, checkData=true,
        greyName=nothing, goldName=nothing, savePermutedStatistics=false, loadPermutedStatistics=false,
        permutedStatisticsFile=nothing, discardInvalidOutput=true, parallelCalculation=false, nThreads=0, verbose=1)

How well the modules of each reference set are preserved in the test sets, with Z scores
from permutations of the test genes. `multiData` holds expression data, or adjacencies with
unit diagonal if `dataIsExpr=false`; genes are matched by column name. `multiColor` has the
module labels of each set in order (`nothing` for a set without any), or maps set names to
labels. `testNetworks` is a vector of sets, or one vector per reference.

Returns `quality`, `preservation`, `accuracy`, `referenceSeparability` and `testSeparability`,
each with `observed`, `Z`, `log_p`, `log_pBonf` (base 10) and `q`. These are indexed
`[reference][test]`, with the reference counted within `referenceNetworks` and the test among all
sets, and hold `(modules, names, data)`, or `nothing` for pairs not evaluated. `accuracy`
also has `observedCounts` and `observedFisherPvalues`. The module called `goldName`
("gold" or 0.1) is a random sample of all genes. Read `Zsummary.pres` (below 2: no evidence of
preservation; above 10: strong) and `medianRank.pres`. With `nPermutations=0` only `observed` is
returned, holding the raw statistics.

Results equal those of R for the same `randomSeed`, whatever the number of threads:
all permutations are drawn first, then evaluated in parallel. `parallelCalculation=true` draws
them as R's parallel mode does. Peak memory grows with `nThreads`.

Differences from R 1.74: `dataIsExpr=false` and `useInterpolation=true` work (R stops with an error);
weights follow their genes when some have no label; a module may not carry the gold label;
the permuted statistics are saved only on request, in Julia's own format; and the
interpolation is returned in `permutationDetails` instead of plotted. As in R, separability is
based on signed correlations for every network type, and the permuted accuracy statistics
compare the reference labels with a shuffled copy of themselves, not with the test labels.

Complexity: O(nPermutations * n * sum(k^2)) for modules of `k` genes and `n` samples.
"""
function modulePreservation(multiData::MultiData, multiColor; multiWeights=nothing, dataIsExpr::Bool=true,
        networkType::AbstractString="unsigned", corFnc="cor", corOptions=(;), referenceNetworks=1, testNetworks=nothing,
        nPermutations::Integer=100, includekMEallInSummary::Bool=false, restrictSummaryForGeneralNetworks::Bool=true,
        calculateQvalue::Bool=false, randomSeed::Union{Nothing,Integer,RRNG}=12345, maxGoldModuleSize::Integer=1000,
        maxModuleSize::Integer=1000, quickCor::Real=1, ccTupletSize::Integer=2, calculateCor_kIMall::Bool=false,
        calculateClusterCoeff::Bool=false, useInterpolation::Bool=false, checkData::Bool=true, greyName=nothing,
        goldName=nothing, savePermutedStatistics::Bool=false, loadPermutedStatistics::Bool=false,
        permutedStatisticsFile::Union{Nothing,AbstractString}=nothing, discardInvalidOutput::Bool=true,
        parallelCalculation::Bool=false, nThreads::Integer=0, verbose::Integer=1, indent::Integer=0)
    spaces = "  "^indent
    say(level, msg) = verbose >= level && println(spaces, " ..", msg)
    rng = _as_rrng(something(randomSeed, _random_seed()))
    type = findall(t -> startswith(t, networkType), collect(_NETWORK_TYPES))
    networkType in _NETWORK_TYPES && (type = [findfirst(==(networkType), _NETWORK_TYPES)])
    length(type) == 1 || throw(ArgumentError("Unrecognized networkType \"$networkType\"; use one of $(join(_NETWORK_TYPES, ", "))."))
    nNets, setNames = length(multiData), names(multiData)
    nNets > 1 || throw(ArgumentError("at least two networks are needed."))
    nPermutations >= 0 || throw(ArgumentError("nPermutations must not be negative."))
    maxModuleSize >= 1 && maxGoldModuleSize >= 1 || throw(ArgumentError("maximum module sizes must be positive."))
    refs = referenceNetworks isa Integer ? [Int(referenceNetworks)] : collect(Int, referenceNetworks)
    all(r -> 1 <= r <= nNets, refs) || throw(ArgumentError("referenceNetworks contains elements outside of the allowed range."))
    tests = if testNetworks === nothing
        [setdiff(1:nNets, r) for r in refs]
    elseif testNetworks isa Integer || eltype(testNetworks) <: Integer
        length(refs) == 1 || throw(ArgumentError("with several reference networks, 'testNetworks' needs one vector for each."))
        [collect(Int, testNetworks)]
    else
        collect.(Int, testNetworks)
    end
    length(tests) == length(refs) || throw(ArgumentError("Length of 'testNetworks' must be the same as length of 'referenceNetworks'."))
    all(t -> all(s -> 1 <= s <= nNets, t), tests) || throw(ArgumentError("Some entries of testNetworks are out of range."))

    fn = _cor_function(corFnc)
    multiWeights === nothing || dataIsExpr || throw(ArgumentError("Weights cannot be supplied when 'dataIsExpr' is false."))
    multiWeights === nothing || fn !== bicor || throw(ArgumentError("bicor does not accept weights."))
    fnOptions = _cor_options(corOptions)
    o = _PreservationOptions(fn, fnOptions, fn === cor && issubset(keys(fnOptions), (:use,)) && !_all_obs(get(fnOptions, :use, "p")), _preservation_fn_name(corFnc),
                             quickCor, type[1], useInterpolation, calculateCor_kIMall, calculateClusterCoeff, dataIsExpr)

    X = Matrix{Float64}[Matrix{Float64}(s.data) for s in multiData]
    W = _multi_weights(multiWeights, multiData)
    if checkData
        say(1, "checking data for excessive amounts of missing data..")
        for A in X
            dataIsExpr || checkAdjMat(A)
            _check_good(A, dataIsExpr ? "the expression data" : "the adjacencies")
        end
    end
    genes = [_make_unique(get(s.attrs, :colnames, ["Column.$i" for i in 1:size(s.data, 2)])) for s in multiData]
    colors = _colors_by_set(multiColor, setNames)
    known = findfirst(!isnothing, colors)
    known === nothing && throw(ArgumentError("No valid color lists found."))
    numeric = _numeric_labels(colors[known])
    goldName = something(goldName, greyName === nothing ? (numeric ? 0.1 : "gold") : greyName isa Number ? 0.1 : "gold")
    greyName = something(greyName, numeric ? 0 : "grey")
    grey, goldLabel = _r_string(greyName), _r_string(goldName)
    for s in 1:nNets
        colors[s] === nothing && continue
        length(colors[s]) == size(X[s], 2) || throw(ArgumentError(
            "Color vector for set $s does not have the correct number of entries."))
        keep = findall(_drop_missing_label, colors[s])
        length(keep) == length(colors[s]) && continue
        say(1, "removing genes with missing color from set $s..")
        colors[s], genes[s] = colors[s][keep], genes[s][keep]
        X[s] = dataIsExpr ? X[s][:, keep] : X[s][keep, keep]
        W === nothing || (W[s] = W[s][:, keep])
    end

    # Genes common to the two sets, their labels, and everything needed to evaluate them.
    function prepare(ref, tnet)
        colors[ref] === nothing && throw(ArgumentError(
            "Network $ref does not have a color vector and cannot be used as reference network."))
        at = Dict(g => i for (i, g) in enumerate(genes[tnet]))
        l1 = [i for (i, g) in enumerate(genes[ref]) if haskey(at, g)]
        if length(l1) < 2
            @warn "Sets $ref and $tnet have fewer than two genes with valid colors in common; no preservation measures can be calculated."
            return nothing
        end
        l2 = [at[g] for g in genes[ref][l1]]
        take(s, l) = l == 1:size(X[s], 2) ? X[s] : dataIsExpr ? X[s][:, l] : X[s][l, l]
        weights(s, l) = W === nothing ? nothing : W[s][:, l]
        labels = colors[ref][l1]
        levels = sort(unique(labels))
        lt = colors[tnet] === nothing ? nothing : colors[tnet][l2]
        testLevels = lt === nothing ? levels : sort(unique(lt))
        code = _codes(labels, levels)
        greyAt(ls) = something(findfirst(l -> _r_string(l) == grey, ls), 0)
        # Observed: against the test labels. Permuted: the reference labels with themselves.
        testCode = lt === nothing ? nothing : _codes(lt, testLevels)
        observedAcc = testCode === nothing ? fill(NaN, length(levels), 3) :
            _accuracy(testCode, code, length(testLevels), length(levels), greyAt(testLevels), greyAt(levels), Int(ccTupletSize))
        permutedAcc(d) = _accuracy(code[d.acc2], code[d.acc1], length(levels), length(levels), greyAt(levels), greyAt(levels), Int(ccTupletSize))
        (ref=_ExprOrAdjSide(take(ref, l1), weights(ref, l1), o), test=_ExprOrAdjSide(take(tnet, l2), weights(tnet, l2), o),
         names=_r_string.(labels), accLevels=_r_string.(levels), observedAcc=observedAcc, permutedAcc=permutedAcc,
         overlap=lt === nothing ? nothing : merge(overlapTable(lt, labels), (labels1=testLevels, labels2=levels)))
    end
    # `sorted` holds the labels in R's order: numbers by value, where `levels` are sorted as text.
    function evaluate(P, labels, sorted, nDraws, permute, draw_rngs)
        levels = _levels_with_gold(labels, goldLabel)
        code, gold = _codes(labels, levels), findfirst(==(goldLabel), levels)
        order = _codes(sorted, levels)
        goldSize = floor(Int, min(maxGoldModuleSize, length(code) / 2))
        draws = [_draw(draw_rngs(i), code, order, gold, goldSize, Int(maxModuleSize), permute) for i in 1:nDraws]
        proper = [l != goldLabel && l != grey for l in levels]
        accuracy = permute ? P.permutedAcc : (d -> P.observedAcc)
        E = _with_single_blas(() -> _evaluate(P.ref, P.test, code, levels, gold, proper, draws, accuracy, o, nThreads),
                              min(nDraws, _nthreads(nThreads)))
        (levels=levels, reg=E.reg, acc=E.acc, sizes=E.sizes)
    end

    # R evaluates all observed statistics before it starts on the permutations.
    say(1, "calculating observed preservation values")
    pairs_ = Matrix{Any}(nothing, nNets, length(refs))
    observed = Matrix{Any}(nothing, nNets, length(refs))
    for (i, ref) in enumerate(refs), t in tests[i]
        P = pairs_[t, i] = prepare(ref, t)
        P === nothing || (observed[t, i] = evaluate(P, P.names, P.accLevels, 1, false, _ -> rng))
    end
    nested(f) = [Any[f(t, i) for t in 1:nNets] for i in eachindex(refs)]
    statNames(P) = vcat((o.exact ? _QUALITY_EXPR : _QUALITY_ADJ) .* ".qual", (o.exact ? _QUALITY_EXPR : _QUALITY_ADJ) .* ".pres",
        o.fnName .* (o.exact ? [".kIM", ".kME", ".kMEall", "." * o.fnName, ".clusterCoeff", ".MAR"] :
                               [".kIM", ".kME", ".kIMall", ".adj", ".clusterCoeff", ".MAR"]))
    if nPermutations == 0
        return (observed=nested() do t, i
            E = observed[t, i]
            E === nothing ? nothing : (modules=E.levels, moduleSizes=E.sizes, names=statNames(nothing), data=E.reg[1],
                accuracy=_ptable(pairs_[t, i].accLevels, _ACCURACY, E.acc[1]), overlapTables=pairs_[t, i].overlap)
        end,)
    end

    file = something(permutedStatisticsFile, useInterpolation ? "permutedStats-intrModules.jls" : "permutedStats-actualModules.jls")
    stats = loadPermutedStatistics ? _load_permutations(file, nNets, length(refs)) : nothing
    if stats === nothing
        say(1, "calculating permutation Z scores")
        stats = (permuted=Matrix{Any}(nothing, nNets, length(refs)), interpolationUsed=falses(nNets, length(refs)))
        for (i, ref) in enumerate(refs)
            if colors[ref] !== nothing && length(unique(colors[ref])) == 1
                @warn "Reference set $ref contains a single module. A permutation analysis is not meaningful for a single module; skipping."
                continue
            end
            for t in 1:nNets
                (t in tests[i] && pairs_[t, i] !== nothing) || continue
                say(1, "working with set $ref as reference and set $t as test")
                P = pairs_[t, i]
                labels, sorted = P.names, P.accLevels
                if useInterpolation
                    sizes = [count(==(l), labels) for l in P.accLevels if l != grey]
                    if length(P.accLevels) > 5 && sum(sizes) >= 1000
                        s = _interpolation_sizes(sizes, length(labels), maxModuleSize)
                        if s !== nothing
                            labels = vcat([fill(string(m), k) for (m, k) in enumerate(s)]..., fill(grey, length(labels) - sum(s)))
                            artificial = string.(eachindex(s))
                            sorted = greyName isa Number ? _r_string.(sort!(vcat(eachindex(s), greyName))) : sort!(vcat(artificial, grey))
                            stats.interpolationUsed[t, i] = true
                        end
                    end
                end
                rngs = if parallelCalculation
                    seed = r_sample(rng, 100_000_000, 1)[1]
                    p -> RRNG(seed + p + p^2)
                else
                    _ -> rng
                end
                E = evaluate(P, labels, sorted, Int(nPermutations), true, rngs)
                stats.permuted[t, i] = (regStats=cat(E.reg...; dims=3), fixStats=cat(E.acc...; dims=3), modules=E.levels,
                                        moduleSizes=E.sizes, statNames=statNames(P), accuracyModules=P.accLevels)
            end
        end
        savePermutedStatistics && Serialization.serialize(file, stats)
    end

    results = Matrix{Any}(nothing, nNets, length(refs))
    for i in eachindex(refs), t in 1:nNets
        E, Q, P = observed[t, i], stats.permuted[t, i], pairs_[t, i]
        (E === nothing || Q === nothing) && continue
        reg = [view(Q.regStats, :, :, p) for p in axes(Q.regStats, 3)]
        spread(f, A) = [f(view(A, a, b, :)) for a in axes(A, 1), b in axes(A, 2)]
        if stats.interpolationUsed[t, i]
            means, sds = _interpolate(reg, Q.modules, Q.moduleSizes, E.sizes, (goldLabel, grey))
            g, gp = findfirst(==(goldLabel), E.levels), findfirst(==(goldLabel), Q.modules)
            for s in findall(!isnan, means[g, :])       # the gold module was permuted as such
                means[g, s], sds[g, s] = _mean_narm(Q.regStats[gp, s, :]), _sd_narm(Q.regStats[gp, s, :])
            end
        else
            means, sds = spread(_mean_narm, Q.regStats), spread(_sd_narm, Q.regStats)
            size(means, 1) == length(E.levels) || throw(ArgumentError("the loaded permutation statistics are for different modules."))
        end
        rows = [findfirst(==(l), E.levels) for l in P.accLevels]
        full(A) = (B = fill(NaN, length(E.levels), 3); B[rows, :] = A; B)
        S = _summarize(E.reg[1], full(E.acc[1]), E.levels, E.sizes, means, sds, full(spread(_mean_narm, Q.fixStats)),
                       full(spread(_sd_narm, Q.fixStats)), P.overlap !== nothing, o; includeAll=includekMEallInSummary,
                       restrict=restrictSummaryForGeneralNetworks, wantQ=calculateQvalue, discard=discardInvalidOutput)
        results[t, i] = merge(S, (accuracy=merge(S.accuracy, (observed=_ptable(P.accLevels, S.accuracy.observed.names, S.accuracy.observed.data[rows, :]),)),))
    end
    group(g) = NamedTuple(f => (f === :q && !calculateQvalue ? nothing :
        nested((t, i) -> results[t, i] === nothing ? nothing : results[t, i][g][f])) for f in (:observed, :Z, :log_p, :log_pBonf, :q))
    overlaps(f) = nested((t, i) -> results[t, i] === nothing || pairs_[t, i].overlap === nothing ? nothing : pairs_[t, i].overlap[f])
    (quality=group(:quality), preservation=group(:preservation),
     accuracy=merge(group(:accuracy), (observedCounts=overlaps(:countTable), observedFisherPvalues=overlaps(:pTable))),
     referenceSeparability=group(:referenceSeparability), testSeparability=group(:testSeparability),
     permutationDetails=(permutedStatistics=nested((t, i) -> stats.permuted[t, i]),
                         permutationsPresent=map(!isnothing, stats.permuted), interpolationUsed=stats.interpolationUsed))
end

function _load_permutations(file, nNets, nRefs)
    s = try
        Serialization.deserialize(file)
    catch e
        e isa InterruptException && rethrow()
        @warn "could not load permutation statistics from $file; will recalculate them." exception = e
        return nothing
    end
    ok = s isa NamedTuple && keys(s) == (:permuted, :interpolationUsed) && size(s.permuted) == (nNets, nRefs)
    ok || @warn "$file does not hold permutation statistics for these sets; will recalculate them."
    ok ? s : nothing
end
