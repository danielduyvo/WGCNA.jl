# Adjacency from the fit of a curve of one gene on another (R/adjacency.polyReg.R,
# R/adjacency.splineReg.R).
#
# R fits two models per pair of genes. The curves in one predictor form a linear space, and the
# R^2 of a response is the squared length of its projection on that space. Here the space is
# therefore found once per predictor and applied to all responses together.

# Orthonormal basis of centred polynomials in x up to `degree`; fewer if x has few distinct values.
function _poly_space(x::AbstractVector{Float64}, degree::Integer)
    n = length(x)
    lo, hi = extrema(x)
    u = (2 .* x .- (lo + hi)) ./ (hi - lo)
    Q = fill(1 / sqrt(n), n, 1)
    for d in 1:degree
        v = u .* view(Q, :, d)
        before = norm(v)
        for _ in 1:2
            v .-= Q * (Q' * v)
        end
        norm(v) <= 1e-10 * before && break
        Q = hcat(Q, v ./ norm(v))
    end
    Q[:, 2:end]
end

# The same for natural cubic splines, with the knots of R's splines::ns.
function _spline_space(x::AbstractVector{Float64}, df::Integer, knots, boundary, intercept::Bool)
    lo, hi = boundary === nothing ? extrema(x) : extrema(boundary)
    if knots === nothing
        k = max(df - 1 - intercept, 0)
        inner = [quantile_type7([v for v in x if lo <= v <= hi], i / (k + 1)) for i in 1:k]
        # Ties can put quantiles on a boundary. R moves such knots inwards.
        if !all(==(lo), inner) && !all(==(hi), inner)
            left, right = minimum(v for v in inner if v > lo; init=hi), maximum(v for v in inner if v < hi; init=lo)
            inner = [v == lo ? lo + (left - lo) / 8 : v == hi ? hi - (hi - right) / 8 : v for v in inner]
        end
    else
        inner = Float64.(knots)
    end
    filter!(v -> lo < v < hi, inner)
    t = sort(vcat(fill(lo, 4), fill(hi, 4), inner))
    nb = length(t) - 4
    function row(v, deriv)
        l = _knot_interval(t, nb, v)
        r = zeros(nb)
        r[(l - 3):l] = _bspline4(t, l, v, deriv)
        r
    end
    at(v) = v < lo ? row(lo, 0) .+ (v - lo) .* row(lo, 1) : v > hi ? row(hi, 0) .+ (v - hi) .* row(hi, 1) : row(v, 0)
    # Natural: no second derivative at the boundary.
    null = (qr(hcat(row(lo, 2), row(hi, 2))).Q * Matrix(1.0LinearAlgebra.I, nb, nb))[:, 3:end]
    M = reduce(hcat, at.(x))' * null
    M = M .- sum(M; dims=1) ./ size(M, 1)
    F = qr(M, LinearAlgebra.ColumnNorm())
    d = abs.(LinearAlgebra.diag(F.R))
    Matrix(F.Q)[:, 1:count(>(1e-10 * maximum(d; init=0.0)), d)]
end

# R^2 of every column (row index) on the space of every other column (column index).
function _curve_rsquare(X::Matrix{Float64}, space, minSamples::Int)
    n, p = size(X)
    masks = [BitVector(.!isnan.(c)) for c in eachcol(X)]
    kinds = unique(masks)
    members = [findall(==(m), masks) for m in kinds]
    constant(v) = all(==(v[1]), v)
    function standardized(rows, cols)           # constant columns become NaN
        Y = X[rows, cols]
        for c in eachcol(Y)
            constant(c) && (c .= NaN; continue)
            c .-= sum(c) / length(c)
            c ./= norm(c)
        end
        Y
    end
    whole = [count(m) < minSamples ? zeros(0, 0) : standardized(findall(m), g) for (m, g) in zip(kinds, members)]
    R2 = fill(NaN, p, p)
    _with_single_blas(Threads.nthreads()) do
        Threads.@threads for j in 1:p
            for (k, m) in enumerate(kinds)
                rows = findall(m .& masks[j])
                length(rows) < minSamples && continue
                x = X[rows, j]
                constant(x) && continue
                Y = length(rows) == count(m) ? whole[k] : standardized(rows, members[k])
                R2[members[k], j] = sum(abs2, space(x)' * Y; dims=1)
            end
        end
    end
    clamp!(R2, 0.0, 1.0)
end

function _symmetrized(R2, method)
    _setdiag!(R2, 1.0)
    method == "none" && return R2
    f = method == "min" ? min : method == "max" ? max : (a, b) -> (a + b) / 2
    [f(R2[i, j], R2[j, i]) for i in axes(R2, 1), j in axes(R2, 2)]
end
_check_symmetrization(m) = m in ("none", "min", "max", "mean") || throw(ArgumentError("Unrecognized symmetrization method \"$m\"."))

"""
    adjacency_polyReg(datExpr; degree=3, symmetrizationMethod="mean") -> Matrix

Adjacency of two genes as the R^2 of a polynomial regression of one on the other, which detects relationships that are not
monotonic. `symmetrizationMethod` combines the two directions: `"mean"`, `"min"`, `"max"`, or `"none"` for the matrix whose entry
`[i, j]` is the fit of gene `i` by a curve in gene `j`.

Pairs with a constant gene or with no more than `degree` common samples get `NaN`. A gene with few distinct values gets the
polynomial of the highest degree it allows, where R fails. R also compares the number of missing *samples* with the number of *genes*,
so it returns `NA` for pairs that could be calculated if there are few genes, and fails for others if there are many.
"""
function adjacency_polyReg(datExpr::AbstractMatrix{<:Real}; degree::Integer=3, symmetrizationMethod::AbstractString="mean")
    _check_symmetrization(symmetrizationMethod)
    degree >= 1 || throw(ArgumentError("'degree' must be at least 1"))
    _symmetrized(_curve_rsquare(Matrix{Float64}(datExpr), x -> _poly_space(x, degree), degree + 1), symmetrizationMethod)
end

"""
    adjacency_splineReg(datExpr; df=6 - (n < 100) - (n < 30), symmetrizationMethod="mean", knots=nothing,
                        Boundary_knots=nothing, intercept=false) -> Matrix

As [`adjacency_polyReg`](@ref), with natural cubic splines of `df` degrees of freedom and inner knots at quantiles, for `n` samples.
The last three arguments are those of R's `ns`: given `knots` replace `df`, and `intercept=true` means one knot fewer. A gene with
so many ties that all its knots fall on one boundary gets a straight line, where R fails.
"""
function adjacency_splineReg(datExpr::AbstractMatrix{<:Real}; df::Integer=6 - (size(datExpr, 1) < 100) - (size(datExpr, 1) < 30),
        symmetrizationMethod::AbstractString="mean", knots=nothing, Boundary_knots=nothing, intercept::Bool=false)
    _check_symmetrization(symmetrizationMethod)
    _symmetrized(_curve_rsquare(Matrix{Float64}(datExpr), x -> _spline_space(x, df, knots, Boundary_knots, intercept), 2),
                 symmetrizationMethod)
end
