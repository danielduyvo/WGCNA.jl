# Small numeric and matrix utilities from R/Functions.R.

_ismiss(::Missing) = true
_ismiss(x::AbstractFloat) = isnan(x)
_ismiss(x) = false

"Number of entries that are not missing."
nPresent(x) = count(!_ismiss, x)

"Standard error of the mean of `x`, ignoring missing values."
stdErr(x::AbstractVector{<:Real}) = sqrt(_var_narm(Float64.(x)) / nPresent(x))

"""
    corPvalueFisher(cor, nSamples; twoSided=true)

P-value of correlations by Fisher's z transform. `NaN` for fewer than three samples.
Arguments broadcast. One-sided p-values are small for *negative* correlations: a comment in
the R code says positive, but this is what R returns.
"""
function corPvalueFisher(cor, nSamples; twoSided::Bool=true)
    any(c -> abs(c) > 1, cor) && throw(ArgumentError("Some entries in 'cor' are out of normal range -1 to 1."))
    _fisher_p.(cor, nSamples, twoSided)
end
function _fisher_p(c, n, twoSided)
    n >= 3 || return NaN
    z = 0.5 * log((1 + c) / (1 - c)) * sqrt(n - 3)
    twoSided ? erfc(abs(z) / sqrt(2)) : erfc(-z / sqrt(2)) / 2
end

"""
    corPvalueStudent(cor, nSamples)

Asymptotic two-sided p-value of correlations from Student's t. Arguments broadcast.
"""
corPvalueStudent(cor, nSamples) = _student_p.(cor, nSamples)
function _student_p(c, n)
    (n > 2 && abs(c) <= 1) || return NaN
    2 * _pt_cdf(abs(sqrt(n - 2) * c / sqrt(1 - c^2)), n - 2; lower_tail=false)
end

"Run Julia's garbage collector. R's version is needed by its scripts; this is rarely useful."
collectGarbage() = (GC.gc(); nothing)

"""
    replaceMissing(x[, replaceWith])

Copy of `x` with `missing` and `NaN` replaced: by default `false`, 0 or `""` depending on
the element type.
"""
function replaceMissing(x::AbstractArray, replaceWith=_missing_default(nonmissingtype(eltype(x))))
    T = promote_type(nonmissingtype(eltype(x)), typeof(replaceWith))
    T[_ismiss(v) ? replaceWith : v for v in x]
end
_missing_default(::Type{Bool}) = false
_missing_default(::Type{T}) where {T<:Real} = zero(T)
_missing_default(::Type{<:AbstractString}) = ""
_missing_default(::Type) = throw(ArgumentError("Need 'replaceWith'."))

"""
    imputeByModule(data, labels; excludeUnassigned=false, unassignedLabel=<0 or "grey">,
                   scale=true, kwargs...)

Impute missing values with [`impute_knn`](@ref), one module at a time, so that neighbours
are genes of the same module. Missing labels count as unassigned. `data` is
samples-by-genes; with `scale` the result is standardized by column. `kwargs` go to
`impute_knn`, whose limits apply within each module.
"""
function imputeByModule(data::AbstractMatrix{<:Real}, labels::AbstractVector; excludeUnassigned::Bool=false,
                        unassignedLabel=nonmissingtype(eltype(labels)) <: Real ? 0 : "grey",
                        scale::Bool=true, kwargs...)
    length(labels) == size(data, 2) || throw(ArgumentError("need one label per column of data."))
    lab = replaceMissing(labels, unassignedLabel)
    X = scale ? _r_scale(Matrix{Float64}(data)) : Matrix{Float64}(data)
    for l in unique(lab)
        excludeUnassigned && l == unassignedLabel && continue
        cols = findall(==(l), lab)
        any(isnan, view(X, :, cols)) || continue
        X[:, cols] = permutedims(impute_knn(permutedims(X[:, cols]); kwargs...))
    end
    X
end

"""
    vectorizeMatrix(M; diag=false)

The upper triangle of a symmetric matrix as a vector (with the diagonal if `diag`), or all
entries of any other matrix, column by column.
"""
function vectorizeMatrix(M::AbstractMatrix{<:Real}; diag::Bool=false)
    n = size(M, 1)
    (n == size(M, 2) && !any(abs(M[i, j] - M[j, i]) >= 1e-14 for j in 1:n for i in 1:j)) || return vec(collect(M))
    [M[i, j] for j in 1:n for i in 1:(diag ? j : j - 1)]
end

"""
    lowerTri2matrix(x; diag=1)

Symmetric matrix from its lower triangle, stored by columns as in R's `dist`. A square
matrix, such as the result of [`dist`](@ref), only has its diagonal replaced. `diag` is a
number or a vector.
"""
function lowerTri2matrix(x::AbstractVector{<:Real}; diag=1)
    n = (1 + isqrt(1 + 8 * length(x))) ÷ 2
    n * (n - 1) ÷ 2 == length(x) || throw(ArgumentError("Input length does not translate into matrix."))
    M = zeros(n, n)
    k = 0
    for j in 1:n, i in (j + 1):n
        M[i, j] = M[j, i] = x[k += 1]
    end
    _setdiag!(M, diag)
end
function lowerTri2matrix(x::AbstractMatrix{<:Real}; diag=1)
    size(x, 1) == size(x, 2) || throw(ArgumentError("a matrix input must be square."))
    _setdiag!(Matrix{Float64}(x), diag)
end
function _setdiag!(M, d)
    for i in axes(M, 1)
        M[i, i] = d isa Number ? d : d[i]
    end
    M
end

"""
    transposeBigData(x; blocksize=20000)

Transposed copy of `x`. R needs blocks to transpose large matrices; `permutedims` is
already cache-friendly, so `blocksize` is checked but does not matter.
"""
function transposeBigData(x::AbstractMatrix; blocksize::Integer=20000)
    blocksize < 2 && throw(ArgumentError("This blocksize makes no sense. It should be a positive integer>1."))
    permutedims(x)
end

# R's signif (nmath/fprec.c).
function _r_signif(x::Float64, digits::Integer)
    (!isfinite(x) || x == 0 || digits > 22) && return x
    a = abs(x)
    l10 = log10(a)
    e10 = max(digits, 1) - 1 - floor(Int, l10)
    abs(l10) < 306 || return round(x; sigdigits=max(digits, 1))
    p10 = 1.0
    e10 > 308 && (p10 = 10.0^(e10 - 308); e10 = 308)
    pow10 = _r_pow10(abs(e10))
    copysign(e10 > 0 ? round((a * pow10) * p10) / pow10 / p10 : round(a / pow10) * pow10, x)
end
function _r_pow10(n::Int)       # R_pow_di: repeated squaring
    r, b = 1.0, 10.0
    while true
        isodd(n) && (r *= b)
        (n >>= 1) == 0 && return r
        b *= b
    end
end

"""
    signifNumeric(x; digits, fnc="signif")

Round the columns of `x` that contain non-integers to `digits` significant digits, leaving
integer-valued columns alone. `x` is a matrix, a vector, or a `NamedTuple` of columns, whose
non-numeric columns are kept. `fnc` may also be a function `f(value, digits)`.
"""
function signifNumeric(x::AbstractVecOrMat{<:Real}; digits::Integer, fnc="signif")
    f = _signif_fnc(fnc)
    out = Array{Float64}(x)
    for c in (out isa Vector ? (view(out, :),) : eachcol(out))
        any(v -> !isnan(v) && round(v) != v, c) && (c .= f.(c, digits))
    end
    out
end
signifNumeric(x::NamedTuple; digits::Integer, fnc="signif") =
    map(c -> eltype(c) <: Real && !(eltype(c) <: Bool) ? signifNumeric(c; digits=digits, fnc=fnc) : c, x)
_signif_fnc(f::Function) = f
_signif_fnc(f) = f == "signif" ? _r_signif :
    throw(ArgumentError("fnc must be \"signif\" or a function of a value and digits."))
