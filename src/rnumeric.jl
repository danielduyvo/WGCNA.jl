# Small numeric helpers that reproduce base-R behaviour used by several files.

_nn(v) = filter(!isnan, v)
_mean_narm(v) = (w = _nn(v); isempty(w) ? NaN : sum(w) / length(w))
_var_narm(v) = (w = _nn(v); length(w) < 2 ? NaN : var(w))
_sd_narm(v) = sqrt(_var_narm(v))
_colmap(f, X) = Float64[f(view(X, :, j)) for j in axes(X, 2)]

# R's which.max: first maximum ignoring NaN; 0 when nothing is comparable.
function _which_max(v)
    best = 0
    for i in eachindex(v)
        isnan(v[i]) && continue
        (best == 0 || v[i] > v[best]) && (best = i)
    end
    best
end

"R's `scale(X)`: centre and divide by the sample sd, ignoring NaN."
function _r_scale(X::AbstractMatrix{Float64}; center::Bool=true, scale::Bool=true)
    out = Matrix{Float64}(X)
    for j in axes(out, 2)
        c = view(out, :, j)
        center && (c .-= _mean_narm(c))
        if scale
            w = _nn(c)
            c ./= sqrt(sum(abs2, w; init=0.0) / max(1, length(w) - 1))
        end
    end
    out
end

# rank(x, ties.method="average"), with NaN ranked last in order of appearance
# (na.last=TRUE).
function _rank_average(x::AbstractVector{<:Real})
    n = length(x)
    ord = sortperm(x; by=v -> (isnan(v), isnan(v) ? 0.0 : Float64(v)))
    r = Vector{Float64}(undef, n)
    i = 1
    while i <= n
        j = i
        while !isnan(x[ord[i]]) && j < n && x[ord[j + 1]] == x[ord[i]]
            j += 1
        end
        for k in i:j
            r[ord[k]] = (i + j) / 2
        end
        i = j + 1
    end
    r
end

# solve(A): errors, as R does, when A is singular to working precision.
function _r_solve(A::AbstractMatrix{Float64})
    F = lu(A; check=false)
    issuccess(F) || throw(SingularException(0))
    Ai = inv(F)
    rc = 1 / (opnorm(A, 1) * opnorm(Ai, 1))
    rc < eps(Float64) && throw(SingularException(0))
    Ai
end

"""
    _lm_coef(X, Y) -> coefficients

Least-squares coefficients of the columns of `Y` on those of `X`. Columns of `X`
that depend on earlier ones (R's `lm` tolerance, 1e-7) get `NaN`, as in `coef(lm(...))`.
"""
function _lm_coef(X::AbstractMatrix{Float64}, Y::AbstractMatrix{Float64})
    n, p = size(X)
    Q = Matrix{Float64}(undef, n, 0)
    keep = Int[]
    for j in 1:p
        length(keep) == n && break
        v = X[:, j]
        nrm = norm(v)
        for _ in 1:2
            v -= Q * (Q' * v)
        end
        nv = norm(v)
        nv <= 1e-7 * nrm && continue
        Q = hcat(Q, v ./ nv)
        push!(keep, j)
    end
    B = fill(NaN, p, size(Y, 2))
    B[keep, :] = qr(X[:, keep]) \ Y
    B
end

# Hypergeometric upper tail P(X > q): m white, n black, k drawn. Sums ratios of
# neighbouring terms outward from the mode, so it neither overflows nor cancels.
function _phyper_upper(q::Int, m::Int, n::Int, k::Int; logp::Bool=false)
    lo, hi = max(0, k - n), min(m, k)
    start = q + 1
    start > hi && return logp ? -Inf : 0.0
    start <= lo && return logp ? 0.0 : 1.0
    up(i) = (m - i) / (i + 1) * ((k - i) / (n - k + i + 1))      # f(i+1)/f(i)
    function series(i0, i1, step)                                # sum f(i)/f(i0)
        s = t = 1.0
        i = i0
        while i != i1
            t *= step > 0 ? up(i) : 1 / up(i - 1)
            s += t
            t < 1e-20 * s && break
            i += step
        end
        s
    end
    mode = clamp(floor(Int, (m + 1) * ((k + 1) / (m + n + 2))), lo, hi)
    total = series(mode, hi, 1) + series(mode, lo, -1) - 1
    logf(i) = i >= mode ? sum(log(up(j)) for j in mode:(i - 1); init=0.0) :
                          -sum(log(up(j)) for j in i:(mode - 1); init=0.0)
    if start > mode
        lt = logf(start) + log(series(start, hi, 1)) - log(total)
        return logp ? lt : exp(lt)
    end
    lower = exp(logf(start - 1)) * series(start - 1, lo, -1) / total
    logp ? log1p(-lower) : 1 - lower
end

"Format a number as R's `write.table` does: up to 15 digits, fixed unless longer."
function _r_num2str(x::Real)
    isnan(x) && return "NA"
    isinf(x) && return x > 0 ? "Inf" : "-Inf"
    x == 0 && return "0"
    m = match(r"^(-?)(\d)(?:\.(\d*?)0*)?e([+-])(\d+)$", @sprintf("%.14e", x))
    sgn, frac, ex = m[1], something(m[3], ""), parse(Int, m[4] * m[5])
    sci = string(sgn, m[2], isempty(frac) ? "" : "." * frac, "e", m[4], lpad(abs(ex), 2, '0'))
    nd = max(0, length(frac) - ex)
    fixed = Printf.format(Printf.Format("%.$(nd)f"), x)
    length(fixed) <= length(sci) ? fixed : sci
end
_r_num2str(x) = string(x)

# Resolve R's `corFnc`-style argument (a name or a function) to `f(X, Y)`.
function _assoc_function(f, options)
    g = _pairwise(_cor_function(f))
    opts = _cor_options(options)
    (X, Y) -> g(X, Y; opts...)
end
# R passes use = "p" wherever it takes corOptions; `cor` and `bicor` themselves refuse missing values by default.
_cor(X...; use="pairwise.complete.obs", options...) = cor(X...; use=use, options...)
_bicor(X...; use="pairwise.complete.obs", options...) = bicor(X...; use=use, options...)
_pairwise(f) = f === cor ? _cor : f === bicor ? _bicor : f
_cor_options(o) = NamedTuple(o)
_cor_options(o::AbstractDict) = NamedTuple(Symbol(k) => v for (k, v) in o)
_cor_options(o::AbstractString) =
    throw(ArgumentError("corOptions must be a NamedTuple such as (maxPOutliers=0.05,), not text."))
_cor_function(f) = f isa Function ? f :
    f == "cor" ? cor :
    f == "bicor" ? bicor :
    throw(ArgumentError("Unrecognized correlation function \"$f\"; use \"cor\", \"bicor\" or a function."))

# Whether labels are numbers, whatever the element type of their array; missing ones do not count, nor do true and false.
_numeric_labels(x) = nonmissingtype(eltype(x)) === Bool ? false : eltype(x) <: Number ||
    (any(!ismissing, x) ? all(l -> l isa Number && !(l isa Bool), skipmissing(x)) : nonmissingtype(eltype(x)) <: Number)

# Levels of a label vector as R's `factor` orders and prints them: numbers by value, missing ones left out.
_label_levels(labels) = _r_string.(sort(unique(filter(!isnan_or_missing, labels))))

_colmat(v::AbstractVector) = reshape(Float64.(v), :, 1)
_colmat(M::AbstractMatrix) = Matrix{Float64}(M)

# Input as a plain matrix of Float64, without copying if it is one.
_float(X::Matrix{Float64}) = X
_float(X::AbstractMatrix{<:Real}) = Matrix{Float64}(X)
