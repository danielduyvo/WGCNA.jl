# R's default random stream: Mersenne-Twister with rejection sampling.
#
# WGCNA draws with `set.seed` + `sample`, so reproducing R's results on those
# paths needs R's stream, not merely a seeded one. `RRNG(seed)` is `set.seed(seed)`
# under R >= 3.6 defaults, and each function below consumes exactly the draws its R
# namesake does.

"""
    RRNG(seed)

R's default generator, seeded as `set.seed(seed)`. Pass one object through several
calls to continue a single stream, as R does with its global `.Random.seed`.
"""
mutable struct RRNG
    mt::Vector{UInt32}
    pos::Int
end

Base.copy(r::RRNG) = RRNG(copy(r.mt), r.pos)

function RRNG(seed::Integer)
    s = seed % UInt32
    for _ in 1:50
        s = 0x00010dcd * s + 0x00000001
    end
    # R fills 625 words and overwrites the first with the position marker.
    mt = Vector{UInt32}(undef, 624)
    s = 0x00010dcd * s + 0x00000001
    for i in 1:624
        s = 0x00010dcd * s + 0x00000001
        mt[i] = s
    end
    RRNG(mt, 624)
end

_as_rrng(r::RRNG) = r
_as_rrng(seed::Integer) = RRNG(seed)

"One `unif_rand()` draw."
function r_runif(r::RRNG)
    m = r.mt
    if r.pos >= 624
        @inbounds for k in 1:624
            y = (m[k] & 0x80000000) | (m[k % 624 + 1] & 0x7fffffff)
            m[k] = m[(k + 396) % 624 + 1] ⊻ (y >> 1) ⊻ (isodd(y) ? 0x9908b0df : 0x00000000)
        end
        r.pos = 0
    end
    y = m[r.pos += 1]
    y ⊻= y >> 11
    y ⊻= (y << 7) & 0x9d2c5680
    y ⊻= (y << 15) & 0xefc60000
    y ⊻= y >> 18
    clamp(y * 2.3283064365386963e-10, 2.328306437080797e-10, 1 - 2.328306437080797e-10)
end
r_runif(r::RRNG, n::Integer) = [r_runif(r) for _ in 1:n]

# R_unif_index: uniform on 0:n-1 by rejection from the enclosing power of two.
function _r_unif_index(r::RRNG, n::Int)
    n <= 0 && return 0
    bits = n == 1 ? 0 : 64 - leading_zeros(n - 1)
    while true
        v = 0
        for _ in 0:16:bits
            v = 65536 * v + floor(Int, r_runif(r) * 65536)
        end
        v &= (1 << bits) - 1
        v < n && return v
    end
end

"""
    r_sample(rng, n, size=n; replace=false) -> Vector{Int}

R's `sample.int(n, size, replace)`.
"""
function r_sample(r::RRNG, n::Integer, size::Integer=n; replace::Bool=false)
    if replace || size < 2
        size > n && !replace &&
            throw(ArgumentError("cannot take a sample larger than the population."))
        return [_r_unif_index(r, Int(n)) + 1 for _ in 1:size]
    end
    size > n && throw(ArgumentError("cannot take a sample larger than the population."))
    if n > 10_000_000 && size <= n / 2      # R redraws duplicates rather than list all of 1:n
        seen, picked = Set{Int}(), Vector{Int}(undef, size)
        for i in 1:size
            x = _r_unif_index(r, Int(n)) + 1
            while x in seen
                x = _r_unif_index(r, Int(n)) + 1
            end
            push!(seen, x)
            picked[i] = x
        end
        return picked
    end
    x = collect(1:Int(n))
    out = Vector{Int}(undef, size)
    m = Int(n)
    for i in 1:size
        j = _r_unif_index(r, m) + 1
        out[i] = x[j]
        x[j] = x[m]
        m -= 1
    end
    out
end

# Standard normal quantile, Wichura's AS 241, as in R's qnorm5 (lower tail).
function _qnorm(p::Float64)
    isnan(p) && return NaN
    0 <= p <= 1 || return NaN
    p == 0 && return -Inf
    p == 1 && return Inf
    q = p - 0.5
    if abs(q) <= 0.425
        r = 0.180625 - q * q
        return q * evalpoly(r, (3.387132872796366608, 133.14166789178437745, 1971.5909503065514427,
                13731.693765509461125, 45921.953931549871457, 67265.770927008700853,
                33430.575583588128105, 2509.0809287301226727)) /
            evalpoly(r, (1.0, 42.313330701600911252, 687.1870074920579083, 5394.1960214247511077,
                21213.794301586595867, 39307.89580009271061, 28729.085735721942674, 5226.495278852854561))
    end
    r = sqrt(-log(q < 0 ? p : 1 - p))
    v = if r <= 5
        r -= 1.6
        evalpoly(r, (1.42343711074968357734, 4.6303378461565452959, 5.7694972214606914055,
                3.64784832476320460504, 1.27045825245236838258, 0.24178072517745061177,
                0.0227238449892691845833, 7.7454501427834140764e-4)) /
            evalpoly(r, (1.0, 2.05319162663775882187, 1.6763848301838038494, 0.68976733498510000455,
                0.14810397642748007459, 0.0151986665636164571966, 5.475938084995344946e-4,
                1.05075007164441684324e-9))
    else
        r -= 5
        evalpoly(r, (6.6579046435011037772, 5.4637849111641143699, 1.7848265399172913358,
                0.29656057182850489123, 0.026532189526576123093, 0.0012426609473880784386,
                2.71155556874348757815e-5, 2.01033439929228813265e-7)) /
            evalpoly(r, (1.0, 0.59983220655588793769, 0.13692988092273580531, 0.0148753612908506148525,
                7.868691311456132591e-4, 1.8463183175100546818e-5, 1.4215117583164458887e-7,
                2.04426310338993978564e-15))
    end
    q < 0 ? -v : v
end

"""
    r_rnorm(rng[, n]; mean=0, sd=1)

R's `rnorm` under the default inversion method; two uniforms per draw.
"""
function r_rnorm(r::RRNG; mean::Real=0, sd::Real=1)
    # As in R, these cases draw nothing from the stream.
    (isnan(mean) || !isfinite(sd) || sd < 0) && return NaN
    (sd == 0 || !isfinite(mean)) && return Float64(mean)
    u = floor(134217728 * r_runif(r)) + r_runif(r)
    mean + sd * _qnorm(u / 134217728)
end
r_rnorm(r::RRNG, n::Integer; mean::Real=0, sd::Real=1) = [r_rnorm(r; mean=mean, sd=sd) for _ in 1:n]

# q[k] = sum_{i=1}^k log(2)^i / i!
const _REXP_Q = let q = Float64[], t = big(1.0), s = big(0.0)
    for i in 1:16
        t *= log(big(2.0)) / i
        s += t
        push!(q, Float64(s))
    end
    q
end

"""
    r_rexp(rng[, n]; rate=1)

R's `rexp` (Ahrens and Dieter 1972).
"""
function r_rexp(r::RRNG; rate::Real=1)
    (isnan(rate) || rate <= 0) && return NaN
    isinf(rate) && return 0.0
    q = _REXP_Q
    a = 0.0
    u = r_runif(r)
    while true
        u += u
        u > 1 && break
        a += q[1]
    end
    u -= 1
    u <= q[1] && return (a + u) * (1 / rate)
    i = 1
    umin = r_runif(r)
    while true
        umin = min(umin, r_runif(r))
        i += 1
        u > q[i] || break
    end
    (a + umin * q[1]) * (1 / rate)
end
r_rexp(r::RRNG, n::Integer; rate::Real=1) = [r_rexp(r; rate=rate) for _ in 1:n]
