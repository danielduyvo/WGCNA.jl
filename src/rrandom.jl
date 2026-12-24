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
    n > 10_000_000 && size <= n / 2 &&
        throw(ArgumentError("R's hashed sampling path (n > 1e7) is not ported."))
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
