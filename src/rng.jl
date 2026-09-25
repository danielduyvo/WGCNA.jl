# Scoped random-number generation utilities.
#
# WGCNA.jl keeps randomness *scoped and reproducible*: every RNG-consuming
# high-level operation accepts (or derives) from a `seed` argument and uses a fresh,
# Julia-native RNG rather than mutating global RNG state. This avoids the global
# `.Random.seed` races in R/WGCNA while keeping results deterministic given a seed.
#
# Parity note: this is NOT an attempt to replicate R's Mersenne-Twister + sample()
# streams bit-for-bit. Module assignments, KME etc. are verified against R by the
# adjusted Rand index (>= 0.98) rather than exact label equality. See
# docs/equivalence.md.

const _default_seed = 54321  # same default as R WGCNA's `randomSeed` argument

"""
    rng_for(seed) -> <AbstractRNG>

Return a fresh RNG deterministically derived from `seed`. Deterministic across
processes and Julia versions (uses Xoshiro with a fixed stream).
"""
function rng_for(seed::Integer)
    seed < 0 && throw(ArgumentError("seed must be non-negative"))
    Xoshiro(UInt64(seed % typemax(UInt64)))
end

"""
    make_seed(seed) -> Int

Turn a user-supplied `seed` (which may be `nothing`) into a concrete integer seed,
scoped to this call. Deterministic given the same input.
"""
make_seed(seed::Integer) = seed
make_seed(seed::Nothing) = _default_seed

"""
    seeded(f, seed, args...)

Execute `f(rng, args...)` with a fresh RNG seeded from `seed` (or the default).
Returns the result of `f`. The global RNG is never touched.
"""
function seeded(f::F, seed::Integer, args...) where {F}
    rng = rng_for(seed)
    f(rng, args...)
end
seeded(f::F, seed::Nothing, args...) where {F} = seeded(f, _default_seed, args...)
