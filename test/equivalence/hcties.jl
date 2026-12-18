# Tie-heavy hclust corpus: rebuild the inputs generate_hclust_ties.R clustered
# and compare `hclust` against fastcluster's recorded output, exactly.
#
# Shared by test/runtests.jl and compare_hcties.jl. Assumes `WGCNA` is loaded
# and `DelimitedFiles` is available.

module HcTies

using DelimitedFiles
using WGCNA

const MOD = 2147483647

"Advance the Park-Miller stream `n` times from state `x`; returns (draws, state)."
function draws(x::Int, n::Int)
    out = Vector{Float64}(undef, n)
    @inbounds for k in 1:n
        x = (16807 * x) % MOD
        out[k] = x
    end
    out, x
end

"""
    condensed(kind, n, seed) -> Vector{Float64}

The row-major strict upper triangle generate_hclust_ties.R builds for a case.
Each value is one correctly rounded IEEE operation on exact integers, so it is
bitwise identical to R's.
"""
function condensed(kind::AbstractString, n::Int, seed::Int)
    nn = (n * (n - 1)) >> 1
    pts(dim, K) = begin
        v, _ = draws(seed, n * dim)
        permutedims(reshape(v .% K, dim, n))      # R: matrix(..., byrow = TRUE)
    end
    pairs = [(i, j) for i in 1:(n - 1) for j in (i + 1):n]
    if kind == "int3"
        return 1 .+ first(draws(seed, nn)) .% 3
    elseif kind == "int10"
        return 1 .+ first(draws(seed, nn)) .% 10
    elseif kind == "round2"
        return floor.(first(draws(seed, nn)) ./ MOD .* 100) ./ 100
    elseif kind == "cont"
        return first(draws(seed, nn)) ./ MOD
    elseif kind == "zeros"
        return [(-0.0, 0.0, 1.0, 2.0)[Int(x % 4) + 1] for x in first(draws(seed, nn))]
    elseif kind == "grid1d"
        P = pts(1, 5)
        return [abs(P[i, 1] - P[j, 1]) for (i, j) in pairs]
    elseif kind == "grid2d"
        P = pts(2, 5)
        return [sqrt((P[i, 1] - P[j, 1])^2 + (P[i, 2] - P[j, 2])^2) for (i, j) in pairs]
    elseif kind == "manh3d"
        P = pts(3, 4)
        return [abs(P[i, 1] - P[j, 1]) + abs(P[i, 2] - P[j, 2]) + abs(P[i, 3] - P[j, 3])
                for (i, j) in pairs]
    end
    error("unknown kind $kind")
end

"Expand a condensed vector into the symmetric matrix `hclust` takes."
function square(v::Vector{Float64}, n::Int)
    D = zeros(n, n)
    k = 0
    @inbounds for i in 1:(n - 1), j in (i + 1):n
        k += 1
        D[i, j] = v[k]
        D[j, i] = v[k]
    end
    D
end

# Read every reference cell as text: R writes heights with sprintf("%a"), and
# parsing the hex literal here (rather than letting readdlm guess) keeps it exact.
parsehex(s::AbstractString) = parse(Float64, s)
int(s::AbstractString) = parse(Int, s)

"""
    load(dir, prefix="hcties") -> (cases, probe, ref)

`cases`: vector of (case, kind, n, seed); `probe`: case => [(k, value)];
`ref`: (case, method) => (merge, height, order).
"""
function load(dir::AbstractString, prefix::AbstractString="hcties")
    c, _ = readdlm(joinpath(dir, "$(prefix)_cases.csv"), ',', String; header=true)
    cases = [(int(c[i, 1]), c[i, 2], int(c[i, 3]), int(c[i, 4])) for i in 1:size(c, 1)]
    p, _ = readdlm(joinpath(dir, "$(prefix)_input_probe.csv"), ',', String; header=true)
    probe = Dict{Int,Vector{Tuple{Int,Float64}}}()
    for i in 1:size(p, 1)
        push!(get!(probe, int(p[i, 1]), Tuple{Int,Float64}[]), (int(p[i, 2]), parsehex(p[i, 3])))
    end
    r, _ = readdlm(joinpath(dir, "$(prefix)_fastcluster.csv"), ',', String; header=true)
    rows = Dict{Tuple{Int,String},Vector{Int}}()
    for i in 1:size(r, 1)
        push!(get!(rows, (int(r[i, 1]), r[i, 2]), Int[]), i)
    end
    ref = Dict{Tuple{Int,String},Tuple{Matrix{Int},Vector{Float64},Vector{Int}}}()
    for (key, ix) in rows
        n = length(ix)
        ix = sort(ix; by=i -> int(r[i, 3]))
        merge = [int(r[ix[s], c]) for s in 1:(n - 1), c in (4, 5)]
        height = [parsehex(r[ix[s], 6]) for s in 1:(n - 1)]
        order = [int(r[ix[s], 7]) for s in 1:n]
        ref[key] = (merge, height, order)
    end
    cases, probe, ref
end

"""
    run(dir, prefix="hcties"; methods=nothing) -> Vector of NamedTuples

One entry per (case, method): whether the rebuilt input matched the probe, and
whether merge, height (bitwise, `===`) and order matched fastcluster.
"""
function run(dir::AbstractString, prefix::AbstractString="hcties"; methods=nothing)
    cases, probe, ref = load(dir, prefix)
    out = NamedTuple[]
    for (case, kind, n, seed) in cases
        v = condensed(kind, n, seed)
        input_ok = all(v[k] === val for (k, val) in probe[case])
        D = square(v, n)
        for mth in ("single", "complete", "average", "mcquitty", "ward.D", "ward.D2",
                    "centroid", "median")
            haskey(ref, (case, mth)) || continue
            methods === nothing || mth in methods || continue
            rm, rh, ro = ref[(case, mth)]
            hc = hclust(D; method=mth)
            push!(out, (case=case, kind=kind, n=n, method=mth, input_ok=input_ok,
                        merge_ok=hc.merge == rm,
                        height_ok=length(hc.height) == length(rh) &&
                                  all(hc.height .=== rh),
                        order_ok=hc.order == ro,
                        maxabs=maximum(abs.(hc.height .- rh); init=0.0)))
        end
    end
    out
end

end # module
