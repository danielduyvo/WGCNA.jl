# Networks of mutual information (R/mutualInfoAdjacency.R, R/AFcorMI.R).
#
# R uses three packages: `infotheo` for equal-width bins and the entropies behind the mutual
# information, `minet` as a wrapper of it, and `entropy` for the entropy of each column. The two
# packages use different formulas for method "shrink" and "SG"; both are followed here.

# Number the distinct values of a column 1:K; 0 stands for a missing value.
function _codes(x::AbstractVector)
    seen = Dict{eltype(x),Int}()
    codes = [_absent(v) ? 0 : get!(() -> length(seen) + 1, seen, v) for v in x]
    codes, length(seen)
end
_absent(v) = v === missing || (v isa AbstractFloat && isnan(v))

# infotheo's bins of equal width. The bin edges use one rounding, as in compiled C on ARM.
function _equal_width(x::AbstractVector{Float64}, nbins::Int)
    present = filter(!isnan, x)
    isempty(present) && return x
    lo, hi = extrema(present)
    isfinite(hi - lo) || throw(ArgumentError("datE has infinite values, or a range that is too large."))
    width = (hi - lo) / nbins
    edge(b) = fma(Float64(b), width, lo)
    map(x) do v
        isnan(v) && return NaN
        width == 0 && return 1.0
        b = floor(Int, (v - lo) / width)
        while b > 0 && edge(b) > v
            b -= 1
        end
        while edge(b + 1) <= v
            b += 1
        end
        Float64(b == nbins ? nbins : b + 1)
    end
end

# Share of the uniform distribution over K cells in the James-Stein estimate of their frequencies f from n
# observations (Hausser and Strimmer, JMLR 2009, 10:1469). All of it if f is uniform.
function _shrinkage(f, n::Int, K::Int)
    distance = sum(u -> abs2(u - 1 / K), f)
    distance == 0 ? 1.0 : clamp(sum(u -> u * (1 - u), f) / ((n - 1) * distance), 0.0, 1.0)
end

# Entropy from counts, as package entropy has it.
function _entropy_column(counts::Vector{Int}, method::AbstractString)
    n, K = sum(counts), length(counts)
    K == 0 && return method == "MM" ? -Inf : 0.0
    f = counts ./ n
    if method == "SG"
        f = (counts .+ 1 / K) ./ (n + 1)
    elseif method == "shrink"
        lambda = _shrinkage(f, n, K)
        f = lambda / K .+ (1 - lambda) .* f
    end
    -sum(u -> u * log(u), f) + (method == "MM" ? (K - 1) / 2n : 0.0)
end

# Entropy from the first K entries of `counts`, as infotheo has it. `term[c + 1]` is what a count of c adds.
function _entropy_cells(counts::Vector{Int}, K::Int, method::AbstractString, term::Vector{Float64})
    n = 0
    @inbounds for k in 1:K
        n += counts[k]
    end
    n == 0 && return NaN
    if method != "shrink"
        s = 0.0
        @inbounds for k in 1:K
            s += term[counts[k] + 1]
        end
        method == "SG" && return digamma(n + 1.0) - s / n
        return log(n) - s / n + (method == "MM" ? (K - 1) / 2n : 0.0)
    end
    _entropy_shrink(view(counts, 1:K), n)
end

function _entropy_shrink(counts, n::Int)
    K = length(counts)
    K == 1 && return NaN                            # as in R
    lambda = _shrinkage((c / n for c in counts), n, K)
    lambda == 1 && return log(K)
    # Mean entropy under a Dirichlet distribution whose prior weight, n * lambda / (1 - lambda), gives the same shrinkage.
    prior = n * lambda / (1 - lambda) / K
    digamma(n / (1 - lambda) + 1) - (1 - lambda) / n * sum(c -> (c + prior) * digamma(c + prior + 1), counts)
end

# Mutual information of all pairs of columns, given as codes; the diagonal is left at 0.
function _mutual_information(codes::Matrix{Int32}, K::Vector{Int}, method::AbstractString)
    n, p = size(codes)
    term = method == "SG" ? [c * digamma(c + 1.0) for c in 0:n] : [c == 0 ? 0.0 : c * log(c) for c in 0:n]
    single = map(1:p) do j
        tally = zeros(Int, K[j])
        foreach(c -> c > 0 && (tally[c] += 1), view(codes, :, j))
        _entropy_cells(tally, K[j], method, term)
    end
    MI = zeros(p, p)
    _parallel(p, 0) do next
        tally, cells = zeros(Int, maximum(K; init=0)), zeros(Int, n)
        while (i = next()) > 0
            # Samples in the order of the bins of column i, so that one row of the table is counted at a time.
            order = sortperm(view(codes, :, i))
            for j in 1:(i - 1)
                MI[i, j] = MI[j, i] = _pair_information(codes, order, i, j, tally, cells, method, term, single)
            end
        end
    end
    MI
end

function _pair_information(codes, order, i, j, tally, cells, method, term, single)
    n, K, a = length(order), 0, 1
    @inbounds while a <= n
        bin = codes[order[a], i]
        b = a
        while b <= n && codes[order[b], i] == bin
            c = codes[order[b], j]
            bin > 0 && c > 0 && (tally[c] += 1)
            b += 1
        end
        for s in a:(b - 1)
            c = codes[order[s], j]
            if c > 0 && tally[c] > 0
                cells[K += 1] = tally[c]
                tally[c] = 0
            end
        end
        a = b
    end
    mi = single[i] + single[j] - _entropy_cells(cells, K, method, term)
    mi < 0 ? 0.0 : mi
end

"""
    mutualInfoAdjacency(datE; discretizeColumns=true, entropyEstimationMethod="MM", numberBins=nothing)

Networks from the mutual information (in nats) between the columns of `datE`, which has samples in rows. Values are put into
`numberBins` bins of equal width per column (default: the root of the number of samples, rounded down). With
`discretizeColumns=false`, `datE` must hold whole numbers or, in Julia, any labels.

`entropyEstimationMethod` is `"MM"` (Miller-Madow), `"ML"`, `"shrink"` or `"SG"` (Schürmann-Grassberger); others give a warning
and `"MM"`. Returns a NamedTuple with `Entropy`, `MutualInformation` and, for entropies H and information I, the adjacencies
`AdjacencySymmetricUncertainty` S = 2I/(H₁+H₂), `AdjacencyUniversalVersion1` S/(2-S) and `AdjacencyUniversalVersion2` I/max(H₁,H₂).

Missing values are left out pair by pair. In R this holds only for `discretizeColumns=FALSE`; otherwise they form a bin of their
own, so that genes missing in the same samples look related. Also unlike R, columns with values beyond ±2³¹ get
proper bins, and `"shrink"` works for more than 46,340 samples. As in R, a constant column has `NaN` information with every other
column under `"shrink"`, and the information under `"SG"` uses a prior weight of 0, not 1/(number of bins).
"""
function mutualInfoAdjacency(datE::AbstractMatrix; discretizeColumns::Bool=true, entropyEstimationMethod::AbstractString="MM",
        numberBins::Union{Nothing,Real}=nothing)
    method = entropyEstimationMethod
    if !(method in ("MM", "ML", "shrink", "SG"))
        @warn "The entropy estimation method is none of MM, ML, shrink and SG. MM will be used."
        method = "MM"
    end
    n, p = size(datE)
    p > 1 || throw(ArgumentError("The number of columns of datE must be larger than 1"))
    bins = trunc(Int, something(numberBins, sqrt(n)))
    bins > 1 || throw(ArgumentError("numberBins should be larger than 1."))
    codes, K = Matrix{Int32}(undef, n, p), zeros(Int, p)
    for j in 1:p
        x = view(datE, :, j)
        if discretizeColumns
            all(v -> v === missing || v isa Real, x) || throw(ArgumentError("datE must be numeric if discretizeColumns is true."))
            x = _equal_width(Float64[v === missing ? NaN : v for v in x], bins)
        elseif !all(v -> _absent(v) || !(v isa Real) || isinteger(v), x)
            throw(ArgumentError("datE must hold whole numbers if discretizeColumns is false."))
        end
        codes[:, j], K[j] = _codes(x)
    end
    H = map(1:p) do j
        counts = zeros(Int, K[j])
        foreach(c -> c > 0 && (counts[c] += 1), view(codes, :, j))
        _entropy_column(counts, method)
    end
    MI = _mutual_information(codes, K, method)
    for j in 1:p
        MI[j, j] = H[j]
    end
    S = 2 .* MI ./ (H .+ H')
    (Entropy=H, MutualInformation=MI, AdjacencySymmetricUncertainty=S, AdjacencyUniversalVersion1=S ./ (2 .- S),
     AdjacencyUniversalVersion2=MI ./ max.(H, H'))
end

"""
    AFcorMI(r, m)

Predict `AdjacencyUniversalVersion2` of [`mutualInfoAdjacency`](@ref) from a correlation, or an array of them, over `m` samples.
"""
function AFcorMI(r::Real, m::Real)
    D = 0.43 * m^(-0.3)
    epsilon = D^2.2
    x = 1 + epsilon - r^2
    x < 0 ? NaN : log(x) / log(epsilon) * (1 - D) + D
end
AFcorMI(r::AbstractArray, m::Real) = AFcorMI.(r, m)
