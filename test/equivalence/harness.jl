# Shared R↔Julia equivalence harness.
#
# Loads the fixture/reference CSVs produced by generate_fixtures.R and compares
# a Julia result against the R reference with an absolute+relative gate.

module EquivHarness

using DelimitedFiles

const DATADIR = joinpath(@__DIR__, "data")
const REFDIR = joinpath(@__DIR__, "ref")

const RTOL = 1e-10
const ATOL = 1e-12

"Read a fixture/reference CSV, mapping R's \"NA\" to NaN."
function readmat(path::AbstractString)
    raw, _ = readdlm(path, ',', Any, header = true)
    M = Matrix{Float64}(undef, size(raw, 1), size(raw, 2))
    cell(x) = x === missing ? NaN :
              x isa AbstractString ? (x == "NA" ? NaN : parse(Float64, x)) : Float64(x)
    for j in 1:size(raw, 2), i in 1:size(raw, 1)
        M[i, j] = cell(raw[i, j])
    end
    M
end

"""Compare two arrays elementwise; NaN matches only NaN. Returns (maxabs, maxrel, nan_mismatch, ok)."""
function compare(A::AbstractArray, B::AbstractArray)
    size(A) == size(B) || error("size mismatch $(size(A)) vs $(size(B))")
    maxabs = 0.0
    maxrel = 0.0
    nanmm = 0
    for i in eachindex(A, B)
        a, b = A[i], B[i]
        if isnan(a) && isnan(b)
            continue
        elseif isnan(a) != isnan(b)
            nanmm += 1
        else
            d = abs(a - b)
            maxabs = max(maxabs, d)
            denom = max(abs(a), abs(b))
            denom > 0 && (maxrel = max(maxrel, d / denom))
        end
    end
    ok = nanmm == 0 && (maxrel <= RTOL || maxabs <= ATOL)
    maxabs, maxrel, nanmm, ok
end

"Run one (fixture, op, refname) case. Returns the comparison tuple, or nothing if no reference."
function check_case(fixture::AbstractString, key::AbstractString, f)
    datpath = joinpath(DATADIR, "$(fixture).csv")
    refpath = joinpath(REFDIR, "$(fixture)_$(key).csv")
    (isfile(datpath) && isfile(refpath)) || return nothing
    X = readmat(datpath)
    A = f(X)
    B = readmat(refpath)
    compare(A, B)
end

"Read a single-column reference CSV as a Vector{String}, skipping the \"value\" header."
function readstrings(path::AbstractString)
    raw, _ = readdlm(path, ',', String, header = true)
    vec(raw)
end

"""
    compare_strings(A, B) -> (nmismatch, ok)

Exact elementwise comparison for discrete results (color names, integer labels).
Returns the number of differing positions rather than a tolerance, since these
outputs are categorical.
"""
function compare_strings(A::AbstractVector{<:AbstractString}, B::AbstractVector{<:AbstractString})
    length(A) == length(B) || error("length mismatch $(length(A)) vs $(length(B))")
    nm = 0
    for i in eachindex(A, B)
        A[i] == B[i] || (nm += 1)
    end
    (nm, nm == 0)
end

"Run one named string-valued case: compare `f()` against `ref/<key>.csv`."
function check_strings(f, key::AbstractString)
    refpath = joinpath(REFDIR, "$(key).csv")
    isfile(refpath) || return nothing
    A = string.(f())
    B = readstrings(refpath)
    compare_strings(A, B)
end

end # module
