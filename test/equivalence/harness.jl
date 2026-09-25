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

"Compare two matrices; NaN matches only NaN. Returns (maxabs, maxrel, nan_mismatch, ok)."
function compare(A::AbstractMatrix, B::AbstractMatrix)
    size(A) == size(B) || error("size mismatch $(size(A)) vs $(size(B))")
    maxabs = 0.0
    maxrel = 0.0
    nanmm = 0
    for i in axes(A, 1), j in axes(A, 2)
        a, b = A[i, j], B[i, j]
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

end # module
