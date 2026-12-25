# Cell type proportions and means in mixed samples (R/populationMeansInAdmixture.R,
# R/proportionsInAdmixture.R): Abbas et al. 2009, PLoS ONE 4:e6098; Shen-Orr et al. 2010.

"""
    populationMeansInAdmixture(datProportions, datE_Admixture; scaleProportionsTo1=true,
        scaleProportionsInCelltype=true, setMissingProportionsToZero=false) -> Matrix (genes x cell types)

Mean expression of each gene (column of `datE_Admixture`) in each cell type, estimated by regressing expression in mixed
samples on their cell type proportions (samples x cell types). Rows of proportions are scaled to sum to 1 unless
`scaleProportionsTo1=false`; if they then do not, the regression has an intercept.

As in R, `scaleProportionsInCelltype` centres the *last* cell type only, and a sample with any missing value, in whichever gene,
is left out for all genes.
"""
function populationMeansInAdmixture(datProportions::AbstractVecOrMat{<:Real}, datE_Admixture::AbstractVecOrMat{<:Real};
        scaleProportionsTo1::Bool=true, scaleProportionsInCelltype::Bool=true, setMissingProportionsToZero::Bool=false)
    P, E = _colmat(datProportions), _colmat(datE_Admixture)
    size(P, 1) == size(E, 1) || throw(ArgumentError("The numbers of samples (rows) of datProportions and datE_Admixture differ."))
    rows(f) = join(findall(f, collect(eachrow(P))), ",")
    any(isnan, P) && @warn "datProportions contains missing proportions in row(s) $(rows(r -> any(isnan, r)))."
    setMissingProportionsToZero && replace!(P, NaN => 0.0)
    any(<(0), P) && throw(ArgumentError("datProportions contains negative numbers in row(s) $(rows(r -> any(<(0), r)))."))
    total(r) = sum(_nn(r); init=0.0)
    sumsTo1 = all(r -> 0.99999 <= total(r) <= 1.0000001, eachrow(P))
    if scaleProportionsTo1
        sumsTo1 || @warn "The proportions of some samples do not sum to 1. They will be scaled, unless scaleProportionsTo1=false."
        P ./= [total(r) for r in eachrow(P)]
        sumsTo1 = true
    end
    scaleProportionsInCelltype && (P[:, end] .-= _mean_narm(P[:, end]))
    ok = [!any(isnan, view(P, i, :)) && !any(isnan, view(E, i, :)) for i in axes(P, 1)]
    any(ok) || throw(ArgumentError("no sample is without missing values."))
    X = sumsTo1 ? P[ok, :] : hcat(ones(count(ok)), P[ok, :])
    B = _lm_coef(X, E[ok, :])
    permutedims(sumsTo1 ? B : B[2:end, :])
end

# LINPACK's estimate (dtrco) of the 1-norm condition number of an upper triangular matrix.
function _triangular_condition(T::AbstractMatrix{Float64})
    n = size(T, 1)
    size1 = maximum(sum(abs, view(T, 1:j, j)) for j in 1:n)
    z, ek = zeros(n), 1.0
    shrink(k, r) = (s = abs(T[k, k]) / abs(r); z .*= s; s)
    for k in 1:n
        z[k] != 0 && (ek = copysign(ek, -z[k]))
        abs(ek - z[k]) > abs(T[k, k]) && (ek *= shrink(k, ek - z[k]))
        up, down = ek - z[k], -ek - z[k]
        s, sm = abs(up), abs(down)
        up, down = T[k, k] == 0 ? (1.0, 1.0) : (up / T[k, k], down / T[k, k])
        if k < n
            later = (k + 1):n
            sm += sum(abs(z[j] + down * T[k, j]) for j in later)
            s += sum(abs(z[j] + up * T[k, j]) for j in later)
            s < sm && (up = down)
            for j in later
                z[j] += up * T[k, j]
            end
        end
        z[k] = up
    end
    z ./= sum(abs, z)
    y = 1.0
    for k in n:-1:1
        abs(z[k]) > abs(T[k, k]) && (y *= shrink(k, z[k]))
        z[k] = T[k, k] == 0 ? 1.0 : z[k] / T[k, k]
        for i in 1:(k - 1)
            z[i] -= z[k] * T[i, k]
        end
    end
    y /= sum(abs, z)
    size1 / y
end

"""
    proportionsInAdmixture(MarkerMeansPure, datE_Admixture; markerNames=nothing, geneNames=nothing,
        calculateConditionNumber=false, coefToProportion=true)
        -> (PredictedProportions, datCoef, conditionNumber, markersUsed)

Cell type proportions of mixed samples. `MarkerMeansPure` has the mean expression of marker genes (rows) in pure cell types
(columns), `datE_Admixture` samples in rows and genes in columns. `datCoef` (samples x cell types) are the coefficients of
regressing a sample's marker expression on the pure means, and `PredictedProportions` the same with negative ones set to 0
and rows scaled to sum to 1.

`markerNames` (in R the first column of `MarkerMeansPure`) are matched to `geneNames`; without either, rows and columns correspond. Markers
with missing values or names are left out, `markersUsed` lists the rest, and a marker named twice counts once, with its first row. The condition number is
the estimate of R's `kappa`. R alters gene names such as `HLA-A` before matching, so it loses those markers, and fails if a marker is named twice or with
a single cell type.
"""
function proportionsInAdmixture(MarkerMeansPure::AbstractVecOrMat{<:Real}, datE_Admixture::AbstractMatrix{<:Real}; markerNames=nothing,
        geneNames=nothing, calculateConditionNumber::Bool=false, coefToProportion::Bool=true)
    M, E = _colmat(MarkerMeansPure), Matrix{Float64}(datE_Admixture)
    (markerNames === nothing) == (geneNames === nothing) || throw(ArgumentError("give both markerNames and geneNames, or neither."))
    markerNames === nothing && size(M, 1) != size(E, 2) &&
        throw(ArgumentError("without names, rows of MarkerMeansPure must correspond to columns of datE_Admixture."))
    markers, genes = something(markerNames, string.(axes(M, 1))), something(geneNames, string.(axes(E, 2)))
    length(markers) == size(M, 1) && length(genes) == size(E, 2) || throw(ArgumentError("need one name per marker and per gene."))
    named(x) = !_ismiss(x) && string(x) != ""
    all(named, genes) || @warn "Genes without names are left out."
    column = Dict{String,Int}()
    foreach(j -> named(genes[j]) && get!(column, string(genes[j]), j), eachindex(genes))
    complete = [i for i in axes(M, 1) if named(markers[i]) && !any(isnan, view(M, i, :))]
    length(complete) < size(M, 1) && @warn "Markers without names or with missing values are left out."
    row = Dict{String,Int}()
    foreach(i -> get!(row, string(markers[i]), i), complete)
    used = unique(string(markers[i]) for i in complete if haskey(column, string(markers[i])))
    isempty(used) && throw(ArgumentError("None of the marker names correspond to genes of datE_Admixture."))
    length(used) < length(row) && @warn "Only $(length(used)) out of $(length(row)) markers were found in datE_Admixture."
    A, Y = M[[row[m] for m in used], :], permutedims(E[:, [column[m] for m in used]])
    condition = NaN
    if calculateConditionNumber && minimum(size(A)) > 1
        condition = _triangular_condition(Matrix(qr(size(A, 1) < size(A, 2) ? Matrix(A') : A).R))
    end
    ok = [!any(isnan, r) for r in eachrow(Y)]
    any(ok) || throw(ArgumentError("every marker has missing values in some sample."))
    coef = permutedims(_lm_coef(hcat(ones(count(ok)), A[ok, :]), Y[ok, :])[2:end, :])
    share = coef
    if coefToProportion
        share = copy(coef)
        for r in eachrow(share)
            r .= max.(r, 0.0)
            r ./= sum(_nn(r); init=0.0)              # NaN if no coefficient is positive
        end
    end
    (PredictedProportions=share, datCoef=coef, conditionNumber=condition, markersUsed=used)
end
