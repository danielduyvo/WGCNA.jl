# standardScreeningBinaryTrait (R/standardScreeningBinaryTrait.R).

# t.test(x ~ group): returns (t, p) for a minus b, or NaN where R's t.test errors.
function _t_test(a::Vector{Float64}, b::Vector{Float64}, var_equal::Bool)
    na, nb = length(a), length(b)
    va, vb = var(a), var(b)
    if var_equal
        df = na + nb - 2.0
        se = sqrt(((na - 1) * va + (nb - 1) * vb) / df * (1 / na + 1 / nb))
    else
        ea, eb = va / na, vb / nb
        se = sqrt(ea + eb)
        df = se^4 / (ea^2 / (na - 1) + eb^2 / (nb - 1))
    end
    se < 10 * eps() * max(abs(mean(a)), abs(mean(b))) && return (NaN, NaN)
    t = (mean(a) - mean(b)) / se
    (t, 2 * _pt_cdf(abs(t), df; lower_tail=false))
end

# kruskal.test for two groups: (statistic, p).
function _kruskal2(a::Vector{Float64}, b::Vector{Float64})
    (isempty(a) || isempty(b)) && return (NaN, NaN)
    x = vcat(a, b)
    n = length(x)
    r = _rank_average(x)
    ra, rb = sum(r[1:length(a)]), sum(r[(length(a) + 1):n])
    ties = sum(c -> Float64(c)^3 - c, values(_counts(x)))
    h = (12 * (ra^2 / length(a) + rb^2 / length(b)) / (n * (n + 1)) - 3 * (n + 1)) /
        (1 - ties / (Float64(n)^3 - n))
    (h, isnan(h) ? NaN : gamma_inc(0.5, max(h, 0.0) / 2)[2])
end

function _counts(x)
    d = Dict{Float64,Int}()
    for v in x .+ 0.0        # Dict keys would tell -0.0 from 0.0
        d[v] = get(d, v, 0) + 1
    end
    d
end

# Hmisc::rcorr.cens(x, y, outx=TRUE)[1] for two groups with y smaller in `a`:
# concordance over pairs from different groups, dropping pairs tied in x.
function _cindex2(a::Vector{Float64}, b::Vector{Float64})
    s = sort(b .+ 0.0)              # + 0.0 turns -0.0 into 0.0, which sorts separately
    conc = disc = 0
    for v in a .+ 0.0
        disc += searchsortedfirst(s, v) - 1
        conc += length(s) - searchsortedlast(s, v)
    end
    conc / (conc + disc)
end

"""
    standardScreeningBinaryTrait(datExpr, y; corFnc=cor, corOptions=(;), kruskalTest=false,
                                 qValues=false, var_equal=false, getAreaUnderROC=true,
                                 geneNames=nothing)

Per-column statistics relating `datExpr` to a two-level trait `y`, as a NamedTuple of
columns. R builds the level names into three column names (`t.Student.0.vs.1`); here
they are `tStudent`, `pvalueStudent` and `FoldChange`, with the levels in `levels`.
Optional columns are present only when requested, and q-value columns only if
[`qvalue`](@ref) succeeds, as in R.
"""
function standardScreeningBinaryTrait(datExpr::AbstractMatrix{<:Real}, y::AbstractVector;
                                      corFnc=cor, corOptions=NamedTuple(), kruskalTest::Bool=false,
                                      qValues::Bool=false, var_equal::Bool=false,
                                      getAreaUnderROC::Bool=true, geneNames=nothing)
    X = Matrix{Float64}(datExpr)
    nr, nc = size(X)
    levs = sort(unique(v for v in y if !isnan_or_missing(v)))
    length(levs) > 2 && throw(ArgumentError("The sample trait y contains more than 2 levels."))
    length(levs) < 2 && throw(ArgumentError("The sample trait y is constant."))
    length(y) == nr || throw(ArgumentError("the length of y does not equal the number of rows of datExpr."))
    ynum = Float64[isnan_or_missing(v) ? NaN : v == levs[1] ? 1.0 : 2.0 for v in y]
    corPearson = vec(_assoc_function(corFnc, corOptions)(X, _colmat(ynum)))

    group(j, g) = [X[i, j] for i in 1:nr if ynum[i] == g && !isnan(X[i, j])]
    A = [group(j, 1) for j in 1:nc]
    B = [group(j, 2) for j in 1:nc]
    n1, n2 = length.(A), length.(B)

    tt = [n1[j] < 2 || n2[j] < 2 ? (NaN, NaN) : _t_test(A[j], B[j], var_equal) for j in 1:nc]
    tStudent = -first.(tt)      # sign made consistent with the correlation
    pvalueStudent = last.(tt)
    m1, m2 = _mean_narm.(A), _mean_narm.(B)
    out = (ID=geneNames === nothing ? collect(1:nc) : collect(geneNames), levels=(levs[1], levs[2]),
           corPearson=corPearson, tStudent=tStudent, pvalueStudent=pvalueStudent,
           FoldChange=[isnan(a / b) ? NaN : a / b > 1 ? a / b : -b / a for (a, b) in zip(m1, m2)],
           meanFirstGroup=m1, meanSecondGroup=m2,
           SE_FirstGroup=sqrt.(_var_narm.(A) ./ n1), SE_SecondGroup=sqrt.(_var_narm.(B) ./ n2))
    getAreaUnderROC && (out = merge(out, (AreaUnderROC=_cindex2.(A, B),)))
    pk = Float64[]
    if kruskalTest
        kt = [n1[j] + n2[j] < 5 ? (NaN, NaN) : _kruskal2(A[j], B[j]) for j in 1:nc]
        stat, pk = first.(kt), last.(kt)
        sgn = map(1:nc) do j
            isnan(stat[j]) && return NaN
            # As in R, missing values rank highest and count towards the group means.
            r = _rank_average(X[:, j])
            mean(r[ynum .== 1]) < mean(r[ynum .== 2]) ? 1.0 : -1.0
        end
        out = merge(out, (statKruskal=stat, statKruskalSigned=sgn .* stat, pvalueKruskal=pk))
    end
    if qValues
        qs = _qvalue_narm(pvalueStudent)
        qs === nothing || (out = merge(out, (qStudent=qs,)))
        if kruskalTest
            qk = _qvalue_narm(pk)
            qk === nothing || (out = merge(out, (qKruskal=qk,)))
        end
    end
    merge(out, (nPresentSamples=n1 .+ n2,))
end

function _qvalue_narm(p)
    ok = .!isnan.(p)
    q = fill(NaN, length(p))
    try
        q[ok] = qvalue(p[ok]).qvalues
    catch err
        err isa ArgumentError || rethrow()
        @warn "qvalue returned an error; the q-value column is omitted." exception = err
        return nothing
    end
    q
end
