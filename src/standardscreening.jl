# standardScreeningBinaryTrait (M7).

function _qnorm(p::Real)
    return sqrt(2.0) * erfinv(2.0*p - 1.0)
end

function _auc_cindex(pred::AbstractVector{<:Real}, y::AbstractVector{<:Real})
    # Harrell C-index / AUC for binary or continuous response.
    n = length(pred)
    conc = 0.0; disc = 0.0; ties = 0.0
    for i in 1:n
        for j in (i+1):n
            if isnan(pred[i]) || isnan(pred[j]) || isnan(y[i]) || isnan(y[j]); continue; end
            if y[i] == y[j]; continue; end
            # comparable pair
            if (y[i] < y[j] && pred[i] < pred[j]) || (y[i] > y[j] && pred[i] > pred[j])
                conc += 1.0
            elseif pred[i] == pred[j]
                ties += 1.0
            else
                disc += 1.0
            end
        end
    end
    denom = conc + disc + ties
    return denom == 0 ? NaN : (conc + 0.5*ties) / denom
end

function _ttest_welch(x::AbstractVector{<:Real}, y::AbstractVector{<:Real}, g1, g2)
    # returns (t, df, p)
    a = [x[i] for i in 1:length(x) if isfinite(x[i]) && y[i]==g1]
    b = [x[i] for i in 1:length(x) if isfinite(x[i]) && y[i]==g2]
    na = length(a); nb = length(b)
    if na < 2 || nb < 2
        return (NaN, NaN, NaN)
    end
    ma = mean(a); mb = mean(b)
    va = var(a); vb = var(b)
    se = sqrt(va/na + vb/nb)
    if se == 0
        return (Inf, na+nb-2, 0.0)
    end
    t = (ma - mb) / se
    # Welch df
    num = (va/na + vb/nb)^2
    den = (va/na)^2/(na-1) + (vb/nb)^2/(nb-1)
    df = den == 0 ? (na+nb-2) : num/den
    # p-value two-sided
    p = 2 * _pt_cdf(abs(t), df; lower_tail=false)
    return (t, df, p)
end

function _ttest_equal(x, y, g1, g2)
    a = [x[i] for i in 1:length(x) if isfinite(x[i]) && y[i]==g1]
    b = [x[i] for i in 1:length(x) if isfinite(x[i]) && y[i]==g2]
    na = length(a); nb = length(b)
    if na < 2 || nb < 2
        return (NaN, NaN, NaN)
    end
    ma = mean(a); mb = mean(b)
    # pooled variance
    sa = var(a); sb = var(b)
    sp2 = ((na-1)*sa + (nb-1)*sb) / (na+nb-2)
    se = sqrt(sp2*(1/na + 1/nb))
    if se == 0
        return (Inf, na+nb-2, 0.0)
    end
    t = (ma - mb) / se
    df = na + nb - 2
    p = 2 * _pt_cdf(abs(t), df; lower_tail=false)
    return (t, df, p)
end

function standardScreeningBinaryTrait(datExpr::AbstractMatrix{<:Real}, y;
    corFnc=cor, corOptions=Dict("use"=>"pairwise.complete.obs"),
    kruskalTest::Bool=false, qValues::Bool=false, var_equal::Bool=false,
    na_action::AbstractString="na.exclude", getAreaUnderROC::Bool=true)
    X = Matrix{Float64}(datExpr)
    nr, nc = size(X)
    yv = Float64.(y)
    # factor levels
    levs = sort(unique(yv[isfinite.(yv)]))
    length(levs) == 1 && throw(ArgumentError("y is constant."))
    length(levs) > 2 && throw(ArgumentError("y must be binary."))
    length(yv) != nr && throw(ArgumentError("length of y must equal nrow(datExpr)."))
    g1, g2 = levs[1], levs[2]

    corPearson = Vector{Float64}(undef, nc)
    # cor between each column and y
    for j in 1:nc
        corPearson[j] = try
            c = cor(X[:, j:j], reshape(yv, :, 1); use=get(corOptions, "use", "pairwise.complete.obs"))[1,1]
            c
        catch
            NaN
        end
    end

    tStudent = fill(NaN, nc)
    pvalueStudent = fill(NaN, nc)
    nPresent = zeros(Int, nc)
    nPresent1 = zeros(Int, nc)
    nPresent2 = zeros(Int, nc)
    AreaUnderROC = fill(NaN, nc)
    # kruskal
    pvalueKruskal = fill(NaN, nc)
    statKruskal = fill(NaN, nc)
    signKruskal = fill(NaN, nc)

    for j in 1:nc
        col = X[:, j]
        nPresent1[j] = count(i -> isfinite(col[i]) && isfinite(yv[i]) && yv[i]==g1, 1:nr)
        nPresent2[j] = count(i -> isfinite(col[i]) && isfinite(yv[i]) && yv[i]==g2, 1:nr)
        nPresent[j] = nPresent1[j] + nPresent2[j]
        if nPresent1[j] >= 2 && nPresent2[j] >= 2
            if var_equal
                t, df, p = _ttest_equal(col, yv, g1, g2)
            else
                t, df, p = _ttest_welch(col, yv, g1, g2)
            end
            tStudent[j] = -t  # sign convention
            pvalueStudent[j] = p
        end
        if getAreaUnderROC
            AreaUnderROC[j] = _auc_cindex(col, yv)
        end
        if kruskalTest
            if nPresent[j] >= 5
                # kruskal-wallis
                groups = [col[i] for i in 1:nr if isfinite(col[i]) && isfinite(yv[i])]
                grpids = [yv[i] for i in 1:nr if isfinite(col[i]) && isfinite(yv[i])]
                # ranks
                r = _rankdata(groups)
                means = Dict{Float64,Float64}()
                for g in levs
                    idxg = [k for k in 1:length(groups) if grpids[k]==g]
                    means[g] = isempty(idxg) ? NaN : mean(r[idxg])
                end
                # H statistic
                N = length(groups)
                k = length(levs)
                # sum of squares of rank sums
                H = 0.0
                for g in levs
                    idxg = [k for k in 1:length(groups) if grpids[k]==g]
                    Rg = sum(r[idxg])
                    ng = length(idxg)
                    H += Rg*Rg/ng
                end
                H = (12.0/(N*(N+1))) * H - 3*(N+1)
                # p-value from chi-square df=k-1
                p = 1 - gamma_inc((k-1)/2.0, H/2.0)[1]  # P(X<=H)? gamma_inc lower = P(X<=x) for chi-square? chi-square CDF = gamma_inc(df/2, x/2)[1]
                # Actually gamma_inc(a,x)[1] = P(a,x) = CDF. So p = 1 - CDF = survival. But chi-square survival = Q. Use [2].
                p = gamma_inc((k-1)/2.0, H/2.0)[2]
                pvalueKruskal[j] = p
                statKruskal[j] = H
                signKruskal[j] = 2.0 * ((means[g1] < means[g2]) - 0.5)
            end
        end
    end

    meanLevel1 = [mean([X[i,j] for i in 1:nr if isfinite(X[i,j]) && yv[i]==g1]) for j in 1:nc]
    meanLevel2 = [mean([X[i,j] for i in 1:nr if isfinite(X[i,j]) && yv[i]==g2]) for j in 1:nc]
    # handle empty
    for j in 1:nc
        v1 = [X[i,j] for i in 1:nr if isfinite(X[i,j]) && yv[i]==g1]
        v2 = [X[i,j] for i in 1:nr if isfinite(X[i,j]) && yv[i]==g2]
        meanLevel1[j] = isempty(v1) ? NaN : mean(v1)
        meanLevel2[j] = isempty(v2) ? NaN : mean(v2)
    end

    function stderr1(vals)
        n = length(vals)
        n < 2 && return NaN
        return sqrt(var(vals)/n)
    end
    SE1 = [stderr1([X[i,j] for i in 1:nr if isfinite(X[i,j]) && yv[i]==g1]) for j in 1:nc]
    SE2 = [stderr1([X[i,j] for i in 1:nr if isfinite(X[i,j]) && yv[i]==g2]) for j in 1:nc]

    FoldChange = [begin
        m1 = meanLevel1[j]; m2 = meanLevel2[j]
        if isnan(m1) || isnan(m2) || m2 == 0
            NaN
        elseif m1/m2 > 1
            m1/m2
        else
            -m2/m1
        end
    end for j in 1:nc]

    ZStudent = [_qnorm(pvalueStudent[j]/2) * sign(tStudent[j]) for j in 1:nc]
    # sign(tStudent) already? tStudent stored as -t. sign of tStudent. R: Z = qnorm(p/2, lower.tail=FALSE)*sign(t.Student). t.Student is -tstat. sign matches.

    qStudent = fill(NaN, nc)
    if qValues
        rest = [!isnan(pvalueStudent[j]) for j in 1:nc]
        validp = [pvalueStudent[j] for j in 1:nc if rest[j]]
        if !isempty(validp)
            qr = qvalue(validp; pi0_method="bootstrap")
            qi = 1
            for j in 1:nc
                if rest[j]
                    qStudent[j] = qr.qvalues[qi]; qi += 1
                end
            end
        end
    end

    # names
    ids = [string("X", j) for j in 1:nc]

    result = (ID=ids, corPearson=corPearson, tStudent=tStudent,
        pvalueStudent=pvalueStudent, FoldChange=FoldChange,
        meanFirstGroup=meanLevel1, meanSecondGroup=meanLevel2,
        SE_FirstGroup=SE1, SE_SecondGroup=SE2, AreaUnderROC=AreaUnderROC,
        nPresentSamples=Float64.(nPresent))
    if kruskalTest
        result = merge(result, (statKruskal=statKruskal, pvalueKruskal=pvalueKruskal, signKruskal=signKruskal))
    end
    if qValues
        result = merge(result, (qStudent=qStudent,))
    end
    return result
end

function _rankdata(x::AbstractVector{<:Real})
    n = length(x)
    ord = sortperm(collect(x))
    ranks = zeros(Float64, n)
    i = 1
    while i <= n
        j = i
        while j < n && x[ord[j+1]] == x[ord[i]]
            j += 1
        end
        avg = (i + j) / 2.0
        for k in i:j
            ranks[ord[k]] = avg
        end
        i = j + 1
    end
    return ranks
end