function pickHardThreshold(data::AbstractMatrix{Float64};
                          dataIsExpr::Bool=true,
                          RsquaredCut::Real=0.85,
                          cutVector=nothing,
                          moreNetworkConcepts::Bool=false,
                          removeFirst::Bool=false,
                          nBreaks::Int=10,
                          corFnc::AbstractString="cor",
                          corOptions::AbstractString="use = 'p'")
    if cutVector === nothing
        cutVector = collect(0.1:0.05:0.9)
    end
    cutVector = collect(float.(cutVector))
    nGenes = size(data, 2)
    colname = ["Cut","p-value","SFT.R.sq","slope","truncated R^2","mean(k)","median(k)","max(k)"]
    if moreNetworkConcepts
        append!(colname, ["Density","Centralization","Heterogeneity"])
    end
    ncuts = length(cutVector)
    datout = Matrix{Float64}(undef, ncuts, length(colname))
    fill!(datout, NaN)
    # column 1 = cut
    for i in 1:ncuts
        datout[i,1] = cutVector[i]
    end
    if dataIsExpr
        nSamples = size(data,1)
        for i in 1:ncuts
            c1 = cutVector[i]
            # 2*(1 - pt(sqrt(n-1)*c/sqrt(1-c^2), n-1))
            tval = sqrt(nSamples-1)*c1/sqrt(1-c1^2)
            # pt(t, df) CDF; use incomplete beta. Approximate via Statistics? Julia doesn't have pt built-in. Use a simple approximation? 
            # We'll compute p-value via R-like: 2*(1-pt(...)). Need pt. Implement via regularized incomplete beta.
            datout[i,2] = 2*(1 - _pt(tval, nSamples-1))
        end
    else
        # checkSimilarity
        checkSimilarity(data)
        if any(diag(data) .!= 1)
            for i in 1:size(data,1); data[i,i]=1.0; end
        end
        datout[:,2] .= NaN
    end
    # fun1: for each gene (column), count cuts exceeded
    datk = Matrix{Int}(undef, nGenes, ncuts)
    for gi in 1:nGenes
        if dataIsExpr
            # cor of gene gi with all? R: apply(data, 2, fun1) where fun1 computes cor of column gi with data? 
            # Actually R: datk = t(apply(data, 2, fun1, dataIsExpr)) where fun1(x) computes cor(x, data) then counts > cut.
            # This is O(nGenes^2 * ncuts). For small test ok.
            # corx = abs(cor of column gi with each column of data)
            # We'll compute using _basic2varCor
            for gj in 1:nGenes
                v, isna = _basic2varCor(view(data,:,gi), view(data,:,gj))
                corx = dataIsExpr ? abs(v) : abs(data[gj,gi])  # dataIsExpr false: data is similarity
                # not exactly; for dataIsExpr, corx is per-column-pair. We accumulate counts per gene gi across all gj? 
                # R's apply(data,2,fun1): for each column j of data, compute cor of that column with `data` (all columns) -> vector length nGenes, then count cuts.
                # So datk[j, cut] = number of columns i where |cor(col_j, col_i)| > cut. 
            end
        end
    end
    # This approach is getting complicated and O(p^2). Let me instead follow R exactly but simpler: compute full correlation matrix.
    # Recompute datk properly:
    if dataIsExpr
        C = cor(data)  # nGenes x nGenes (uses our cor matrix function)
    else
        C = Matrix{Float64}(data)
    end
    # transform by type? pickHardThreshold uses abs(corx) already in fun1 for dataIsExpr; for similarity, corx = x (the similarity value).
    # For each column j (gene), for each cut, count how many i have |C[i,j]| > cut (dataIsExpr) or C[i,j] > cut (similarity).
    # But fun1 uses corx = abs(eval(corExpr)) for dataIsExpr, else corx = x. Then out1[jcut] = sum(corx > cutVector[jcut]).
    # So for dataIsExpr: corx = abs(C[:,j]); for similarity: corx = C[:,j] (similarity, possibly signed). Then count > cut.
    for j in 1:nGenes
        corx = dataIsExpr ? abs.(C[:,j]) : C[:,j]
        for ci in 1:ncuts
            datk[j, ci] = sum(corx .> cutVector[ci])
        end
    end
    for ci in 1:ncuts
        khelp = datk[:, ci] .- 1
        sfi = scaleFreeFitIndex(khelp; nBreaks=nBreaks, removeFirst=removeFirst)
        datout[ci, 3] = sfi.Rsquared_SFT
        datout[ci, 4] = sfi.slope_SFT
        datout[ci, 5] = sfi.truncatedExponentialAdjRsquared
        datout[ci, 6] = mean(khelp)
        datout[ci, 7] = median(khelp)
        datout[ci, 8] = maximum(khelp)
        if moreNetworkConcepts
            Density = sum(khelp)/(nGenes*(nGenes-1))
            datout[ci,9] = Density
            Centralization = nGenes*(maximum(khelp)-mean(khelp))/((nGenes-1)*(nGenes-2))
            datout[ci,10] = Centralization
            Heterogeneity = sqrt(nGenes*sum(khelp.^2)/sum(khelp)^2 - 1)
            datout[ci,11] = Heterogeneity
        end
    end
    # print
    # cutEstimate
    ind1 = datout[:,3] .> RsquaredCut
    indcut = nothing
    if any(ind1)
        indcut = findfirst(ind1)
    end
    cutEstimate = indcut === nothing ? NaN : cutVector[indcut]
    (cutEstimate=cutEstimate, fitIndices=datout)
end

# need _pt (Student t CDF). Implement via incomplete beta.
function _pt(t, df)
    # CDF of Student's t: P(T <= t) with df degrees.
    # Use regularized incomplete beta: for t>=0: 1 - 0.5*I_{df/(df+t^2)}(df/2, 1/2)
    # for t<0: 0.5*I_{df/(df+t^2)}(df/2, 1/2)
    x = df/(df + t*t)
    ib = _betainc(df/2, 0.5, x)  # regularized incomplete beta I_x(a,b)
    if t >= 0
        1 - 0.5*ib
    else
        0.5*ib
    end
end

# Regularized incomplete beta via continued fraction (Numerical Recipes betacf).
function _betacf(a, b, x)
    MAXIT = 500
    EPS = 3e-12
    FPMIN = 1e-30
    qab = a + b
    qap = a + 1
    qam = a - 1
    c = 1.0
    d = 1 - qab*x/qap
    if abs(d) < FPMIN; d = FPMIN; end
    d = 1/d
    h = d
    for m in 1:MAXIT
        m2 = 2*m
        aa = m*(b-m)*x/((qam+m2)*(a+m2))
        d = 1 + aa*d
        if abs(d) < FPMIN; d = FPMIN; end
        c = 1 + aa/c
        if abs(c) < FPMIN; c = FPMIN; end
        d = 1/d
        h *= d*c
        aa = -(a+m)*(qab+m)*x/((a+m2)*(qap+m2))
        d = 1 + aa*d
        if abs(d) < FPMIN; d = FPMIN; end
        c = 1 + aa/c
        if abs(c) < FPMIN; c = FPMIN; end
        d = 1/d
        del = d*c
        h *= del
        if abs(del-1) < EPS; break; end
    end
    h
end

function _betainc(a, b, x)
    # I_x(a,b) = x^a (1-x)^b / (a B(a,b)) * betacf? 
    # Use: if x==0 -> 0; if x==1 -> 1
    if x <= 0; return 0.0; end
    if x >= 1; return 1.0; end
    # ln beta
    lbeta = _lgamma(a)+_lgamma(b)-_lgamma(a+b)
    bt = exp(_lgamma(a+b)-_lgamma(a)-_lgamma(b) + a*log(x) + b*log(1-x))
    if x < (a+1)/(a+b+2)
        bt * _betacf(a, b, x) / a
    else
        1 - (bt * _betacf(b, a, 1-x) / b)
    end
end

function _lgamma(z)
    if z < 0.5
        return log(pi / sin(pi*z)) - _lgamma(1 - z)
    end
    z -= 1
    g = 7
    coef = [0.99999999999980993, 676.5203681218851, -1259.1392167224028, 771.32342877765313, -176.61502916214059, 12.507343278686905, -0.13857109526572012, 9.9843695780195716e-6]
    x = coef[1]
    for i in 2:(g+1)
        x += coef[i] / (z + i - 1)
    end
    t = z + g + 0.5
    0.5*log(2*pi) + (z+0.5)*log(t) - t + log(x)
end
