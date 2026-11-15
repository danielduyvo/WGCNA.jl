function scaleFreeFitIndex(k; nBreaks=10, removeFirst=false)
    k = collect(float.(k))
    n = length(k)
    lo = minimum(k); hi = maximum(k)
    dx = hi - lo
    nb = nBreaks + 1
    if dx == 0
        dx = (lo != 0) ? abs(lo) : 1.0
        breaks_cut = collect(range(lo - dx/1000, hi + dx/1000, length=nb))
    else
        breaks_cut = collect(range(lo, hi, length=nb))
        breaks_cut[1] = lo - dx/1000
        breaks_cut[end] = hi + dx/1000
    end
    # .bincode: right=TRUE, include.lowest=FALSE
    nint = nBreaks
    sums = zeros(Float64, nint)
    counts = zeros(Int, nint)
    for v in k
        idx = 0
        for i in 1:nint
            if v > breaks_cut[i] && v <= breaks_cut[i+1]
                idx = i; break
            end
        end
        if idx >= 1 && idx <= nint
            sums[idx] += v
            counts[idx] += 1
        end
    end
    dk = [counts[i] > 0 ? sums[i]/counts[i] : NaN for i in 1:nint]
    pdk = [counts[i]/n for i in 1:nint]
    # hist mids
    breaks_hist = collect(range(lo, hi, length=nb))
    mids = [(breaks_hist[i]+breaks_hist[i+1])/2 for i in 1:nint]
    dk2 = mids
    for i in 1:nint
        if isnan(dk[i])
            dk[i] = dk2[i]
        end
        if dk[i] == 0
            dk[i] = dk2[i]
        end
    end
    for i in 1:nint
        if isnan(pdk[i])
            pdk[i] = 0.0
        end
    end
    logdk = log10.(dk)
    if removeFirst
        pdk = pdk[2:end]
        logdk = logdk[2:end]
    end
    logpdk = log10.(pdk .+ 1e-9)
    function ols1(x, y)
        nn = length(x)
        mx = sum(x)/nn; my = sum(y)/nn
        sxx = sum((x.-mx).^2)
        sxy = sum((x.-mx).*(y.-my))
        beta = sxx == 0 ? 0.0 : sxy/sxx
        pred = (my - beta*mx) .+ beta.*x
        ssr = sum((pred .- my).^2)
        sst = sum((y .- my).^2)
        r2 = sst == 0 ? 0.0 : ssr/sst
        (r2, beta)
    end
    r2_1, slope = ols1(logdk, logpdk)
    # lm2
    X2 = hcat(ones(length(logdk)), logdk, 10.0.^logdk)
    A = transpose(X2)*X2
    bvec = transpose(X2)*logpdk
    adjr2 = NaN
    try
        if all(isfinite.(A)) && all(isfinite.(bvec))
            beta2 = A \ bvec
            pred2 = X2*beta2
            my = sum(logpdk)/length(logpdk)
            ssr2 = sum((pred2 .- my).^2)
            sst2 = sum((logpdk .- my).^2)
            r2_2 = sst2 == 0 ? 0.0 : ssr2/sst2
            p = 3
            nn = length(logpdk)
            adjr2 = 1.0 - (1.0 - r2_2) * (nn - 1) / (nn - p)
        end
    catch
        adjr2 = NaN
    end
    (Rsquared_SFT=r2_1, slope_SFT=slope, truncatedExponentialAdjRsquared=adjr2)
end
