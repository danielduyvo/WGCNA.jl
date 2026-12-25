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
    logdk = [x < 0 ? NaN : log10(x) for x in dk]
    if removeFirst
        pdk = pdk[2:end]
        logdk = logdk[2:end]
    end
    logpdk = log10.(pdk .+ 1e-9)
    keep = .!isnan.(logdk)               # as lm() does
    logdk, logpdk = logdk[keep], logpdk[keep]
    # No line can be fitted when the connectivities are all the same up to rounding.
    hi - lo <= 1e-12 * abs(hi) && return (Rsquared_SFT=NaN, slope_SFT=NaN, truncatedExponentialAdjRsquared=NaN)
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
    # Adding dk = 10^logdk: the part of it that a line in logdk leaves over is a second, orthogonal predictor.
    # Like lm(), drop it when it is negligible.
    residual(x, y) = (y0 = y .- mean(y); x0 = x .- mean(x); b = sum(abs2, x0); b == 0 ? y0 : y0 .- (sum(x0 .* y0) / b) .* x0)
    dk1 = 10.0 .^ logdk
    z = residual(logdk, residual(logdk, dk1))
    nn = length(logpdk)
    sst = sum(abs2, logpdk .- mean(logpdk))
    r2_2, p = r2_1, 2
    if norm(z) >= 1e-7 * norm(dk1)
        r2_2 += sst == 0 ? 0.0 : sum(z .* logpdk)^2 / (sum(abs2, z) * sst)
        p = 3
    end
    adjr2 = nn > p ? 1 - (1 - r2_2) * (nn - 1) / (nn - p) : NaN
    (Rsquared_SFT=r2_1, slope_SFT=slope, truncatedExponentialAdjRsquared=adjr2)
end
