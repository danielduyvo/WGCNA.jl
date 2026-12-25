# Cox proportional hazards regression as in R's `survival::coxph` (Efron's treatment of ties,
# right-censored data, no strata or weights), and the two functions that rest on it.

# Surv(time, event): status 0/1, NaN where unknown. Codes 1/2 mean censored/event, as in R.
function _surv(time, event)
    length(time) == length(event) || throw(ArgumentError("'time' and 'event' must have the same length."))
    t = Float64[_ismiss(v) ? NaN : Float64(v) for v in time]
    s = Float64[_ismiss(v) ? NaN : Float64(v) for v in event]
    nonmissingtype(eltype(event)) <: Bool || maximum(_nn(s); init=0.0) != 2 || (s .-= 1)
    odd = [!isnan(v) && v != 0 && v != 1 for v in s]
    any(odd) && (@warn "Event values other than 0/1 or 1/2 are treated as missing."; s[odd] .= NaN)
    t, s
end

# Times that differ only by rounding count as tied (survival's aeqSurv).
function _merge_close_times(t::Vector{Float64})
    y = sort(unique(t))
    length(y) < 2 && return t
    tol, scale = sqrt(eps()), sum(abs, y) / length(y)
    cuts = y[vcat(true, [d > tol && d / scale > tol for d in diff(y)])]
    cuts[searchsortedlast.(Ref(cuts), t)]
end

# Subjects from the longest time to the shortest, in groups of equal time.
struct _RiskSets
    order::Vector{Int}
    groups::Vector{UnitRange{Int}}
    status::Vector{Float64}         # in that order
end
function _RiskSets(t::Vector{Float64}, s::Vector{Float64}, rows)
    ord = sort(rows; by=i -> -t[i], alg=MergeSort)
    groups, i = UnitRange{Int}[], 1
    while i <= length(ord)
        j = i
        while j < length(ord) && t[ord[j + 1]] == t[ord[i]]
            j += 1
        end
        push!(groups, i:j)
        i = j + 1
    end
    _RiskSets(ord, groups, s[ord])
end

# Log partial likelihood at `b`; its gradient and information go to `u` and `V`.
function _cox_likelihood!(u, V, X, R::_RiskSets, b)
    p = length(b)
    u .= 0; V .= 0
    a, a2, C, C2 = zeros(p), zeros(p), zeros(p, p), zeros(p, p)
    total = lik = 0.0
    @inbounds for g in R.groups
        a2 .= 0; C2 .= 0
        dying, deaths = 0.0, 0
        for i in g
            eta = 0.0
            for j in 1:p
                eta += X[i, j] * b[j]
            end
            risk = exp(eta)
            total += risk
            dead = R.status[i] == 1
            if dead
                deaths += 1
                dying += risk
                lik += eta
            end
            for j in 1:p
                rx = risk * X[i, j]
                a[j] += rx
                dead && (u[j] += X[i, j]; a2[j] += rx)
                for k in 1:j
                    C[j, k] += rx * X[i, k]
                    dead && (C2[j, k] += rx * X[i, k])
                end
            end
        end
        for d in 0:(deaths - 1)
            f = d / deaths
            den = total - f * dying
            lik -= log(den)
            for j in 1:p
                m = (a[j] - f * a2[j]) / den
                u[j] -= m
                for k in 1:j
                    V[j, k] += (C[j, k] - f * C2[j, k]) / den - m * (a[k] - f * a2[k]) / den
                end
            end
        end
    end
    lik
end

# LDL' factor in the lower triangle. Variables that depend on earlier ones get pivot 0, and 0
# in solutions, which is how coxph finds redundant covariates.
function _ldl!(V, toler)
    p = size(V, 1)
    big = maximum(V[i, i] for i in 1:p)
    lim = big > 0 ? big * toler : toler
    for i in 1:p
        piv = V[i, i]
        if !isfinite(piv) || piv < lim
            V[i, i] = 0
            V[(i + 1):p, i] .= 0
            continue
        end
        for j in (i + 1):p
            f = V[j, i] / piv
            V[j, i] = f
            V[j, j] -= f * f * piv
            for k in (j + 1):p
                V[k, j] -= f * V[k, i]
            end
        end
    end
    V
end
function _ldl_solve(L, u)
    p, y = length(u), copy(u)
    for i in 1:p, j in 1:(i - 1)
        y[i] -= y[j] * L[i, j]
    end
    for i in p:-1:1
        y[i] = L[i, i] == 0 ? 0.0 : y[i] / L[i, i]
        L[i, i] == 0 && continue
        for j in (i + 1):p
            y[i] -= y[j] * L[j, i]
        end
    end
    y
end

# Fit by Newton's method with survival's stopping rule, so that a coefficient drifting to
# infinity stops where it does in R. `x` holds the subjects of `R` in its order.
function _coxfit(x::Matrix{Float64}, R::_RiskSets; tol=1e-9, toler=eps()^0.75, maxiter=20)
    n, p = size(x)
    X, scale = copy(x), ones(p)
    for j in 1:p
        c = view(X, :, j)
        all(v -> v == 0 || abs(v) == 1, c) && continue
        c .-= sum(c) / n
        s = sum(abs, c)
        s > 0 && (scale[j] = n / s; c .*= scale[j])
    end
    u, V = zeros(p), zeros(p, p)
    b = zeros(p)
    old = _cox_likelihood!(u, V, X, R, b)
    _ldl!(V, toler)
    step = _ldl_solve(V, u)
    score = dot(u, step)
    new, halving, lik = b .+ step, 0, old
    for iter in 1:maxiter
        lik = _cox_likelihood!(u, V, X, R, new)
        _ldl!(V, toler)
        abs(1 - old / lik) <= tol && halving == 0 && break
        iter == maxiter && break
        if !(lik >= old)
            halving += 1
            new = (new .+ halving .* b) ./ (halving + 1)
        else
            halving, old = 0, lik
            b = new
            new = b .+ _ldl_solve(V, u)
        end
    end
    var_ = [V[j, j] == 0 ? NaN : _ldl_solve(V, Float64.(1:p .== j))[j] * scale[j]^2 for j in 1:p]
    (coef=[isnan(var_[j]) ? NaN : new[j] * scale[j] for j in 1:p], se=sqrt.(var_), score=score, risk=exp.(X * new))
end

# Martingale residuals, in the order of `R`, for relative risks `risk`.
function _martingale(R::_RiskSets, risk)
    res, total = copy(R.status), 0.0
    full, own = zeros(length(R.groups)), zeros(length(R.groups))
    for (k, g) in enumerate(R.groups)
        total += sum(risk[i] for i in g)
        dead = [i for i in g if R.status[i] == 1]
        dying = sum(risk[i] for i in dead; init=0.0)
        for d in 0:(length(dead) - 1)
            f = d / length(dead)
            full[k] += 1 / (total - f * dying)
            own[k] += (1 - f) / (total - f * dying)      # Efron: the dying share the hazard
        end
    end
    hazard = 0.0
    for k in reverse(eachindex(R.groups))
        for i in R.groups[k]
            res[i] -= risk[i] * (hazard + (R.status[i] == 1 ? own[k] : full[k]))
        end
        hazard += full[k]
    end
    res
end
_deviance_residual(m, s) = sign(m) * sqrt(max(-2 * (m + (s == 0 ? 0.0 : log(s - m))), 0.0))

# Residuals of a Cox model for every subject; NaN for those with missing data.
function _cox_residuals(t, s, X)
    rows = [i for i in eachindex(t) if !isnan(t[i]) && !isnan(s[i]) && !any(isnan, view(X, i, :))]
    mart, dev = fill(NaN, length(t)), fill(NaN, length(t))
    isempty(rows) && return mart, dev
    tt = copy(t)
    tt[rows] = _merge_close_times(t[rows])
    R = _RiskSets(tt, s, rows)
    risk = size(X, 2) == 0 || sum(R.status) == 0 ? ones(length(rows)) : _coxfit(X[R.order, :], R).risk
    mart[R.order] = _martingale(R, risk)
    dev[rows] = _deviance_residual.(mart[rows], s[rows])
    mart, dev
end

# Design columns of a covariate table: text is coded against its first level, as in R.
function _design(data)
    cols = Vector{Float64}[]
    for c in _table_columns(data, nothing)[2]
        if _is_text(c)
            for l in _levels(c)[2:end]
                push!(cols, Float64[_ismiss(v) ? NaN : _r_string(v) == l for v in c])
            end
        else
            push!(cols, Float64[_ismiss(v) ? NaN : Float64(v) for v in c])
        end
    end
    reduce(hcat, cols; init=zeros(length(first(cols)), 0))
end

"""
    coxRegressionResiduals(time, event, datCovariates=nothing) -> (martingale, deviance)

Residuals of a Cox regression of right-censored survival times on the covariates, or on nothing.
`event` is `Bool`, 0/1, or 1/2 for censored/event. `datCovariates` is a vector, a matrix, or a
`NamedTuple` of columns, where text becomes indicator variables. Subjects with missing data get
`NaN`.
"""
function coxRegressionResiduals(time::AbstractVector, event::AbstractVector, datCovariates=nothing)
    t, s = _surv(time, event)
    X = datCovariates === nothing ? zeros(length(t), 0) :
        _design(datCovariates isa AbstractVector ? (x=datCovariates,) : datCovariates)
    size(X, 1) == length(t) || throw(ArgumentError("the number of rows of 'datCovariates' must equal the number of observations."))
    m, d = _cox_residuals(t, s, X)
    (martingale=m, deviance=d)
end

# Hmisc::rcorr.cens(x, Surv(t, s), outx=TRUE)[1]: how often the larger x goes with the longer
# time, over pairs whose order in time is known and whose x differ. O(n log n).
function _censored_cindex(x, t, s)
    rows = [i for i in eachindex(x) if !isnan(x[i]) && !isnan(t[i]) && !isnan(s[i])]
    length(rows) < 2 && return NaN
    v = x[rows] .+ 0.0
    lev = sort(unique(v))
    rank_ = searchsortedfirst.(Ref(lev), v)
    ord = sortperm(rows; by=i -> (-t[i], s[i]))          # at equal times the censored live longer
    tree, seen = zeros(Int, length(lev)), 0
    upto(k) = (c = 0; while k > 0; c += tree[k]; k &= k - 1; end; c)
    conc = pairs_ = 0
    i = 1
    while i <= length(ord)
        j = i
        while j < length(ord) && t[rows[ord[j + 1]]] == t[rows[ord[i]]] && s[rows[ord[j + 1]]] == s[rows[ord[i]]]
            j += 1
        end
        if s[rows[ord[i]]] == 1
            for k in i:j
                r = rank_[ord[k]]
                below, notabove = upto(r - 1), upto(r)
                conc += seen - notabove
                pairs_ += seen - notabove + below
            end
        end
        for k in i:j
            r = rank_[ord[k]]
            while r <= length(tree)
                tree[r] += 1
                r += r & -r
            end
        end
        seen += j - i + 1
        i = j + 1
    end
    conc / pairs_
end

"""
    standardScreeningCensoredTime(time, event, datExpr; percentiles=0.1:0.2:0.9,
        dichotomizationResults=false, qValues=true, fastCalculation=true, geneNames=nothing)

Association of each column of `datExpr` with a right-censored time, as a `NamedTuple` of columns.

The fast calculation correlates columns with the deviance residuals of a Cox model without
covariates: `ID`, `pvalueDeviance`, `qvalueDeviance`, `corDeviance`. Otherwise a Cox model is
fitted to every column, adding `pvalueWald`, `pvalueLogrank`, `HazardRatio`, its 95% limits
`CI_LowerLimitHR` and `CI_UpperLimitHR`, and the concordance `C_index`. With
`dichotomizationResults` the matrix `pValuesDichotomized` has p-values for the column split at each of
its `percentiles`, and `MinimumDichotPvalue` the smallest.

`event` is as in [`coxRegressionResiduals`](@ref); R's deviance residuals are wrong for 1/2 coding.
As in R, `qValues=false` has no effect on the fast calculation. Q-values that cannot be calculated
are `NaN`.
"""
function standardScreeningCensoredTime(time::AbstractVector, event::AbstractVector, datExpr::AbstractMatrix{<:Real};
        percentiles=[0.1, 0.3, 0.5, 0.7, 0.9], dichotomizationResults::Bool=false, qValues::Bool=true,
        fastCalculation::Bool=true, geneNames=nothing)
    X = Matrix{Float64}(datExpr)
    m, p = size(X)
    length(time) == m || throw(ArgumentError("The length of the time variable does not equal the number of rows of datExpr."))
    length(event) == m || throw(ArgumentError("The length of the event variable does not equal the number of rows of datExpr."))
    t, s = _surv(time, event)
    q(v) = something(_qvalue_narm(v), fill(NaN, p))
    ID = geneNames === nothing ? ["X$i" for i in 1:p] : collect(geneNames)
    corDeviance = vec(_cor(_colmat(_cox_residuals(t, s, zeros(m, 0))[2]), X))
    pvalueDeviance = corPvalueFisher(corDeviance, count(!isnan, t))
    fastCalculation && return (ID=ID, pvalueDeviance=pvalueDeviance, qvalueDeviance=q(pvalueDeviance), corDeviance=corDeviance)

    known = findall(.!isnan.(t) .& .!isnan.(s))
    tt = copy(t)
    isempty(known) || (tt[known] = _merge_close_times(t[known]))
    function fit(x)
        rows = [i for i in known if !isnan(x[i])]
        w = view(x, rows)
        (length(rows) < 2 || all(==(w[1]), w)) && return nothing
        R = _RiskSets(tt, s, rows)
        _coxfit(_colmat(x[R.order]), R)
    end
    chisq1(v) = erfc(sqrt(max(v, 0.0) / 2))
    wald(f) = f === nothing ? NaN : chisq1((f.coef[1] / f.se[1])^2)
    B, D = fill(NaN, p, 6), fill(NaN, p, length(percentiles))
    Threads.@threads for j in 1:p
        x = X[:, j]
        f = fit(x)
        if f !== nothing
            b, e = f.coef[1], 1.96 * f.se[1]
            B[j, :] .= (wald(f), chisq1(f.score), exp(b), exp(b - e), exp(b + e), _censored_cindex(x, t, s))
        end
        v = _nn(x)
        dichotomizationResults && !isempty(v) && for (k, pr) in enumerate(percentiles)
            cut = quantile_type7(v, pr)
            D[j, k] = wald(fit([isnan(a) ? NaN : Float64(a > cut) for a in x]))
        end
    end
    pw, pl = B[:, 1], B[:, 2]
    tests = qValues ? (pvalueWald=pw, qvalueWald=q(pw), pvalueLogrank=pl, qvalueLogrank=q(pl), pvalueDeviance=pvalueDeviance,
                       qvalueDeviance=q(pvalueDeviance)) :
                      (pvalueWald=pw, pvalueLogrank=pl, pvalueDeviance=pvalueDeviance)
    out = merge((ID=ID,), tests, (corDeviance=corDeviance, HazardRatio=B[:, 3], CI_LowerLimitHR=B[:, 4],
                                  CI_UpperLimitHR=B[:, 5], C_index=B[:, 6]))
    dichotomizationResults || return out
    smallest = [(v = _nn(r); isempty(v) ? NaN : minimum(v)) for r in eachrow(D)]
    merge(out, (MinimumDichotPvalue=smallest, pValuesDichotomized=D))
end
