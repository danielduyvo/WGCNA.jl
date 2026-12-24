# smooth.spline(x, y, df=): port of the parts of R's stats package `qvalue` needs
# (R/smspline.R, src/sbart.c). Unit weights; the smoothing parameter is found by the
# same bounded Brent search on `spar`, because its loose tolerance (1e-4) shows in
# the result.

# The four cubic B-splines, or their `deriv`-th derivatives, that are nonzero on
# [t[l], t[l+1]], at x.
function _bspline4(t::Vector{Float64}, l::Int, x::Float64, deriv::Int=0)
    function basis(order)                     # nonzero: indices l-order+1 .. l
        b = zeros(order)
        b[1] = 1.0
        for k in 2:order
            prev = 0.0
            for i in 1:(k - 1)
                r, lft = t[l + i], t[l + 1 - k + i]
                w = b[i] / (r - lft)
                b[i] = prev + (r - x) * w
                prev = (x - lft) * w
            end
            b[k] = prev
        end
        b
    end
    b = basis(4 - deriv)
    for ord in (5 - deriv):4                  # differentiate up to cubic
        c = zeros(ord)
        for i in 1:(ord - 1)
            lft = l - ord + 1 + i
            w = (ord - 1) * b[i] / (t[lft + ord - 1] - t[lft])
            c[i] -= w
            c[i + 1] += w
        end
        b = c
    end
    b
end

_knot_interval(t, nk, x) = clamp(searchsortedlast(t, x), 4, nk)

function _nknots_smspl(n::Int)
    n < 50 && return n
    a1, a2, a3, a4 = log2(50), log2(100), log2(140), log2(200)
    trunc(Int, n < 200 ? 2^(a1 + (a2 - a1) * (n - 50) / 150) :
               n < 800 ? 2^(a2 + (a3 - a2) * (n - 200) / 600) :
               n < 3200 ? 2^(a3 + (a4 - a3) * (n - 800) / 2400) :
               200 + (n - 3200)^0.2)
end

"""
    _smooth_spline(x, y, df) -> f

Fit R's `smooth.spline(x, y, df=df)`; `f(x0)` evaluates it within the data range.
"""
function _smooth_spline(x::Vector{Float64}, y::Vector{Float64}, df::Real)
    n = length(x)
    # Merge x values equal to within R's tolerance.
    tol = 1e-6 * (quantile_type7(x, 0.75) - quantile_type7(x, 0.25))
    tol > 0 || throw(ArgumentError("'tol' must be strictly positive and finite."))
    key = round.((x .- mean(x)) ./ tol)
    ord = sortperm(x)
    ux, yb, w2 = Float64[], Float64[], Float64[]
    last = NaN
    for i in ord
        if key[i] == last
            yb[end] += y[i]
            w2[end] += 1
        else
            push!(ux, x[i]); push!(yb, y[i]); push!(w2, 1.0)
        end
        last = key[i]
    end
    yb ./= w2
    nx = length(ux)
    nx <= 3 && throw(ArgumentError("need at least four unique 'x' values."))
    1 < df <= nx || throw(ArgumentError("need 1 < df <= number of unique x values."))

    range = ux[end] - ux[1]
    xb = (ux .- ux[1]) ./ range
    nknots = _nknots_smspl(nx)
    inner = nknots == nx ? xb :
            [xb[trunc(Int, 1 + (i - 1) * (nx - 1) / (nknots - 1) + 1e-10)] for i in 1:nknots]
    t = vcat(fill(xb[1], 3), inner, fill(xb[end], 3))
    nk = nknots + 2

    XWX, SG, xwy = zeros(nk, nk), zeros(nk, nk), zeros(nk)
    L = [_knot_interval(t, nk, v) for v in xb]
    for i in 1:nx
        b, l = _bspline4(t, L[i], xb[i]), L[i]
        for a in 1:4
            xwy[l - 4 + a] += w2[i] * yb[i] * b[a]
            for c in 1:4
                XWX[l - 4 + a, l - 4 + c] += w2[i] * b[a] * b[c]
            end
        end
    end
    for l in 4:nk
        h = t[l + 1] - t[l]
        h > 0 || continue
        y1 = _bspline4(t, l, t[l], 2)
        y2 = _bspline4(t, l, t[l + 1], 2) .- y1
        for a in 1:4, c in 1:4      # .3330, not 1/3, is R's own constant
            SG[l - 4 + a, l - 4 + c] += h * (y1[a] * y1[c] +
                (y2[a] * y1[c] + y2[c] * y1[a]) * 0.5 + y2[a] * y2[c] * 0.3330)
        end
    end
    ratio = sum(XWX[i, i] for i in 3:(nk - 3)) / sum(SG[i, i] for i in 3:(nk - 3))

    coef = Vector{Float64}(undef, nk)
    levb = [_bspline4(t, L[i], i == nx ? xb[i] - 1e-11 : xb[i]) for i in 1:nx]
    function crit(spar)
        A = XWX + ratio * 16.0^(6spar - 2) * SG
        F = cholesky(Symmetric(A); check=false)
        issuccess(F) || throw(ArgumentError("smoothing parameter value too small."))
        coef .= F \ xwy
        S = inv(F)
        lev = sum(w2[i] * dot(levb[i], S[(L[i] - 3):L[i], (L[i] - 3):L[i]], levb[i]) for i in 1:nx)
        3 + (df - lev)^2
    end

    # Brent minimisation, as in sbart.c. The returned coefficients are those of the
    # last point evaluated, which need not be the best one: R does the same.
    gold = 0.381966011250105151795
    a, b = -1.5, 1.5
    v = w = xx = a + gold * (b - a)
    d = e = 0.0
    fx = crit(xx)
    fv = fw = fx
    for _ in 1:500
        xm = (a + b) / 2
        tol1 = 2e-8 * abs(xx) + 1e-4 / 3
        tol2 = 2tol1
        abs(xx - xm) <= tol2 - (b - a) / 2 && break
        golden = true
        if abs(e) > tol1 && isfinite(fx) && isfinite(fv) && isfinite(fw)
            r = (xx - w) * (fx - fv)
            q = (xx - v) * (fx - fw)
            p = (xx - v) * q - (xx - w) * r
            q = 2(q - r)
            q > 0 && (p = -p)
            q = abs(q)
            r, e = e, d
            if abs(p) < abs(q * r / 2) && q != 0 && p > q * (a - xx) && p < q * (b - xx)
                golden = false
                d = p / q
                u = xx + d
                (u - a < tol2 || b - u < tol2) && (d = copysign(tol1, xm - xx))
            end
        end
        if golden
            e = xx >= xm ? a - xx : b - xx
            d = gold * e
        end
        u = xx + (abs(d) >= tol1 ? d : copysign(tol1, d))
        fu = crit(u)
        if fu <= fx
            u >= xx ? (a = xx) : (b = xx)
            v, fv, w, fw, xx, fx = w, fw, xx, fx, u, fu
        else
            u < xx ? (a = u) : (b = u)
            if fu <= fw || w == xx
                v, fv, w, fw = w, fw, u, fu
            elseif fu <= fv || v == xx || v == w
                v, fv = u, fu
            end
        end
    end
    function (x0)
        s = (x0 - ux[1]) / range
        0 <= s <= 1 || throw(ArgumentError("extrapolation is not supported."))
        l = _knot_interval(t, nk, s)
        dot(_bspline4(t, l, s), view(coef, (l - 3):l))
    end
end
