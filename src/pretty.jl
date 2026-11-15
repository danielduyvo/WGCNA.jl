# R's pretty() (R_pretty C) port.
function R_pretty(lo::Float64, up::Float64, ndiv::Int, min_n::Int,
                  shrink_sml::Float64, h::Float64, h5::Float64, f_min::Float64,
                  eps_correction::Int, return_bounds::Int)
    # returns (lo_out, up_out, ndiv_out, unit, ns, nu)
    lo_ = lo; up_ = up
    dx = up_ - lo_
    if dx == 0 && up_ == 0
        cell = 1.0
        i_small = true
    else
        cell = max(abs(lo_), abs(up_))
        U = 1 + ((h5 >= 1.5*h + 0.5) ? 1.0/(1.0+h) : 1.5/(1.0+h5))
        U *= max(1, ndiv) * eps()  # DBL_EPSILON
        i_small = dx < cell * U * 3
    end
    if i_small
        if cell > 10
            cell = 9 + cell/10
        end
        cell *= shrink_sml
        if min_n > 1
            cell /= min_n
        end
    else
        cell = dx
        if isfinite(dx)
            if ndiv > 1
                cell /= ndiv
            end
        else
            if ndiv < 2
                # warning
            else
                cell = up_/ndiv - lo_/ndiv
            end
        end
    end
    subsmall = f_min * floatmin(Float64)
    if subsmall == 0.0
        subsmall = floatmin(Float64)
    end
    if cell < subsmall
        cell = subsmall
    elseif cell > floatmax(Float64)/1.25
        cell = floatmax(Float64)/1.25
    end
    base = 10.0^floor(log10(cell))
    unit = base
    U2 = 2*base
    if (U2 - cell) < h*(cell - unit)
        unit = U2
        U2 = 5*base
        if (U2 - cell) < h5*(cell - unit)
            unit = U2
            U2 = 10*base
            if (U2 - cell) < h*(cell - unit)
                unit = U2
            end
        end
    end
    ns = floor(lo_/unit + 1e-10)
    nu = ceil(up_/unit - 1e-10)
    # adjust ns upward while too large
    while ns*unit > lo + 1e-10*unit
        ns -= 1
    end
    while !isfinite(ns*unit)
        ns += 1
    end
    while nu*unit < up - 1e-10*unit
        nu += 1
    end
    while !isfinite(nu*unit)
        nu -= 1
    end
    k = round(Int, 0.5 + nu - ns)
    if k < min_n
        kk = min_n - k
        if lo_ == 0.0 && ns == 0.0 && up_ != 0.0
            nu += kk
        elseif up_ == 0.0 && nu == 0.0 && lo_ != 0.0
            ns -= kk
        elseif ns >= 0.0
            nu += div(kk,2)
            ns -= div(kk,2) + (kk % 2)
        else
            ns -= div(kk,2)
            nu += div(kk,2) + (kk % 2)
        end
        ndiv_out = min_n
    else
        ndiv_out = k
    end
    if return_bounds != 0
        if ns*unit < lo_
            lo = ns*unit
        end
        if nu*unit > up_
            up = nu*unit
        end
    else
        lo = ns
        up = nu
    end
    return (lo, up, ndiv_out, unit, ns, nu)
end

function pretty_breaks(x, n=5; min_n=nothing, shrink_sml=0.75, high_u_bias=1.5, u5_bias=nothing, eps_correct=0, f_min=2^-20, bounds=true)
    if min_n === nothing
        min_n = n ÷ 3
    end
    if u5_bias === nothing
        u5_bias = 0.5 + 1.5*high_u_bias
    end
    finite = filter(isfinite, float.(x))
    if isempty(finite)
        return Float64[]
    end
    lo = minimum(finite)
    up = maximum(finite)
    if lo == up
        # R handles specially; return [lo-1, lo, lo+1]? approximate
        return [lo-1.0, lo, lo+1.0]
    end
    ndiv = n
    lo_out, up_out, ndiv_out, unit, ns, nu = R_pretty(lo, up, ndiv, min_n, shrink_sml, high_u_bias, u5_bias, f_min, eps_correct, bounds ? 1 : 0)
    if bounds
        breaks = collect((ns*unit):unit:(nu*unit))
    else
        breaks = collect((ns):1:(nu))  # not used
    end
    breaks
end
