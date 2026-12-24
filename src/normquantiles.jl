# Port of preprocessCore's `normalize.quantiles` (src/qnorm.c).

"""
    normalize_quantiles(X) -> Matrix

Quantile normalization of the columns of `X`, matching `preprocessCore::normalize.quantiles`.
Every column is mapped onto the mean of the sorted columns; tied values share the target at
their average rank. Columns with missing values are stretched by linear interpolation, and
their missing entries stay `NaN`. O(p n log n) for `p` columns of `n` rows.
"""
function normalize_quantiles(X::AbstractMatrix{<:Real})
    nr, nc = size(X)
    out = Matrix{Float64}(X)
    target = zeros(nr)
    for j in 1:nc
        s = sort!(_nn(view(out, :, j)))
        m = length(s)
        if m == nr
            target .+= s
        elseif m > 0
            for i in 1:nr
                target[i] += _interp_at(s, 1 + (m - 1) * ((i - 1) / (nr - 1)))
            end
        end
    end
    target ./= nc
    for j in 1:nc
        c = view(out, :, j)
        seen = findall(!isnan, c)
        isempty(seen) && continue
        m = length(seen)
        rk = _rank_average(c[seen])
        for (k, i) in enumerate(seen)
            if m == nr
                lo = floor(Int, rk[k])
                out[i, j] = rk[k] - lo > 0.4 ? 0.5 * (target[lo] + target[lo + 1]) : target[lo]
            else
                out[i, j] = _interp_at(target, 1 + (nr - 1) * (m == 1 ? 0.0 : (rk[k] - 1) / (m - 1)))
            end
        end
    end
    out
end

# Linear interpolation of `s` at the 1-based fractional index `h`, with C's rounding slack.
function _interp_at(s, h)
    slack = 4 * eps(Float64)
    lo = floor(Int, h + slack)
    frac = h - lo
    abs(frac) <= slack && (frac = 0.0)
    frac == 0 ? s[lo] : (1 - frac) * s[lo] + frac * s[lo + 1]
end
