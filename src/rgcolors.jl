"""
    rgcolors_func(n=50)

`2 * round(n / 2)` colors from green through black to red, as `#RRGGBB`.
"""
function rgcolors_func(n::Int=50)
    up = _seq(0, 1, round(Int, n / 2))
    [_rgb(r, g, 0) for (r, g) in zip([zero(up); up], [reverse(up); zero(up)])]
end
