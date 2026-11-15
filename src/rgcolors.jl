function rgcolors_func(n::Int=50)
    k = round(Int, n / 2)
    seqk = collect(range(0.0, 1.0, length=k))
    r = vcat(fill(0.0, k), seqk)
    g = vcat(reverse(seqk), fill(0.0, k))
    # ensure length 2k
    r = r[1:2*k]; g = g[1:2*k]
    res = String[]
    for i in 1:(2*k)
        rr = round(Int, r[i] * 255)
        gg = round(Int, g[i] * 255)
        push!(res, "#" * uppercase(string(rr, base=16, pad=2)) * uppercase(string(gg, base=16, pad=2)) * "00")
    end
    res
end