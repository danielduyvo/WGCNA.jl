using WGCNA
using Test
using Random
using LinearAlgebra: diag, issymmetric
using DelimitedFiles: readdlm

# The equivalence harness defines a module, so include it exactly once here
# rather than from each testset that needs it.
const EQDIR = joinpath(@__DIR__, "equivalence")
const EQDATA = isdir(joinpath(EQDIR, "data"))
if EQDATA
    include(joinpath(EQDIR, "harness.jl"))
    using .EquivHarness
    include(joinpath(EQDIR, "hcties.jl"))
    loadref(fx, key) =
        (p = joinpath(EquivHarness.REFDIR, "$(fx)_$(key).csv");
         isfile(p) ? EquivHarness.readmat(p) : nothing)
end

"""
    naive_hclust(d, code) -> (merge, height)

Reference implementation of agglomerative clustering: O(n^3), and written to be
obviously right rather than fast. Every step rescans all active clusters and
rebuilds the active distance matrix from scratch, so it shares no logic with the
cached implementation it checks. Ties go to the lower node id, the same rule
`hclust` uses, which is what makes this a check of the cache rather than a
check of two different tie-break rules.
"""
function naive_hclust(d::AbstractMatrix{<:Real}, code::Int)
    n = size(d, 1)
    node = collect(1:n)
    m = n
    D = Matrix{Float64}(d)
    ncl = ones(Int, 2n - 1)
    merge = zeros(Int, n - 1, 2)
    height = zeros(Float64, n - 1)

    for step in 1:(n - 1)
        nnbest = fill(Inf, m)
        nnslot = zeros(Int, m)
        for s in 1:m, t in 1:m
            s == t && continue
            if D[s, t] < nnbest[s] ||
               (D[s, t] == nnbest[s] && nnslot[s] != 0 && node[t] < node[nnslot[s]])
                nnbest[s] = D[s, t]
                nnslot[s] = t
            end
        end
        gv, gs = Inf, 0
        for s in 1:m
            if nnbest[s] < gv || (nnbest[s] == gv && gs != 0 && node[s] < node[gs])
                gv, gs = nnbest[s], s
            end
        end
        sa, sb = gs, nnslot[gs]
        dab = gv
        ia, ib = node[sa], node[sb]
        ia, ib = ia <= ib ? (ia, ib) : (ib, ia)
        merge[step, 1] = ia <= n ? -ia : ia - n
        merge[step, 2] = ib <= n ? -ib : ib - n
        height[step] = dab

        newnode = n + step
        na, nb = ncl[ia], ncl[ib]
        ncl[newnode] = na + nb

        keep = [s for s in 1:m if s != sa && s != sb]
        m2 = length(keep)
        D2 = zeros(Float64, n, n)
        for i in 1:m2, j in 1:m2
            D2[i, j] = D[keep[i], keep[j]]
        end
        for i in 1:m2
            v = WGCNA._lw_update(code, na, nb, ncl[node[keep[i]]], dab,
                                 D[keep[i], sa], D[keep[i], sb])
            D2[i, m2 + 1] = D2[m2 + 1, i] = v
        end
        node = node[keep]
        push!(node, newnode)
        D = D2
        m = m2 + 1
    end
    return merge, height
end

@testset "WGCNA.jl" begin

    @testset "quantile kernels" begin
        # R type-7 reference values (stats::quantile default).
        v = [1.0, 2.0, 3.0, 4.0]
        @test WGCNA.quantile_type7(v, 0.0) == 1.0
        @test WGCNA.quantile_type7(v, 1.0) == 4.0
        @test WGCNA.quantile_type7(v, 0.5) == 2.5
        @test WGCNA.quantile_type7(v, 0.25) == 1.75
        # p == 0 must return the minimum, not the first element in file order.
        @test WGCNA.quantile_type7([5.0, 1.0, 9.0], 0.0) == 1.0
        @test WGCNA.quantile_type7([5.0, 1.0, 9.0], 1.0) == 9.0
        # NAs are dropped, matching WGCNA's NA handling:
        # quantile(c(1,NA,3,4), 0.5, na.rm=TRUE) == quantile(c(1,3,4), 0.5) == 3
        @test WGCNA.quantile_type7([1.0, NaN, 3.0, 4.0], 0.5) == 3.0
        @test isnan(WGCNA.quantile_type7([NaN, NaN], 0.5))
        # type-1 = order statistic at ceil(n*p).
        @test WGCNA.quantile_type1(v, 0.0) == 1.0
        @test WGCNA.quantile_type1(v, 0.5) == 2.0
        @test WGCNA.quantile_type1(v, 1.0) == 4.0
        @test WGCNA.median_type7(v) == 2.5
        # column/row kernels agree with the scalar kernel.
        M = [1.0 2.0; 3.0 5.0; 5.0 11.0]
        @test WGCNA.colQuantileC_type7(M, 0.5) == [WGCNA.quantile_type7(view(M, :, j), 0.5) for j in 1:2]
        @test WGCNA.rowQuantileC_type7(M, 0.5) == [WGCNA.quantile_type7(view(M, i, :), 0.5) for i in 1:3]
    end

    @testset "RNG scoping" begin
        r1 = WGCNA.rng_for(42)
        r2 = WGCNA.rng_for(42)
        @test rand(r1, 5) == rand(r2, 5)
        @test WGCNA.make_seed(nothing) == 54321
        @test WGCNA.make_seed(7) == 7
        # A scoped helper must not disturb the global RNG stream: drawing from
        # the global RNG after a seeded() call must match a pristine run.
        Random.seed!(123)
        a = rand(3)
        Random.seed!(123)
        WGCNA.seeded((rng, n) -> rand(rng, n), 999, 3)
        b = rand(3)
        @test a == b
    end

    @testset "adjacency / TOMsimilarity unit behaviour" begin
        X = [1.0 2.0 3.0; 2.0 4.0 5.0; 3.0 5.0 9.0; 4.0 8.0 10.0]
        A = adjacency(X; type = "unsigned", power = 6)
        @test all(A .>= 0)
        @test diag(A) ≈ ones(size(A, 1))      # |cor(x,x)| = 1 -> 1^power
        @test issymmetric(A)
        # signed maps [-1,1] -> [0,1]; signed hybrid truncates negatives.
        S = adjacency(X; type = "signed", power = 6)
        @test all(S .>= 0) && all(S .<= 1)
        H = adjacency(X; type = "signed hybrid", power = 6)
        @test all(H .>= 0)
        # unsigned must be abs(signed) relationship on correlations.
        C = cor(X; use = "all.obs")
        @test A ≈ abs.(C) .^ 6
        @test S ≈ ((1 .+ C) ./ 2) .^ 6
        @test H ≈ max.(C, 0) .^ 6
        # TOM: diagonal is 1 and the matrix is symmetric for every type.
        for tt in ["unsigned", "signed", "signed Nowick", "unsigned 2",
                   "signed 2", "signed Nowick 2"]
            T = TOMsimilarity(A; TOMType = tt)
            @test all(diag(T) .== 1.0)
            @test issymmetric(T)
        end
        # suppress options must not error and keep diagonal.
        Ts = TOMsimilarity(A; TOMType = "signed", suppressTOMForZeroAdjacencies = true)
        @test all(diag(Ts) .== 1.0)
        Tn = TOMsimilarity(A; TOMType = "signed Nowick", suppressNegativeTOM = true)
        @test all(diag(Tn) .== 1.0) && all(Tn .>= 0)
        # TOMdist = 1 - TOM.
        @test TOMdist(A) ≈ 1 .- TOMsimilarity(A)
        # Distance adjacency: R's 1 - (d/max(d))^2 is monotonically decreasing
        # in distance, and a pair of identical columns is at distance 0.
        Z = [0.0 1.0 3.0 7.0; 0.0 1.0 3.0 7.0; 0.0 1.0 3.0 7.0; 0.0 1.0 3.0 7.0]
        D = adjacency(Z; type = "distance")
        @test issymmetric(D) && all(D .<= 1 + 1e-12)
        @test D[1, 1] > D[1, 2] > D[1, 3] > D[1, 4]   # farther -> smaller
        @test D[1, 1] ≈ 1.0                         # d = 0 -> 1
        @test D[1, 4] ≈ 0.0                         # d = max -> 0
        # Degenerate: all columns identical => max(d) = 0, so R yields all NaN.
        W = [1.0 1.0 1.0; 2.0 2.0 2.0; 3.0 3.0 3.0]
        @test all(isnan, adjacency(W; type = "distance"))
    end

    @testset "R oracle equivalence (cor/bicor/adjacency/TOM)" begin
        if !EQDATA
            @info "skipping equivalence tests: run generate_fixtures.R first"
        else
            hybrid(X) = begin
                c = cor(X; use = "pairwise.complete.obs")
                for i in eachindex(c); c[i] < 0 && (c[i] = 0.0); end
                c .^ 6
            end
            cor_cases = [
                ("cor",          X -> cor(X; use = "pairwise.complete.obs")),
                ("cor_all",      X -> cor(X; use = "all.obs")),
                ("bicor",        X -> bicor(X; use = "pairwise.complete.obs")),
                ("bicor_mpo05",  X -> bicor(X; use = "pairwise.complete.obs", maxPOutliers = 0.05)),
                ("adj_unsigned", X -> adjacency(X; type="unsigned", power=6)),
                ("adj_signed",   X -> adjacency(X; type="signed", power=6)),
                ("adj_hybrid",   X -> adjacency(X; type="signed hybrid", power=6)),
                ("adj_unsigned1",X -> adjacency(X; type="unsigned", power=1)),
                ("adj_bicor",    X -> adjacency(X; type="unsigned", power=6, corFnc="bicor")),
                ("adj_distance", X -> adjacency(X; type="distance")),
                ("tom_unsigned", X -> TOMsimilarity(hybrid(X); TOMType="unsigned")),
                ("tom_unsigned_mean", X -> TOMsimilarity(hybrid(X); TOMType="unsigned", TOMDenom="mean")),
                ("tom_signed",   X -> TOMsimilarity(hybrid(X); TOMType="signed")),
                ("tom_signed_mean", X -> TOMsimilarity(hybrid(X); TOMType="signed", TOMDenom="mean")),
                ("tom_nowick",   X -> TOMsimilarity(hybrid(X); TOMType="signed Nowick")),
                ("tom_unsigned2",X -> TOMsimilarity(hybrid(X); TOMType="unsigned 2")),
                ("tom_signed2",  X -> TOMsimilarity(hybrid(X); TOMType="signed 2")),
                ("tom_nowick2",  X -> TOMsimilarity(hybrid(X); TOMType="signed Nowick 2")),
                ("tom_suppress", X -> TOMsimilarity(hybrid(X); TOMType="signed", suppressTOMForZeroAdjacencies=true)),
                ("tom_suppressneg", X -> TOMsimilarity(hybrid(X); TOMType="signed Nowick", suppressNegativeTOM=true)),
                ("ks_tom_signed", X -> TOMsimilarity(hybrid(X) .* 2 .- 1; TOMType="signed")),
            ]
            nchecked = 0
            for fx in ["dense", "na", "zerovar", "outliers", "tiny", "wide", "ties"]
                for (name, f) in cor_cases
                    r = EquivHarness.check_case(fx, name, f)
                    r === nothing && continue
                    ma, mr, nn, ok = r
                    @testset "$fx/$name" begin
                        @test nn == 0
                        @test ok
                    end
                    nchecked += 1
                end
            end
            @info "checked $nchecked oracle cases"
        end
    end
    @testset "dist metrics" begin
        # dist treats COLUMNS as the objects, matching canonical R.
        X = [0.0 1.0 3.0; 2.0 2.0 8.0; -1.0 4.0 0.0]
        D = dist(X)
        @test D isa AbstractMatrix{Float64}
        @test size(D) == (3, 3)
        @test issymmetric(D)
        @test all(diag(D) .== 0.0)
        # euclidean: col1 = [0,2,-1], col2 = [1,2,4], col3 = [3,8,0]
        @test D[1, 2] ≈ sqrt(26)
        @test D[1, 3] ≈ sqrt(46)
        @test D[2, 3] ≈ sqrt(56)
        # manhattan / maximum agree with their own definitions
        @test dist(X; metric = "manhattan")[1, 2] ≈ 6
        @test dist(X; metric = "maximum")[1, 2] ≈ 5
        # canberra: sum |a-b| / (|a| + |b|) over positions that differ
        @test dist(X; metric = "canberra")[1, 2] ≈ 2.0
        # a 0-0 position contributes 0, so this is just the single 0-1 term
        @test dist([0.0 0.0; 0.0 1.0]; metric = "canberra")[1, 2] ≈ 1.0
        # binary: disagreeing positions over positions that are not 0-0
        B = [0.0 0.0 1.0; 0.0 1.0 1.0; 1.0 1.0 1.0]
        @test dist(B; metric = "binary")[1, 2] ≈ 0.5
        @test dist(B; metric = "binary")[1, 3] ≈ 2 / 3
        @test dist(B; metric = "binary")[2, 3] ≈ 1 / 3
        # minkowski with p=1 is manhattan, p=2 is euclidean
        @test dist(X; metric = "minkowski", p = 1.0) ≈ dist(X; metric = "manhattan")
        @test dist(X; metric = "minkowski", p = 2.0) ≈ dist(X; metric = "euclidean")
        # R's match.arg: partial names resolve, ambiguous prefixes do not
        @test dist(X; metric = "euc") ≈ D
        @test dist(X; metric = "man") ≈ dist(X; metric = "manhattan")
        @test_throws ArgumentError dist(X; metric = "m")     # manhattan/minkowski
        @test_throws ArgumentError dist(X; metric = "nope")
        # R's dist matches pmatch(method, "euclidian") as a typo tolerance, so
        # that spelling and its unique prefixes select euclidean. Verified
        # against R 4.3.2, which accepts these and rejects the two below.
        @test dist(X; metric = "euclidian") ≈ D
        @test dist(X; metric = "euclid") ≈ D
        @test dist(X; metric = "euc") ≈ D
        # R's dist has no cityblock/chebyshev aliases; accepting them would be
        # a silent extension rather than parity.
        @test_throws ArgumentError dist(X; metric = "cityblock")
        @test_throws ArgumentError dist(X; metric = "chebyshev")
        # An empty name matches nothing in R, including the typo probe.
        @test_throws ArgumentError dist(X; metric = "")
        @test_throws ArgumentError dist(X; metric = "minkowski", p = 0.0)
    end

    @testset "hclust core behaviour" begin
        D = [0.0 1.0 5.0 9.0
             1.0 0.0 4.0 8.0
             5.0 4.0 0.0 2.0
             9.0 8.0 2.0 0.0]
        hc = hclust(D; method = "complete")
        @test hc isa HclustResult
        @test size(hc.merge) == (3, 2)
        @test length(hc.height) == 3
        @test length(hc.order) == 4
        # complete linkage on this input: 1-2 at 1, 3-4 at 2, then the two pairs
        @test hc.height[1] ≈ 1.0
        @test hc.height[2] ≈ 2.0
        @test hc.merge[1, :] == [-1, -2]
        @test hc.merge[2, :] == [-3, -4]
        @test hc.merge[3, :] == [1, 2]
        # heights are non-decreasing for the reducible methods
        for m in ["single", "complete", "average", "ward.D", "ward.D2"]
            @test issorted(hclust(D; method = m).height)
        end
        # every method resolves, including partial and exact names
        for m in ["single", "complete", "average", "mcquitty", "ward.D",
                  "centroid", "median", "ward.D2", "ward.D2"]
            @test hclust(D; method = m) isa HclustResult
        end
        @test_throws ArgumentError hclust(D; method = "nope")
        @test_throws ArgumentError hclust(D; method = "ward")   # renamed, not aliased
        # a 2x2 input must be a degenerate but valid tree
        h2 = hclust([0.0 3.0; 3.0 0.0])
        @test h2.merge == reshape([-1, -2], 1, 2)
        @test h2.height ≈ [3.0]
        @test h2.order == [1, 2]
    end

    @testset "cutree" begin
        # complete-linkage tree: merge (-1,-2)@1, (-3,-4)@2, (1,2)@9
        D = [0.0 1.0 5.0 9.0
             1.0 0.0 4.0 8.0
             5.0 4.0 0.0 2.0
             9.0 8.0 2.0 0.0]
        hc = hclust(D; method = "complete")
        @test hc.merge == [-1 -2; -3 -4; 1 2]
        @test hc.height ≈ [1.0, 2.0, 9.0]
        @test cutree(hc; k = 4) == [1, 2, 3, 4]
        @test cutree(hc; k = 3) == [1, 1, 2, 3]
        @test cutree(hc; k = 2) == [1, 1, 2, 2]
        @test cutree(hc; k = 1) == ones(Int, 4)
        # labels are renumbered by first appearance over 1..n. The reversed
        # tree merges (3,4) first, so its clusters label as 1122.
        rev = hclust(D[4:-1:1, 4:-1:1]; method = "complete")
        @test cutree(rev; k = 2) == [1, 1, 2, 2]
        @test cutree(rev; k = 3) == [1, 2, 3, 3]
        # a vector k yields a matrix with one column per k
        @test size(cutree(hc; k = [2, 3])) == (4, 2)
        # h = cuts use height <= h, so a cut at a height already reached merges it
        @test cutree(hc; h = 0.5) == [1, 2, 3, 4]
        @test cutree(hc; h = 1.0) == [1, 1, 2, 3]
        @test cutree(hc; h = 2.0) == [1, 1, 2, 2]
        @test cutree(hc; h = 100.0) == ones(Int, 4)
        @test_throws ArgumentError cutree(hc)
        @test_throws ArgumentError cutree(hc; k = 0)
        @test_throws ArgumentError cutree(hc; k = 5)
        # unsorted heights must be rejected for h=, as in R
        bad = HclustResult([-1 -2; 1 2], [5.0, 1.0], [1, 2], ["a", "b", "c"],
                           "complete", nothing)
        @test_throws ArgumentError cutree(bad; h = 2.0)
    end

    @testset "R oracle equivalence (dist/hclust/cutree)" begin
        if !EQDATA
            @info "skipping tree equivalence tests: run generate_fixtures.R first"
        else
            TREE_METHODS = ["single", "complete", "average", "mcquitty",
                            "ward.D", "centroid", "median", "ward.D2"]
            TREE_METRICS = ["euclidean", "manhattan", "binary", "maximum", "canberra"]
            nchecked = 0
            for fx in ["dense", "na", "zerovar", "outliers", "tiny", "wide", "ties"]
                datpath = joinpath(EquivHarness.DATADIR, "$(fx).csv")
                isfile(datpath) || continue
                X = EquivHarness.readmat(datpath)
                sub = size(X, 2) >= 12 ? X[:, 1:12] : X
                if !any(isnan, sub)
                    for m in TREE_METRICS
                        # check_case hands over the full fixture, so mirror the
                        # 12-column subset the references were built from. The
                        # oracle also binarizes before a binary distance.
                        f = m == "binary" ?
                            (Y -> dist((size(Y, 2) >= 12 ? Y[:, 1:12] : Y) .!= 0; metric = m)) :
                            (Y -> dist(size(Y, 2) >= 12 ? Y[:, 1:12] : Y; metric = m))
                        r = EquivHarness.check_case(fx, "dist_$(m)", f)
                        r === nothing && continue
                        ma, mr, nn, ok = r
                        @testset "$fx/dist_$(m)" begin
                            @test nn == 0
                            @test ok
                        end
                        nchecked += 1
                    end
                end
                lpath = joinpath(EquivHarness.REFDIR, "$(fx)_linkage_input.csv")
                isfile(lpath) || continue
                Din = EquivHarness.readmat(lpath)
                for mth in TREE_METHODS
                    # `ties` carries many exact distance collisions. The six
                    # methods ported from fastcluster's NN-chain/MST code
                    # reproduce its tie-breaking and are gated on it like any
                    # other fixture. centroid/median still run the NN-cache
                    # path, whose tie rule is not fastcluster's; that remaining
                    # gap is pinned in "hclust tie-breaking" below.
                    fx == "ties" && mth in ("centroid", "median") && continue
                    hc = hclust(Din; method = mth)
                    np = size(Din, 1)
                    cases = [("merge", Float64.(hc.merge)),
                             ("height", hc.height),
                             ("order", Float64.(hc.order))]
                    # The oracle only records a k= reference when k <= n.
                    for kk in (2, 3, 4, 6)
                        kk <= np && push!(cases, ("cut_k$(kk)", cutree(hc; k = kk)))
                    end
                    # An h= cut needs non-decreasing heights, exactly as R does;
                    # centroid/median/ward can invert on non-Euclidean input.
                    # The cut sits between the 2nd and 3rd *distinct* heights,
                    # as generate_fixtures.R computes it; with repeated heights
                    # (the `ties` fixture) height[2]/height[3] would differ.
                    hs = sort(unique(hc.height))
                    if length(hs) >= 3 && issorted(hc.height; lt = <)
                        push!(cases, ("cut_h", cutree(hc; h = 0.5 * (hs[2] + hs[3]))))
                    end
                    for (suffix, got) in cases
                        B = loadref(fx, "hclust_$(mth)_$(suffix)")
                        B === nothing && continue
                        exact = suffix in ("merge", "order") ||
                                startswith(suffix, "cut_")
                        A = got
                        Rr = B
                        if ndims(B) == 2 && (size(B, 1) == 1 || size(B, 2) == 1)
                            A = vec(A)
                            Rr = vec(B)
                        end
                        if exact
                            @testset "$fx/$(mth)_$(suffix)" begin
                                @test size(A) == size(Rr)
                                @test all(A .== Rr)
                            end
                        else
                            ma, mr, nn, ok = EquivHarness.compare(A, Rr)
                            @testset "$fx/$(mth)_$(suffix)" begin
                                @test nn == 0
                                @test ok
                            end
                        end
                        nchecked += 1
                    end
                end
            end
            @info "checked $nchecked tree oracle cases"
        end
    end

    @testset "hclust vs naive reference" begin
        # centroid/median keep a nearest-neighbour cache updated in O(1) per
        # distance instead of rescanning every active cluster each merge. This
        # pins that cache against a deliberately naive rebuild-everything
        # implementation, including tie-heavy input where the tie-break rule --
        # not just the arithmetic -- has to agree (both use lowest node id).
        #
        # The six fastcluster-ported methods break ties fastcluster's way, which
        # is not the naive rule, so against the naive greedy reference they are
        # checked on tie-free input only: there NN-chain and MST must find the
        # same merges as global-minimum agglomeration (reducibility), which is
        # an independent check of the port. Their tie behaviour is gated
        # against fastcluster itself in "hclust fastcluster port" below.
        codeof = Dict(m => i for (i, m) in enumerate(WGCNA._HCLUST_METHODS))
        generic = ("centroid", "median")
        for trial in 1:24, tieheavy in (false, true)
            n = 4 + (trial * 7) % 19
            rng = MersenneTwister(tieheavy ? trial * 31 : trial * 17)
            X = tieheavy ? round.(randn(rng, 6, n) .* 3) ./ 3 : randn(rng, 6, n)
            D = dist(X)
            for mth in sort(collect(keys(codeof)); by = first)
                tieheavy && !(mth in generic) && continue
                hc = hclust(D; method = mth)
                rm, rh = naive_hclust(D, codeof[mth])
                @test hc.merge == rm
                @test hc.height ≈ rh
            end
        end
    end

    @testset "hclust fastcluster port (tie-heavy corpus vs fastcluster)" begin
        # generate_hclust_ties.R clusters closed-form dissimilarities (integer,
        # k/100, sqrt-of-integer grid, signed-zero and continuous kinds; n from
        # 5 to 2000) with fastcluster::hclust and records merge, height (hex)
        # and order. hcties.jl rebuilds the same inputs bit for bit, checked
        # against a published probe, and every ported method must reproduce
        # fastcluster exactly: merges and order equal, heights bitwise (===).
        cpath = joinpath(EQDIR, "ref", "hcties_cases.csv")
        if EQDATA && isfile(cpath)
            res = HcTies.run(joinpath(EQDIR, "ref"))
            for r in res
                @testset "case $(r.case) $(r.kind) n=$(r.n) $(r.method)" begin
                    @test r.input_ok
                    @test r.merge_ok
                    @test r.height_ok
                    @test r.order_ok
                end
            end
            # Coverage floor: a regeneration that silently dropped cases or
            # methods must fail, not pass on a smaller corpus.
            @test length(res) >= 6 * 87
            @test count(r -> r.kind != "cont", res) >= 6 * 84
            @test Set(r.method for r in res) ==
                  Set(["single", "complete", "average", "mcquitty", "ward.D", "ward.D2"])
            @test maximum(r.n for r in res) >= 2000
        else
            @info "skipping fastcluster tie corpus: run generate_hclust_ties.R first"
        end
    end

    @testset "hclust fastcluster port (unit behaviour)" begin
        D = [0.0 1.0 4.0 5.0
             1.0 0.0 2.0 6.0
             4.0 2.0 0.0 3.0
             5.0 6.0 3.0 0.0]
        # members weight the size-dependent updates (average, Ward) and are
        # ignored by complete/mcquitty/single, exactly as fastcluster's R glue.
        for m in ("complete", "mcquitty", "single")
            @test hclust(D; method = m, members = [3, 1, 1, 2]).height ==
                  hclust(D; method = m).height
        end
        # Values from fastcluster 1.3.0. Unweighted, D({1,2},3) = 3 ties
        # D(3,4) = 3 and the chain keeps {1,2}+3; with members (3,1,1,2),
        # D({1,2},3) = 0.75*4 + 0.25*2 = 3.5, so (3,4) merges first. The
        # heights coincide (14/3 both ways), the trees do not.
        hu = hclust(D; method = "average")
        ha = hclust(D; method = "average", members = [3, 1, 1, 2])
        # members may be any integer AbstractVector; it is copied to a dense
        # Vector{Float64} (a SparseVector used to reach the core unconverted)
        for m in ("complete", "average", "mcquitty", "ward.D", "ward.D2")
            @test hclust(D; method = m, members = 1:4).merge ==
                  hclust(D; method = m, members = [1, 2, 3, 4]).merge
        end
        @test hu.merge == [-1 -2; -3 1; -4 2]
        @test ha.merge == [-1 -2; -3 -4; 1 2]
        @test hu.height == ha.height == [1.0, 3.0, 0x1.2aaaaaaaaaaaap+2]
        # Ward on overflowing finite input: 3 objects overflow to an Inf
        # height (R returns it too), 4 objects reach Inf - Inf, which
        # fastcluster's R glue reports via FE_INVALID rather than returning a
        # NaN-laced tree.
        big3 = fill(1e308, 3, 3); big3[[1, 5, 9]] .= 0.0
        @test hclust(big3; method = "ward.D").height == [1e308, Inf]
        big4 = fill(1e308, 4, 4); big4[[1, 6, 11, 16]] .= 0.0
        @test_throws ArgumentError hclust(big4; method = "ward.D")
        @test hclust(big4; method = "average").height == [1e308, 1e308, 1e308]
        # Signed zeros: fastcluster returns heights [0.0, -0.0, 0.0] here, and
        # R's cutree(h = 0) accepts them as sorted, giving one cluster.
        Zs = zeros(4, 4)
        for (k, (i, j)) in enumerate(((1, 2), (1, 3), (1, 4), (2, 3), (2, 4), (3, 4)))
            Zs[i, j] = Zs[j, i] = (0.0, -0.0, 0.0, -0.0, 0.0, 0.0)[k]
        end
        hz = hclust(Zs; method = "average")
        @test signbit.(hz.height) == [false, true, false]
        @test cutree(hz; h = 0.0) == [1, 1, 1, 1]
        # ...but a NaN height is still "not sorted", as in R
        hn = WGCNA.HclustResult(copy(hz.merge), [1.0, NaN, 3.0], copy(hz.order),
                                String[], "average", nothing)
        @test_throws ArgumentError cutree(hn; h = 3.0)
        # the condensed copy is the only O(n^2) allocation on the NN-chain path
        # (n = 1000: the limit is below a full n x n copy, 8 MB, and the single
        # limit is below one condensed copy, 4 MB.)
        Dr = dist(randn(MersenneTwister(5), 3, 1000))
        hclust(Dr; method = "average")
        @test @allocated(hclust(Dr; method = "average")) < 1.25 * 8 * 1000 * 999 / 2 + 2^20
        # single reads `d` in place: no O(n^2) working copy at all
        hclust(Dr; method = "single")
        @test @allocated(hclust(Dr; method = "single")) < 2^20
    end

    @testset "hclust tie-breaking (centroid/median: known divergence from fastcluster)" begin
        # WGCNA_R calls fastcluster::hclust, not stats::hclust. single,
        # complete, average, mcquitty, ward.D and ward.D2 are line-by-line
        # ports of fastcluster's NN-chain/MST code and match it on ties too
        # (gated above). centroid and median go through fastcluster's
        # generic_linkage, which is not ported: the NN-cache path here picks a
        # legal minimum among tied pairs, but not the one fastcluster picks
        # (12/84 and 20/84 tie cases match in the gate corpus run with all
        # eight methods). Continuous inputs are unaffected, so this is recorded
        # rather than left as a silently-passing omission.
        lpath = joinpath(EquivHarness.REFDIR, "ties_linkage_input.csv")
        if EQDATA && isfile(lpath)
            Din = EquivHarness.readmat(lpath)
            n = size(Din, 1)
            snap = joinpath(EquivHarness.REFDIR, "ties_julia_tiebehavior.csv")
            for mth in ["centroid", "median"]
                hc = hclust(Din; method = mth)
                @testset "$mth structure" begin
                    # n-1 merges, and the leaves are covered exactly once.
                    @test size(hc.merge) == (n - 1, 2)
                    @test sort(-vec(hc.merge[hc.merge .< 0])) == collect(1:n)
                    @test length(hc.height) == n - 1
                    @test length(hc.order) == n
                end
                # Pin the current tie-breaking so it cannot drift unnoticed.
                # Porting generic_linkage would change this snapshot on purpose,
                # at which point the centroid/median skip above goes too.
                if isfile(snap)
                    raw, hdr = readdlm(snap, ',', Any; header = true)
                    cols = vec(String.(hdr[1, :]))
                    mcol = findfirst(==("method"), cols)
                    pcol = findfirst(==("pos"), cols)
                    ccol = findfirst(==("child"), cols)
                    hcol = findfirst(==("height"), cols)
                    rows = [i for i in 1:size(raw, 1) if raw[i, mcol] == mth]
                    # The snapshot is long-form (one row per child), so heights
                    # repeat; compare them against the first child of each step.
                    step1 = [i for i in rows if raw[i, pcol] == 1]
                    @testset "$mth snapshot" begin
                        @test !isempty(rows)
                        @test length(rows) == 2 * (n - 1)
                        @test sort(Int.(raw[rows, ccol])) == sort(vec(hc.merge))
                        @test Float64.(raw[step1, hcol]) ≈ hc.height rtol = EquivHarness.RTOL
                    end
                end
            end
        else
            @info "skipping tie-breaking tests: run generate_fixtures.R first"
        end
    end

    @testset "cutreeDynamicTree / cutreeDynamic vs R" begin
        # Expected label vectors come from
        # test/equivalence/generate_treecut_units.R, which calls the R package on
        # these exact dendrograms. They are inlined so this testset needs no
        # fixture files.
        #
        # The trees are hclust output, not hand-written merge matrices. A
        # hand-built matrix can look valid and still be silently mis-cut by R's
        # C-level cutree (returning three groups for k = 1 is the tell), and a
        # test built on such a tree would assert nonsense on both sides. The
        # generator gates every tree on cutree(k=1) == rep(1,n) and
        # cutree(k=n) == seq_len(n) before using it.
        mkhc(merge, height, order) = HclustResult(merge, height, order, String[],
                                                  "complete", nothing)

        # A: two tight pairs far apart (complete linkage on a 4x4 matrix).
        A = mkhc([ -1 -2; -3 -4; 1 2], [1.0, 1.0, 9.0], [1, 2, 3, 4])
        # C: three tight groups plus stragglers (average linkage, 10 leaves).
        C = mkhc([ -7 -8; -5 -6; -1 -2; -9 1; -3 3; -4 2; -10 5; 6 7; 4 8],
                 [0.07567125328, 0.31542362996, 0.40197676626, 0.40811707952,
                  0.50579415182, 0.67917585534, 8.40450067341, 15.23214879357,
                  26.28054371734],
                 [9, 7, 8, 4, 5, 6, 10, 3, 1, 2])
        # D: the smallest tree that exists, one merge.
        D = mkhc([ -1 -2], [1.0], [1, 2])
        # E: a 12-leaf complete-linkage tree on which deepSplit changes the
        # answer, so the refinement itself is pinned and not just the part both
        # settings share.
        E = mkhc([ -3 -12; -9 1; -5 -10; -1 -11; -4 -8; -2 -6; -7 2; 6 7; 3 4;
                  5 9; 8 10],
                 [0.2651497922, 0.5171609003, 0.9495154810, 0.9988875977,
                  1.1001966665, 1.1575155595, 1.2631635222, 2.2950834268,
                  2.4277432019, 3.4393910876, 3.9195989050],
                 [2, 6, 7, 9, 3, 12, 4, 8, 5, 10, 1, 11])
        emax = maximum(E.height)

        @testset "A: two pairs" begin
            @test cutreeDynamicTree(A; maxTreeHeight=0.5, deepSplit=true,
                                    minModuleSize=2) == zeros(Int, 4)
            @test cutreeDynamicTree(A; maxTreeHeight=1.5, deepSplit=true,
                                    minModuleSize=2) == [1, 1, 2, 2]
            @test cutreeDynamicTree(A; maxTreeHeight=1.5, deepSplit=false,
                                    minModuleSize=2) == [1, 1, 2, 2]
            # Cuts above the tree clamp to 0.99 * 9 = 8.91, still above the
            # final merge at 9? No: 8.91 < 9, so the pairs are *not* cut
            # together -- but both pairs are still the static branches.
            @test cutreeDynamicTree(A; maxTreeHeight=5.0, deepSplit=true,
                                    minModuleSize=2) == [1, 1, 2, 2]
            @test cutreeDynamicTree(A; maxTreeHeight=9.5, deepSplit=true,
                                    minModuleSize=2) == [1, 1, 2, 2]
            @test cutreeDynamicTree(A; maxTreeHeight=nothing, deepSplit=true,
                                    minModuleSize=2) == [1, 1, 2, 2]
            # No branch reaches size 3.
            for cut in (0.5, 1.5, 5.0, 9.5), ds in (true, false)
                @test cutreeDynamicTree(A; maxTreeHeight=cut, deepSplit=ds,
                                        minModuleSize=3) == zeros(Int, 4)
            end
        end

        @testset "C: three groups and stragglers" begin
            @test cutreeDynamicTree(C; maxTreeHeight=0.5, deepSplit=true,
                                    minModuleSize=2) == [3, 3, 0, 0, 2, 2, 1, 1, 1, 0]
            @test cutreeDynamicTree(C; maxTreeHeight=0.5, deepSplit=false,
                                    minModuleSize=2) == [3, 3, 0, 0, 2, 2, 1, 1, 1, 0]
            @test cutreeDynamicTree(C; maxTreeHeight=1.0, deepSplit=true,
                                    minModuleSize=2) == [3, 3, 3, 2, 2, 2, 1, 1, 1, 0]
            for cut in (1.0, 2.0, 4.0, 8.0), ds in (true, false)
                @test cutreeDynamicTree(C; maxTreeHeight=cut, deepSplit=ds,
                                        minModuleSize=2) ==
                      [3, 3, 3, 2, 2, 2, 1, 1, 1, 0]
                @test cutreeDynamicTree(C; maxTreeHeight=cut, deepSplit=ds,
                                        minModuleSize=3) ==
                      [3, 3, 3, 2, 2, 2, 1, 1, 1, 0]
            end
            # Above the tree: clamped, giving one big branch plus a triple.
            for ds in (true, false)
                @test cutreeDynamicTree(C; maxTreeHeight=100.0, deepSplit=ds,
                                        minModuleSize=2) ==
                      [1, 1, 1, 1, 1, 1, 2, 2, 2, 1]
                @test cutreeDynamicTree(C; maxTreeHeight=nothing, deepSplit=ds,
                                        minModuleSize=2) ==
                      [1, 1, 1, 1, 1, 1, 2, 2, 2, 1]
            end
            # minModuleSize 3 drops the pair-sized branch.
            @test cutreeDynamicTree(C; maxTreeHeight=0.5, deepSplit=true,
                                    minModuleSize=3) == [0, 0, 0, 0, 0, 0, 1, 1, 1, 0]
        end

        @testset "D: single merge, height clamping" begin
            # The only merge is at height 1, so a cut above it clamps to
            # 0.99 * 1 = 0.99, which is *below* it: the pair becomes two
            # singletons and nothing reaches minModuleSize 2. Looks surprising,
            # so it is pinned deliberately.
            @test cutreeDynamicTree(D; maxTreeHeight=0.5, deepSplit=true,
                                    minModuleSize=2) == [0, 0]
            @test cutreeDynamicTree(D; maxTreeHeight=1.5, deepSplit=true,
                                    minModuleSize=2) == [0, 0]
            @test cutreeDynamicTree(D; maxTreeHeight=1.5, deepSplit=false,
                                    minModuleSize=2) == [0, 0]
            @test cutreeDynamicTree(D; maxTreeHeight=nothing, deepSplit=true,
                                    minModuleSize=2) == [0, 0]
        end

        @testset "E: deep split refines further" begin
            # At the top of the tree the single pass finds 5 branches; deep
            # splitting re-splits one of them, so the shallow and deep answers
            # differ in exactly two leaves' module number.
            @test cutreeDynamicTree(E; maxTreeHeight=emax, deepSplit=false,
                                    minModuleSize=2) ==
                  [2, 1, 1, 2, 2, 1, 1, 2, 1, 2, 2, 1]
            @test cutreeDynamicTree(E; maxTreeHeight=emax, deepSplit=true,
                                    minModuleSize=2) ==
                  [3, 1, 1, 2, 2, 1, 1, 2, 1, 2, 3, 1]
            @test cutreeDynamicTree(E; maxTreeHeight=1.5 * emax, deepSplit=true,
                                    minModuleSize=2) ==
                  [3, 1, 1, 2, 2, 1, 1, 2, 1, 2, 3, 1]
            @test cutreeDynamicTree(E; maxTreeHeight=0.5 * emax, deepSplit=true,
                                    minModuleSize=2) ==
                  [5, 2, 1, 3, 4, 2, 1, 3, 1, 4, 5, 1]
            @test cutreeDynamicTree(E; maxTreeHeight=0.25 * emax, deepSplit=true,
                                    minModuleSize=2) ==
                  [0, 0, 1, 0, 2, 0, 0, 0, 1, 2, 0, 1]
            # With minModuleSize 3 the deep pass relabels rather than adds.
            @test cutreeDynamicTree(E; maxTreeHeight=emax, deepSplit=false,
                                    minModuleSize=3) ==
                  [2, 1, 1, 2, 2, 1, 1, 2, 1, 2, 2, 1]
            @test cutreeDynamicTree(E; maxTreeHeight=emax, deepSplit=true,
                                    minModuleSize=3) ==
                  [0, 1, 1, 2, 2, 1, 1, 2, 1, 2, 0, 1]
            @test cutreeDynamicTree(E; maxTreeHeight=0.75 * emax, deepSplit=true,
                                    minModuleSize=3) ==
                  [2, 1, 1, 0, 2, 1, 1, 0, 1, 2, 2, 1]
        end

        @testset "degenerate inputs" begin
            one = HclustResult(Matrix{Int}(undef, 0, 2), Float64[], [1], String[],
                               "complete", nothing)
            @test_throws ArgumentError cutreeDynamicTree(one; maxTreeHeight=5.0,
                                                         deepSplit=true, minModuleSize=2)
            @test_throws ArgumentError cutreeDynamicTree(A; maxTreeHeight=2.5,
                                                         deepSplit=true, minModuleSize=0)
        end

        @testset "deepSplit = 0 means false, as in R" begin
            # R tests `deepSplit == FALSE` and `0 == FALSE` is TRUE there, so a
            # numeric zero switches deep splitting off just as FALSE does.
            for (cut, mcs) in ((1.5, 2), (0.5, 2), (1.5, 3)), hc in (A, C, E)
                @test cutreeDynamicTree(hc; maxTreeHeight=cut, deepSplit=0,
                                        minModuleSize=mcs) ==
                      cutreeDynamicTree(hc; maxTreeHeight=cut, deepSplit=false,
                                        minModuleSize=mcs)
                @test cutreeDynamicTree(hc; maxTreeHeight=cut, deepSplit=4,
                                        minModuleSize=mcs) ==
                      cutreeDynamicTree(hc; maxTreeHeight=cut, deepSplit=true,
                                        minModuleSize=mcs)
            end
        end

        @testset "cutreeDynamic dispatcher" begin
            @test cutreeDynamic(A; cutHeight=1.5, minClusterSize=2,
                                method="tree") == [1, 1, 2, 2]
            @test cutreeDynamic(A; cutHeight=1.5, minClusterSize=2, method="tree",
                                deepSplit=true) == [1, 1, 2, 2]
            @test cutreeDynamic(A; cutHeight=nothing, minClusterSize=2,
                                method="tree") == [1, 1, 2, 2]
            # charmatch: unique abbreviations of the method names.
            @test cutreeDynamic(A; cutHeight=1.5, minClusterSize=2,
                                method="t") == [1, 1, 2, 2]
            @test (@test_logs (:warn,) cutreeDynamic(A; cutHeight=1.5,
                                                     minClusterSize=2,
                                                     method="hy")) == [1, 1, 2, 2]
            # Ambiguous or unknown abbreviations are errors, as in R.
            @test_throws ArgumentError cutreeDynamic(A; method="")
            @test_throws ArgumentError cutreeDynamic(A; method="zzz")
            # hybrid without distM warns and falls back to tree; WGCNA's callers
            # depend on that fallback rather than on an error.
            @test (@test_logs (:warn,) cutreeDynamic(A; cutHeight=1.5,
                                                     minClusterSize=2,
                                                     method="hybrid")) == [1, 1, 2, 2]
            # hybrid with a distance matrix now runs for real, and the two
            # matrices below are the ones R was asked about, so the expectations
            # are R's rather than a guess. A zero matrix has zero core scatter,
            # which passes the compactness test, so both pairs survive as
            # modules; a large off-diagonal distance fails it and nothing does.
            @test cutreeDynamic(A; cutHeight=1.5, minClusterSize=2,
                                method="hybrid",
                                distM=zeros(4, 4)) == [1, 1, 2, 2]
            @test cutreeDynamic(A; cutHeight=1.5, minClusterSize=2,
                                method="hybrid",
                                distM=Float64[0 5 5 5; 5 0 5 5; 5 5 0 5;
                                                 5 5 5 0]) ==
                  zeros(Int, 4)
            # A distM of the wrong shape is R's "incorrect dimensions" error.
            @test_throws ArgumentError cutreeDynamic(A; cutHeight=1.5,
                                                     minClusterSize=2,
                                                     method="hybrid",
                                                     distM=ones(3, 3))
        end

        @testset "minClusterSize is a Real, as in R" begin
            # R keeps the argument as a plain number, so a fractional value is
            # legal and lands between the neighbouring integers. Both methods
            # have to accept it, and a truncating port would silently return the
            # labelling for the lower integer instead.
            for meth in ("tree", "hybrid")
                @test cutreeDynamic(A; cutHeight=1.5, minClusterSize=2.5,
                                    method=meth, verbose=0) isa Vector{Int}
                # Integer values keep working through the widened signature.
                @test cutreeDynamic(A; cutHeight=1.5, minClusterSize=2,
                                    method=meth, verbose=0) isa Vector{Int}
            end
            # A negative size is rejected at the argument. R does not check and
            # instead dies much later, inside `if (NaN > maxAbsCoreScatter)`,
            # with "missing value where TRUE/FALSE needed".
            for meth in ("tree", "hybrid")
                @test_throws ArgumentError cutreeDynamic(A; cutHeight=1.5,
                                                         minClusterSize=-1,
                                                         method=meth, verbose=0)
            end
        end

        @testset "external branch splits" begin
            # R reaches a criterion through do.call, so the arguments arrive by
            # name: `tree` always, `dissimMat` only when the criterion asks for
            # distances, and `branch1` is the larger branch. A positional port
            # cannot satisfy any of that, so what is pinned here is the calling
            # convention itself. The labelled results are covered by the oracle
            # corpus below, which fails 21 of its cases if a criterion is forced
            # to refuse and 15 if branch1/branch2 are swapped.
            REFX = joinpath(EQDIR, "ref")
            rawx(f) = readdlm(joinpath(REFX, f * ".csv"), ',', Any; header=true)[1]
            vecx(f) = vec(rawx(f))
            hcx = HclustResult(Int.(Matrix(rawx("hy_lumpy_merge"))),
                               Float64.(vecx("hy_lumpy_height")),
                               Int.(vecx("hy_lumpy_order")), String[], "average",
                               nothing)
            Dx = permutedims(Float64.(Matrix(rawx("hy_lumpy_dist"))))
            # Thresholds that leave R's own gates unable to merge, so a criterion
            # is reached; 3.0 sits inside the observed nearest-pair distances on
            # this fixture, so it really does change the outcome.
            base = (cutHeight=0.30 * maximum(hcx.height), minClusterSize=4,
                    method="hybrid", distM=Dx, verbose=0,
                    maxAbsCoreScatter=1e6, minAbsGap=-1e6, minAbsSplitHeight=-1e6,
                    externalSplitOptions=NamedTuple(), minExternalSplit=(3.0,))

            seen, bigfirst, sametree, samemat = Ref(0), Ref(true), Ref(true), Ref(true)
            kw(; branch1, branch2, tree, dissimMat) =
                (seen[] += 1; bigfirst[] &= length(branch1) >= length(branch2);
                 sametree[] &= tree === hcx; samemat[] &= dissimMat == Dx; 0.0)
            @test cutreeDynamic(hcx; base..., externalBranchSplitFnc=(kw,),
                                externalSplitFncNeedsDistance=(true,)) isa Vector{Int}
            @test seen[] > 0        # the criterion is actually reached
            @test bigfirst[]        # branch1 is the larger branch
            @test sametree[]        # `tree` is injected, and it is the dendrogram
            # By value, not identity: R hands the criterion the caller's own
            # matrix (having already zeroed its diagonal in place), while Julia
            # injects the working copy it built to avoid mutating caller data.
            @test samemat[]

            # Declares no `dissimMat`, so this works only if the distance matrix
            # is withheld exactly as R withholds it. Were it passed anyway, the
            # undeclared keyword would be a MethodError.
            seen[] = 0
            nod(; branch1, branch2, tree) = (seen[] += 1; 0.0)
            @test cutreeDynamic(hcx; base..., externalBranchSplitFnc=(nod,),
                                externalSplitFncNeedsDistance=(false,)) isa Vector{Int}
            @test seen[] > 0

            # The criterion is not inert: a value below the threshold merges and
            # the labelling differs from the same run with no criterion at all.
            merged = cutreeDynamic(hcx; base..., externalBranchSplitFnc=(kw,),
                                   externalSplitFncNeedsDistance=(true,))
            @test merged != cutreeDynamic(hcx; base...)

            # minExternalSplit is mandatory once a criterion is supplied, which is
            # R's "'minExternalBranchSplit' must be given."
            @test_throws ArgumentError cutreeDynamic(hcx; cutHeight=base.cutHeight,
                                                     minClusterSize=4,
                                                     method="hybrid", distM=Dx,
                                                     verbose=0,
                                                     externalBranchSplitFnc=(nod,))

            # Two criteria: R walks them in order and stops at the first that says
            # merge, so the second is never reached. The oracle pins the resulting
            # labels; what only a call trace can pin is the short-circuit itself.
            two = (base..., externalSplitOptions=(NamedTuple(), NamedTuple()),
                   minExternalSplit=(0.05, 0.05))
            tr = String[]
            refusing(; branch1, branch2, tree, dissimMat) = (push!(tr, "r"); 1.0e6)
            merging(; branch1, branch2, tree, dissimMat) = (push!(tr, "m"); -1.0e6)
            # First criterion declines, so the second is reached every time: the
            # trace alternates, and a declining pass is always followed by one.
            empty!(tr)
            cutreeDynamic(hcx; two..., externalBranchSplitFnc=(refusing, merging),
                          externalSplitFncNeedsDistance=(true, true))
            @test !isempty(tr)
            @test first(tr) == "r"
            @test all(==("r"), tr[1:2:end]) && all(==("m"), tr[2:2:end])
            # First criterion merges, so the second is never reached at all: half
            # as many calls, and nothing but the first criterion in the trace.
            empty!(tr)
            cutreeDynamic(hcx; two..., externalBranchSplitFnc=(merging, refusing),
                          externalSplitFncNeedsDistance=(true, true))
            @test !isempty(tr) && all(==("m"), tr)
            # Per-criterion dissimMat: the second criterion takes no matrix, so it
            # must not be given one that it never asked for.
            empty!(tr)
            cutreeDynamic(hcx; two..., externalBranchSplitFnc=(refusing, nod),
                          externalSplitFncNeedsDistance=(true, false))
            @test !isempty(tr) && all(==("r"), tr)

            # R indexes externalSplitOptions per criterion while grafting on the
            # tree, so a short list is a subscript-out-of-bounds in R. Julia says
            # which argument is short instead.
            @test_throws ArgumentError cutreeDynamic(hcx; cutHeight=base.cutHeight,
                minClusterSize=4, method="hybrid", distM=Dx, verbose=0,
                externalBranchSplitFnc=(refusing, refusing),
                minExternalSplit=(0.05, 0.05),
                externalSplitFncNeedsDistance=(true, true))
            @test_throws ArgumentError cutreeDynamic(hcx; cutHeight=base.cutHeight,
                minClusterSize=4, method="hybrid", distM=Dx, verbose=0,
                externalBranchSplitFnc=(refusing, refusing),
                minExternalSplit=(0.05,),
                externalSplitFncNeedsDistance=(true, true))
        end

        @testset "maxDistToLabel is a deprecated maxPamDist" begin
            # R keeps the old spelling as an alias whose assignment is
            # unconditional, so it overwrites maxPamDist rather than being
            # merged with it. All that is pinned here is that forwarding; the
            # labelling power of maxPamDist itself is the oracle corpus's job.
            rawx(f) = readdlm(joinpath(EQDIR, "ref", f * ".csv"), ',', Any; header=true)[1]
            hcx = HclustResult(Int.(Matrix(rawx("hy_lumpy_merge"))),
                               Float64.(vec(rawx("hy_lumpy_height"))),
                               Int.(vec(rawx("hy_lumpy_order"))), String[],
                               "average", nothing)
            Dx = permutedims(Float64.(Matrix(rawx("hy_lumpy_dist"))))
            call(kw) = cutreeDynamic(hcx; cutHeight=0.25 * maximum(hcx.height),
                                     minClusterSize=4, method="hybrid", distM=Dx,
                                     verbose=0, kw...)
            # This cut and cap genuinely disagree, so a mixed call is observable.
            @test length(unique(call((maxPamDist=Inf,)))) == 3
            @test length(unique(call((maxPamDist=0.0,)))) == 4
            for cap in (0.0, 1.0, 5.0, 20.0, Inf)
                @test call((maxDistToLabel=cap,)) == call((maxPamDist=cap,))
            end
            # The deprecated name wins when both are given, in either order.
            @test call((maxDistToLabel=0.0, maxPamDist=Inf,)) ==
                  call((maxPamDist=0.0,))
            @test call((maxDistToLabel=Inf, maxPamDist=0.0,)) ==
                  call((maxPamDist=Inf,))
            # It is a warning, not a hard error, and it reaches the tree method too
            # (where R ignores the value).
            @test_logs (:warn, r"maxDistToLabel is deprecated"m) call((maxDistToLabel=1.0,))
            @test cutreeDynamic(hcx; cutHeight=0.25 * maximum(hcx.height),
                                minClusterSize=4, method="tree", verbose=0,
                                maxDistToLabel=1.0) isa Vector{Int}
        end

        @testset "malformed distM" begin
            # Wrong shape is R's "distM has incorrect dimensions."
            h4 = HclustResult([1 2; 1 3; 1 4], [1.0, 2.0, 3.0], [1, 2, 3, 4],
                              String[], "average", nothing)
            for bad in (ones(3, 3), ones(2, 3), ones(1, 4), zeros(5, 4))
                @test_throws ArgumentError cutreeDynamic(h4; cutHeight=1.5,
                    minClusterSize=2, method="hybrid", distM=bad, verbose=0)
            end

            # R does not validate the values of distM: a stray NA or a negative
            # entry is used as-is and only fails if it actually reaches a core
            # scatter. R's own example, one NA in hy_lumpy's matrix, still labels
            # normally, so a blanket "no NaN" check would be wrong here.
            rawx(f) = readdlm(joinpath(EQDIR, "ref", f * ".csv"), ',', Any; header=true)[1]
            hcx = HclustResult(Int.(Matrix(rawx("hy_lumpy_merge"))),
                               Float64.(vec(rawx("hy_lumpy_height"))),
                               Int.(vec(rawx("hy_lumpy_order"))), String[],
                               "average", nothing)
            Dx = permutedims(Float64.(Matrix(rawx("hy_lumpy_dist"))))
            gates = (minClusterSize=4, method="hybrid", verbose=0,
                     maxAbsCoreScatter=1e6, minAbsGap=-1e6,
                     minAbsSplitHeight=-1e6)
            naive(m) = cutreeDynamic(hcx; cutHeight=0.30 * maximum(hcx.height),
                                     distM=m, gates...)
            @test naive(Dx) isa Vector{Int}                    # baseline
            Dna = copy(Dx); Dna[3, 7] = NaN
            @test naive(Dna) == naive(Dx)                      # R: unchanged
            Dneg = copy(Dx); Dneg[3, 7] = -1.0
            @test naive(Dneg) isa Vector{Int}                  # R: unchanged
            # An all-NA matrix does reach a core scatter, and R then dies with
            # "missing value where TRUE/FALSE needed". Julia's `NaN > x` is
            # quietly false instead, so unguarded that input returned an all-zero
            # labelling -- a wrong answer wearing a plausible shape.
            @test_throws ArgumentError naive(fill(NaN, size(Dx)))
            # A single Inf or -Inf is not the same thing, though: it makes the
            # core scatter infinite rather than missing, R compares it happily,
            # and the labelling is unchanged. Only a missing core scatter fails.
            for v in (Inf, -Inf)
                Dinf = copy(Dx); Dinf[3, 7] = v
                @test naive(Dinf) == naive(Dx)
            end
        end

        @testset "label vectors are well formed" begin
            for hc in (A, C, D, E), cut in (0.25, 0.5, 1.0), mcs in (2, 3),
                ds in (true, false)
                lbl = cutreeDynamicTree(hc; maxTreeHeight=cut * maximum(hc.height),
                                        deepSplit=ds, minModuleSize=mcs)
                @test length(lbl) == length(hc.order)
                @test all(>=(0), lbl)
                used = sort(unique(lbl))
                # Module numbers are consecutive with no gaps. 0 marks a leaf
                # in no module, so it is present only when something is
                # unassigned; otherwise the labels run 1:k.
                @test used == collect(0:(length(used) - 1)) ||
                      used == collect(1:length(used))
            end
        end
    
    @testset "R oracle equivalence (cutreeDynamicTree / cutreeDynamic)" begin
        # The 792-case corpus in test/equivalence/ref, generated by R's
        # dynamicTreeCut by test/equivalence/generate_treecut.R. The manifest
        # records the exact cut height R used, so the comparison never has to
        # re-derive it or depend on float formatting agreeing between R and
        # Julia.
        #
        #   kind "tree" -> cutreeDynamicTree directly
        #   kind "disp" -> cutreeDynamic(method = "tree") through the
        #                  dispatcher, whose own deepSplit default is FALSE
        REFD = joinpath(EQDIR, "ref")
        unq(s) = replace(s, '"' => "")
        rawcols(f) = readdlm(joinpath(REFD, f * ".csv"), ',', Any; header=true)[1]
        vec1(f) = vec(rawcols(f))
        nmod(v) = length(setdiff(Set(v), 0))

        TREECUT_TREES = Dict{String,HclustResult}()
        tctree(nm) = get!(TREECUT_TREES, nm) do
            HclustResult(Int.(Matrix(rawcols("$(nm)_merge"))),
                         Float64.(vec1("$(nm)_height")),
                         Int.(vec1("$(nm)_order")), String[], "average", nothing)
        end

        mbody, mfh = readdlm(joinpath(REFD, "treecut_manifest.csv"), ',', String;
                             header=true)
        mhdr = [unq(String(x)) for x in vec(mfh)]
        rows = [Dict{String,String}(mhdr[j] => unq(String(mbody[i, j]))
                                   for j in eachindex(mhdr))
                for i in axes(mbody, 1)]

        npass = Dict{String,Int}("tree" => 0, "disp" => 0)
        groups_with_module = Set{String}()
        multi = Set{String}()

        for row in rows
            nm, kind = row["fixture"], row["kind"]
            # Recorded as a plain number, matching R: integral values keep
            # the integer path, fractional ones exercise the float gates.
            mcsv = parse(Float64, row["minModuleSize"])
            mcs = isinteger(mcsv) ? Int(mcsv) : mcsv
            cutstr = row["cutHeight"]
            cut = cutstr == "NA" ? nothing : parse(Float64, cutstr)
            dsint = parse(Int, row["deepSplit"])
            dslogical = parse(Int, row["deepSplitIsLogical"]) == 1
            file = row["file"]

            hc = tctree(nm)
            got = if kind == "tree"
                ds = dslogical ? (dsint == 1) : dsint
                WGCNA.cutree_dynamic_tree(hc, cut, ds, mcs)
            else
                WGCNA.cutreeDynamic(hc; cutHeight=cut, minClusterSize=mcs,
                                    method="tree")
            end
            want = Int.(vec1(replace(file, ".csv" => "")))

            @testset "$file" begin
                @test size(got) == size(want)
                @test got == want
            end
            got == want && (npass[kind] += 1)
            nmod(want) > 0 && push!(groups_with_module,
                                     string(nm, "/", kind, "/mcs", mcs))
            nmod(want) > 1 && push!(multi, string(nm, "/", kind))
        end

        @info "checked $(npass["tree"] + npass["disp"]) dynamicTreeCut oracle cases"

        # Guard the corpus itself. Without these floors a regeneration that
        # silently produced all-zero labels would still pass every equality
        # test while exercising none of the algorithm, and a future edit that
        # shrank the corpus would go unnoticed.
        @test npass["tree"] == 696
        @test npass["disp"] == 144
        @test length(groups_with_module) >= 30
        @test length(multi) >= 10
    end
    end

            # External branch-split criteria, mirroring the R generator. R
            # dispatches on argument *names* via do.call, so these take keyword
            # arguments: `tree` always, `dissimMat` only when the criterion wants
            # distances, plus `branch1` (the larger branch) and `branch2`. The
            # second deliberately omits `dissimMat`, so it only works if the
            # distance matrix is withheld exactly as R withholds it.
            ext_nearest(; branch1, branch2, tree, dissimMat) = minimum(dissimMat[branch1, branch2])
            ext_wide(; branch1, branch2, tree) = length(branch1) + length(branch2)
            EXT_FNC = Dict("nearest" => ext_nearest, "wide" => ext_wide)

    @testset "R oracle equivalence (cutreeHybrid)" begin
        REFD = joinpath(EQDIR, "ref")
        rawcols(f) = readdlm(joinpath(REFD, f * ".csv"), ',', Any; header=true)[1]
        vec1(f) = vec(rawcols(f))
        mat2(f) = Int.(Matrix(rawcols(f)))
        dmat(f) = Float64.(Matrix(rawcols(f)))
        nmod(v) = length(setdiff(Set(v), 0))

        HTREES = Dict{String,HclustResult}()
        HDIST  = Dict{String,Matrix{Float64}}()
        htree(nm) = get!(HTREES, nm) do
            HclustResult(mat2("$(nm)_merge"), Float64.(vec1("$(nm)_height")),
                         Int.(vec1("$(nm)_order")), String[], "average", nothing)
        end
        hdist(nm) = get!(HDIST, nm) do
            dmat("$(nm)_dist")
        end

        mbody, mfh = readdlm(joinpath(REFD, "hybrid_manifest.csv"), ',', String;
                             header=true)
        hdr = [replace(String(x), '"' => "") for x in vec(mfh)]
        rows = [Dict(hdr[j] => replace(String(mbody[i, j]), '"' => "")
                    for j in eachindex(hdr)) for i in axes(mbody, 1)]

        npass, nfail = 0, 0
        nmodc = Dict{Int,Int}()
        for row in rows
            fx = row["fixture"]
            # Recorded as a plain number, matching R: integral values keep
            # the integer path, fractional ones exercise the float gates.
            mcsv = parse(Float64, row["minModuleSize"])
            mcs = isinteger(mcsv) ? Int(mcsv) : mcsv
            auto = parse(Int, row["cutHeightAuto"]) == 1
            cut = auto ? nothing : parse(Float64, row["cutHeight"])
            # deepSplit is stored as the literal R spelling. Hybrid reads the
            # numeric form as a continuous ladder position, so a fractional value
            # must stay fractional rather than being narrowed to an Int.
            dsv = row["deepSplit"]
            ds = dsv == "TRUE" ? true : dsv == "FALSE" ? false : parse(Float64, dsv)
            pam = parse(Int, row["pamStage"]) == 1
            med = parse(Int, row["useMedoids"]) == 1
            prd = parse(Int, row["pamRespectsDendro"]) == 1
            rsc = parse(Int, row["respectSmallClusters"]) == 1
            optf(f) = row[f] == "NA" ? nothing : parse(Float64, row[f])
            # The absolute split-height gate is recorded rather than left to R's
            # default derivation, which is active (refHeight) rather than
            # neutral, so a replay omitting it would merge differently.
            mash_opt = optf("minAbsSplitHeight")
            extfn = row["extFnc"]
            extspec = row["extSpec"]
            extargs = if extspec != ""
                # `name:threshold|name:threshold`; R walks the criteria in order
                # and stops at the first that says merge.
                parts = split(extspec, '|')
                fns = [first(split(p, ':')) for p in parts]
                thrs = [parse(Float64, last(split(p, ':'))) for p in parts]
                (externalBranchSplitFnc=Tuple(EXT_FNC[f] for f in fns),
                 minExternalSplit=Tuple(thrs),
                 externalSplitFncNeedsDistance=Tuple(f == "nearest" for f in fns),
                 externalSplitOptions=NTuple{length(fns),NamedTuple}(
                     ntuple(_ -> NamedTuple(), length(fns))),
                 assumeSimpleExternalSpecification=false)
            elseif extfn == ""
                ()
            else
                emin = parse(Float64, row["extMin"])
                needs = parse(Int, row["extNeedsDist"]) == 1
                (externalBranchSplitFnc=(EXT_FNC[extfn],), minExternalSplit=(emin,),
                 externalSplitFncNeedsDistance=(needs,),
                 externalSplitOptions=NamedTuple())
            end
            file = row["file"]

            hc = htree(fx); D = hdist(fx)
            got = WGCNA.cutree_hybrid(hc, D; cutHeight=cut, minClusterSize=mcs,
                                     deepSplit=ds, pamStage=pam, useMedoids=med,
                                     pamRespectsDendro=prd, respectSmallClusters=rsc,
                                     maxCoreScatter=optf("maxCoreScatter"),
                                     minGap=optf("minGap"),
                                     minAbsSplitHeight=mash_opt,
                                     extargs...).labels
            want = Int.(vec1(replace(file, ".csv" => "")))

            @testset "$file" begin
                @test size(got) == size(want)
                @test got == want
            end
            if got == want
                npass += 1
            else
                nfail += 1
            end
            k = nmod(want); nmodc[k] = get(nmodc, k, 0) + 1
        end
        @info "checked $(npass + nfail) hybrid oracle cases"
        @test npass + nfail == 1035
        multi = sum(v for (k,v) in nmodc if k > 1)
        @test multi >= 300
        @test nfail == 0
    end

    @testset "module labels and colors (M5)" begin
        # --- normalizeLabels: tie rule and zero handling -------------------
        # R ranks by descending group size and breaks ties by ascending label.
        @test normalizeLabels([1, 1, 2, 2, 3, 3]) == [1, 1, 2, 2, 3, 3]
        @test normalizeLabels([9, 9, 4, 4, 7, 7, 1, 1]) == [4, 4, 2, 2, 3, 3, 1, 1]
        @test normalizeLabels([0, 0, 3, 3, 3, 1, 1]) == [0, 0, 1, 1, 1, 2, 2]
        # keepZero=false ranks the zero group like any other: sizes 3 (label 3),
        # then 2 (labels 0 and 1) with the tie going to the lower label.
        @test normalizeLabels([0, 0, 3, 3, 3, 1, 1]; keepZero=false) == [2, 2, 1, 1, 1, 3, 3]
        @test normalizeLabels([5, 5, 5, 2, 2, 9]) == [1, 1, 1, 2, 2, 3]
        @test normalizeLabels(Int[]) == Int[]

        # --- labels2colors -------------------------------------------------
        @test labels2colors([0, 1, 1, 2, 2, 2, 3])[1] == "grey"
        @test labels2colors([0, 1, 1, 2, 2, 2, 3])[2] == "turquoise"
        @test labels2colors([0, 1, 1, 2, 2, 2, 3])[4] == "blue"
        # Character labels share one factor code.
        @test labels2colors(["a", "b", "a", "c", "b"]) ==
              ["turquoise", "blue", "turquoise", "brown", "blue"]
        # NA takes naColor, distinct from the zero/grey default.
        @test labels2colors([1.0, NaN, 2.0]; naColor="white") ==
              ["turquoise", "white", "blue"]
        # Shape is preserved.
        @test size(labels2colors(reshape([1, 2, 2, 0, 1, 3], 2, 3))) == (2, 3)
        # More labels than palette entries repeats with ".1" suffixes.
        c436 = labels2colors(collect(1:436))
        @test c436[435] == standardColors()[435]
        @test c436[436] == standardColors()[1] * ".1"

        # --- standardColors / prefix ---------------------------------------
        @test length(standardColors()) == 435
        @test standardColors(3) == ["turquoise", "blue", "brown"]
        @test_throws ArgumentError standardColors(436)
        @test moduleColor_getMEprefix() == "ME"

        # --- oracle cases ---------------------------------------------------
        if EQDATA
            lab_cases = [
                ("simple",   [0, 1, 1, 2, 2, 2, 3]),
                ("ties",     [1, 1, 2, 2, 3, 3]),
                ("ties4",    [9, 9, 4, 4, 7, 7, 1, 1]),
                ("zeros",    [0, 0, 3, 3, 3, 1, 1]),
                ("gaps",     [5, 5, 5, 2, 2, 9]),
                ("negative", [-1, -1, -1, 2, 2, 2, 2]),
                ("single",   [7, 7, 7, 7]),
                ("allzero",  [0, 0, 0]),
            ]
            nchecked = 0
            for (nm, lab) in lab_cases, (suffix, keep) in (("keep", true), ("nokeep", false))
                key = "normlabels_$(nm)_$(suffix)"
                r = EquivHarness.check_strings(() -> normalizeLabels(lab; keepZero=keep), key)
                r === nothing && continue
                @testset "$key" begin
                    @test r[1] == 0
                end
                nchecked += 1
            end

            color_cases = [
                ("colors_simple",           () -> labels2colors([0, 1, 1, 2, 2, 2, 3])),
                ("colors_zeroIsGrey_false", () -> labels2colors([1, 1, 2, 2, 2]; zeroIsGrey=false)),
                ("colors_overflow",         () -> labels2colors(collect(1:436))),
                ("colors_overflow_gap",     () -> labels2colors([1, 2, 500])),
                ("colors_na",               () -> labels2colors([1.0, NaN, 2.0, 0.0])),
                ("colors_na_custom",        () -> labels2colors([1.0, NaN, 2.0]; naColor="white")),
                ("colors_char",             () -> labels2colors(["a", "b", "a", "c", "b"])),
                ("colors_palette",          () -> labels2colors([1, 2, 3, 0]; colorSeq=["red", "green", "blue"])),
                ("colors_matrix_dim",       () -> vec(labels2colors(reshape([1, 2, 2, 0, 1, 3], 2, 3)))),
            ]
            for (key, f) in color_cases
                r = EquivHarness.check_strings(f, key)
                r === nothing && continue
                @testset "$key" begin
                    @test r[1] == 0
                end
                nchecked += 1
            end

            # moduleNumber / cutreeStatic on the shared R-published dissimilarity.
            inpath = joinpath(EquivHarness.REFDIR, "dense_linkage_input.csv")
            if isfile(inpath)
                hc = hclust(EquivHarness.readmat(inpath); method="average")
                hs = sort(unique(hc.height))
                idx = max.(1, floor.(Int, length(hs) .* [0.5, 0.7, 0.9]))
                hcuts = hs[idx]
                for hi in 1:3, ms in (1, 2, 3)
                    base = "h$(hi)_ms$(ms)"
                    for (pfx, g) in (("modnum", () -> moduleNumber(hc; cutHeight=hcuts[hi], minSize=ms)),
                                     ("cutreestatic", () -> cutreeStatic(hc; cutHeight=hcuts[hi], minSize=ms)),
                                     ("cutreecolor", () -> cutreeStaticColor(hc; cutHeight=hcuts[hi], minSize=ms)))
                        r = EquivHarness.check_strings(g, "$(pfx)_$(base)")
                        r === nothing && continue
                        @testset "$(pfx)_$(base)" begin
                            @test r[1] == 0
                        end
                        nchecked += 1
                    end
                end
            end
            @info "checked $nchecked modulecolor oracle cases"
        end
    end

    @testset "R oracle equivalence (moduleEigengenes)" begin
        if !EQDATA
            @info "skipping moduleEigengenes equivalence tests: run generate_moduleeigengenes.R first"
        else
            include(joinpath(EQDIR, "compare_moduleeigengenes.jl"))
        end
    end

    @testset "R oracle equivalence (multidata)" begin
        if !EQDATA
            @info "skipping multidata equivalence tests: run generate_multidata.R first"
        else
            include(joinpath(EQDIR, "compare_multidata.jl"))
        end
    end

    @testset "R oracle equivalence (removeGrey/orderMEs)" begin
        if !EQDATA
            @info "skipping removeGrey/orderMEs equivalence tests"
        else
            include(joinpath(EQDIR, "compare_removegrey_orderme.jl"))
        end
    end

    @testset "R oracle equivalence (matchLabels/overlapTable)" begin
        if !EQDATA
            @info "skipping matchLabels/overlapTable equivalence tests"
        else
            include(joinpath(EQDIR, "compare_matchlabels.jl"))
        end
    end

    @testset "R oracle equivalence (consensusME)" begin
        if !EQDATA
            @info "skipping consensusME equivalence tests"
        else
            include(joinpath(EQDIR, "compare_consensusme.jl"))
        end
    end

    @testset "R oracle equivalence (branchsplit)" begin
        if !EQDATA
            @info "skipping branchsplit equivalence tests"
        else
            include(joinpath(EQDIR, "compare_branchsplit.jl"))
        end
    end

    @testset "R oracle equivalence (corAndPvalue)" begin
        if !EQDATA
            @info "skipping corAndPvalue equivalence tests"
        else
            include(joinpath(EQDIR, "compare_corandpvalue.jl"))
        end
    end

    @testset "R oracle equivalence (M8 connectivity)" begin
        if !EQDATA
            @info "skipping M8 equivalence tests"
        else
            include(joinpath(EQDIR, "compare_m8.jl"))
        end
    end

end
