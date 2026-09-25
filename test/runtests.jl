using WGCNA
using Test
using Random
using LinearAlgebra: diag, issymmetric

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
        eqdir = joinpath(@__DIR__, "equivalence")
        if !isdir(joinpath(eqdir, "data"))
            @info "skipping equivalence tests: run generate_fixtures.R first"
        else
            include(joinpath(eqdir, "harness.jl"))
            using .EquivHarness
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
            for fx in ["dense", "na", "zerovar", "outliers", "tiny", "wide"]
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
end
