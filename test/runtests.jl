using WGCNA
using Test
using Random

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

    @testset "cor / bicor vs R oracle" begin
        eqdir = joinpath(@__DIR__, "equivalence")
        datadir = joinpath(eqdir, "data")
        refdir = joinpath(eqdir, "ref")
        if !isdir(datadir)
            @info "skipping equivalence tests: run generate_fixtures.R first"
        else
            using DelimitedFiles
            function readmat(path)
                raw, _ = readdlm(path, ',', Any, header = true)
                M = Matrix{Float64}(undef, size(raw, 1), size(raw, 2))
                cell(x) = x === missing ? NaN :
                          x isa AbstractString ? (x == "NA" ? NaN : parse(Float64, x)) : Float64(x)
                for j in 1:size(raw, 2), i in 1:size(raw, 1)
                    M[i, j] = cell(raw[i, j])
                end
                M
            end
            ops = [
                ("cor",          X -> cor(X; use = "pairwise.complete.obs"),   "cor"),
                ("cor_all",      X -> cor(X; use = "all.obs"),                 "cor_all"),
                ("bicor",        X -> bicor(X; use = "pairwise.complete.obs"), "bicor"),
                ("bicor_mpo05",  X -> bicor(X; use = "pairwise.complete.obs", maxPOutliers = 0.05), "bicor_mpo05"),
            ]
            TOL = 1e-10
            for fx in ["dense", "na", "zerovar", "outliers", "tiny", "wide"]
                datpath = joinpath(datadir, "$(fx).csv")
                isfile(datpath) || continue
                X = readmat(datpath)
                for (opname, f, refname) in ops
                    refpath = joinpath(refdir, "$(fx)_$(refname).csv")
                    isfile(refpath) || continue
                    A = f(X)
                    B = readmat(refpath)
                    maxrel = 0.0
                    nanmm = 0
                    for i in axes(A, 1), j in axes(A, 2)
                        a, b = A[i, j], B[i, j]
                        if isnan(a) && isnan(b)
                            continue
                        elseif isnan(a) != isnan(b)
                            nanmm += 1
                        else
                            d = abs(a - b)
                            denom = max(abs(a), abs(b))
                            denom > 0 && (maxrel = max(maxrel, d / denom))
                        end
                    end
                    @test nanmm == 0
                    @test maxrel <= TOL
                end
            end
        end
    end
end
