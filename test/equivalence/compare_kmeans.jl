using WGCNA, Test, Logging
isdefined(@__MODULE__, :EquivHarness) || include(joinpath(@__DIR__, "harness.jl"))
using .EquivHarness: loadcases, matches

@testset "projective k-means" begin
    C = loadcases("kmeans")
    I = C["in"]
    int(k) = Int.(vec(I[k]))
    zeroNA(v) = map(x -> isnan(x) ? 0.0 : x, v)
    chk(case, k, got; kw...) = (ok = matches(got, C[case][k]; kw...); ok || println("    in $case $k"); @test ok)
    X1, X2, X3, XN, XB, XM = (I[k] for k in ("X1", "X2", "X3", "XN", "XB", "XM"))

    function pk(k, X; kw...)
        r = projectiveKMeans(X; kw...)
        good = r.clusters .> 0
        chk("pk", "$k/clusters", r.clusters[good])
        chk("pk", "$k/centers", r.centers; rtol=1e-7, atol=1e-9)
        r
    end
    s = (preferredSize=60, nCenters=20)
    pk("basic", X1; s...)
    pk("default", X1; preferredSize=80)
    pk("signed", X1; s..., networkType="signed")
    pk("hybrid", X1; preferredSize=45, nCenters=25, networkType="signed hybrid")
    pk("inf", X1; preferredSize=30, nCenters=14, sizePenaltyPower=Inf)
    pk("tight", X1; preferredSize=16, nCenters=24, sizePenaltyPower=2)
    pk("seed", X3; preferredSize=50, nCenters=30, randomSeed=7)
    pk("many", X3; preferredSize=25, nCenters=60)
    pk("na", XN; s...)
    pk("nazero", XN; s..., imputeMissing=false)
    @test findall(==(0), pk("bad", XB; s..., imputeMissing=false).clusters) == [5, 77]
    # The second has fewer than 20 genes, for which R asks for no centers and fails.
    @test projectiveKMeans(X1; nCenters=1).clusters == ones(240)
    @test projectiveKMeans(X1[:, 1:12]).clusters == ones(12)
    # Stopped early, R merges by the sizes of the previous iteration.
    r = projectiveKMeans(X1; preferredSize=30, nCenters=14, sizePenaltyPower=Inf, maxIterations=1)
    @test sort(unique(r.clusters)) == 1:size(r.centers, 2)
    @test projectiveKMeans(X1; s..., randomSeed=RRNG(54321)).clusters == projectiveKMeans(X1; s...).clusters
    @test_throws ArgumentError projectiveKMeans(X1; nCenters=241)
    @test_throws ArgumentError projectiveKMeans(X1; networkType="no")

    cl = int("cl")
    function sm(k, X, c; kw...)
        before = copy(c)
        r = sizeRestrictedClusterMerge(X, c; kw...)
        chk("sm", "$k/clusters", r.clusters)
        chk("sm", "$k/centers", r.centers; rtol=1e-7, atol=1e-9)
        @test c == before
    end
    sm("basic", X1, cl; maxSize=50)
    sm("signed", X1, cl; maxSize=35, networkType="signed")
    sm("exact", X1, cl; maxSize=40)
    sm("small", X1, cl; maxSize=15)
    sm("na", XN, cl; maxSize=50)
    sm("all", X1, cl; maxSize=239)
    sm("given", X1, cl; clusterSizes=[count(==(i), cl) for i in 1:24], centers=I["ctr"], maxSize=40)
    sm("uneven", X1, int("cu"); maxSize=45)
    @test sizeRestrictedClusterMerge(X1, ones(Int, 240); maxSize=100).clusters == ones(240)     # an error in R
    @test_throws ArgumentError sizeRestrictedClusterMerge(X1, cl .+ 1; maxSize=50)
    @test_throws ArgumentError sizeRestrictedClusterMerge(X1, cl[1:9]; maxSize=50)

    # Pair choice under ties, against R's rule written out: sort everything, take every second entry.
    function byRule(D, fits)
        n = size(D, 1)
        M = copy(D)
        for i in 1:n
            M[i, i] = 10
        end
        for o in sortperm(vec(M))[2:2:(n * (n - 1))]
            jj, ii = divrem(o - 1, n) .+ 1
            fits(ii, jj) && return minmax(ii, jj)
        end
    end
    r = RRNG(5)
    for t in 1:200
        n = 5
        D = zeros(n, n)
        for j in 2:n, i in 1:(j - 1)
            D[i, j] = D[j, i] = floor(4r_runif(r))
        end
        size_ = [floor(3r_runif(r)) for _ in 1:n]
        fits(i, j) = size_[i] + size_[j] <= 2
        @test WGCNA._nearest_pair(D, 1:n, fits) == byRule(D, fits)
    end

    D2, D3, DM = MultiData(a=X1, b=X2), MultiData(a=X1, b=X2, c=X3), MultiData(a=XN, b=XM)
    # A center made of two exactly opposed genes has no preferred sign.
    signsOf(M, ref) = M .* [sum(M[:, j] .* ref[:, j]) < 0 ? -1 : 1 for j in axes(M, 2)]'
    function ck(k, D; anySign=false, kw...)
        r = consensusProjectiveKMeans(D; kw...)
        chk("ck", "$k/clusters", replace(Float64.(r.clusters), 0.0 => NaN))
        chk("ck", "$k/unmerged", r.unmergedClusters)
        for i in 1:length(D)
            chk("ck", "$k/centers$i", r.centers[i]; rtol=1e-7, atol=1e-9)
            u = r.unmergedCenters[i]
            chk("ck", "$k/ucenters$i", anySign ? signsOf(u, C["ck"]["$k/ucenters$i"]) : u; rtol=1e-7, atol=1e-9)
        end
        r
    end
    ck("two", D2; s...)
    ck("three", D3; preferredSize=50, nCenters=24, networkType="signed")
    ck("mean", D3; s..., useMean=true)
    ck("four", MultiData(a=X1, b=X2, c=X3, d=X3[end:-1:1, :]); s...)
    ck("one", MultiData(a=X1); s...)
    ck("default", D2; preferredSize=100, randomSeed=5)
    # Imputation resets R's random stream, so these two agree.
    @test ck("miss", DM; s...).clusters == ck("miss7", DM; s..., randomSeed=7).clusters
    ck("misszero", DM; s..., imputeMissing=false)
    pk("stale", X3[3:12, :]; preferredSize=20, nCenters=12, networkType="signed")
    ck("stale", MultiData(a=X1[1:15, :], b=X2); preferredSize=8, nCenters=20, sizePenaltyPower=2, networkType="signed")
    # Some clusters are full before merging starts, which keeps R from merging later ones.
    for i in 1:18
        nc, ps = I["full$i"]
        ck("full$i", D2; preferredSize=ps, nCenters=Int(nc), randomSeed=i, sizePenaltyPower=1)
    end
    pk("default2", X1; preferredSize=40)
    ck("default2", D2; preferredSize=3000)
    sm("tiny", X1, int("one"); maxSize=1.5)
    ck("badsample", MultiData(a=X1, b=I["XS"]); s..., anySign=true)
    ck("const", MultiData(a=X1, b=I["XC"]); s..., checkData=false, imputeMissing=false)      # constant in one set only
    @test_throws ArgumentError projectiveKMeans(XB; s..., checkData=false, imputeMissing=false)
    for i in 1:60
        r1, r2, size_, k, penalty, signed = C["grid"]["$i/o"]
        kw = (preferredSize=size_, nCenters=Int(k), sizePenaltyPower=penalty, networkType=signed == 1 ? "signed" : "unsigned")
        x = [X[Int(r1):Int(r2), :] for X in (X1, X2, X3)]
        r = i % 3 == 0 ? projectiveKMeans(x[1]; kw...) : i % 3 == 1 ? projectiveKMeans(x[3]; kw...) :
            consensusProjectiveKMeans(MultiData(x[1], x[2]); kw...)
        chk("grid", "$i/c", r.clusters)
        i % 3 == 2 && chk("grid", "$i/u", r.unmergedClusters)
    end
    chk("sm", "order", WGCNA._order_labels_by_size(int("L")))
end
