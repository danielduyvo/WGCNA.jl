using WGCNA, Test
isdefined(@__MODULE__, :EquivHarness) || include(joinpath(@__DIR__, "harness.jl"))
using .EquivHarness: loadcases, matches

@testset "nearestCentroidPredictor and votingLinearPredictor" begin
    C = loadcases("predictors")
    I = C["input"]
    X, Xt, XN, XtN, X0, Y = (I[k] for k in ("X", "Xt", "XN", "XtN", "X0", "Y"))
    cl, w, y1, PW = vec(I["cl"]), vec(I["w"]), I["Y"][:, 1], I["PW"]
    nc = ["nc.basic" => (X, Xt, (;)), "nc.notest" => (X, nothing, (;)),
          "nc.few" => (X, Xt, (nFeatures_hi=4, nFeatures_lo=0)), "nc.dist" => (X, Xt, (simFnc="dist",)),
          "nc.bicor" => (X, Xt, (assocFnc="bicor", simFnc="bicor")), "nc.missing" => (XN, XtN, (;)),
          "nc.const" => (X0, Xt, (;)), "nc.cut" => (X, Xt, (assocCut_hi=0.2,)),
          "nc.cut2" => (X, Xt, (assocCut_hi=0.25, assocCut_lo=-0.1)),
          "nc.noscale" => (X, Xt, (scaleFeatureMean=false, scaleFeatureVar=false)),
          "nc.nocenter" => (X, Xt, (scaleFeatureMean=false,)), "nc.novar" => (X, Xt, (scaleFeatureVar=false,)),
          "nc.eigen" => (X, Xt, (centroidMethod="eigensample",)), "nc.quant" => (X, Xt, (useQuantile=0.3,)),
          "nc.weights" => (X, Xt, (sampleWeights=w, weighFeaturesByAssociation=1)),
          "nc.simpred" => (X, Xt, (weighSimByPrediction=2,)), "nc.cv" => (X, Xt, (CVfold=5,)),
          "nc.loo" => (X, nothing, (CVfold=100,)), "nc.cvsimpred" => (X, Xt, (CVfold=3, weighSimByPrediction=1))]
    vp = ["vp.basic" => (X, y1, nothing, (;)), "vp.test" => (X, y1, Xt, (;)),
          "vp.powers" => (X, y1, Xt, (featureWeightPowers=[0, 1, 3],)),
          "vp.multi" => (X, Y, Xt, (featureWeightPowers=[1, 2],)),
          "vp.keepdims" => (X, y1, Xt, (dropUnusedDimensions=false,)),
          "vp.missing" => (XN, y1, XtN, (featureWeightPowers=2,)),
          "vp.const" => (X0, y1, Xt, (featureWeightPowers=1,)),
          "vp.nfeat" => (X, y1, Xt, (nFeatures_hi=5, featureWeightPowers=1)),
          "vp.hilo" => (XN, Y, Xt, (nFeatures_hi=5, nFeatures_lo=2, featureWeightPowers=1)),
          "vp.bicor" => (X, y1, Xt, (assocFnc="bicor", featureWeightPowers=1)),
          "vp.class" => (X, cl, Xt, (classify=true, featureWeightPowers=2, CVfold=4)),
          "vp.cv" => (X, Y, Xt, (CVfold=5, featureWeightPowers=[1, 2])),
          "vp.prior" => (X, y1, Xt, (priorWeights=PW, featureWeightPowers=[1, 2])),
          "vp.weigh" => (X, y1, Xt, (weighByPrediction=2, featureWeightPowers=1))]
    @test Set(vcat(first.(nc), first.(vp), "input")) == Set(keys(C))
    for (k, (x, xt, kw)) in nc
        r = nearestCentroidPredictor(x, cl; xtest=xt, kw...)
        @testset "$k $f" for f in keys(C[k])
            @test matches(getproperty(r, Symbol(f)), C[k][f]; rtol=1e-8)
        end
    end
    for (k, (x, y, xt, kw)) in vp
        r = votingLinearPredictor(x, y; xtest=xt, kw...)
        @testset "$k $f" for f in keys(C[k])
            f == "variableImportance" || @test size(getproperty(r, Symbol(f))) == size(C[k][f]) || ndims(C[k][f]) == 1
            @test matches(getproperty(r, Symbol(f)), C[k][f]; rtol=1e-8)
        end
    end
end
