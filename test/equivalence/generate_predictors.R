#!/usr/bin/env Rscript
# nearestCentroidPredictor and votingLinearPredictor.
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "refio.R"))
set.seed(31)
n <- 33; p <- 45
cl <- sample(c("a", "b", "c"), n, TRUE); k <- match(cl, c("a", "b", "c"))
X <- matrix(rnorm(n * p), n, p); X[, 1:15] <- X[, 1:15] + outer(k, rnorm(15, 0, 0.6))
Xt <- matrix(rnorm(12 * p), 12, p); Xt[, 1:15] <- Xt[, 1:15] + outer(rep(1:3, 4), rep(0.4, 15))
XN <- X; XN[sample(n * p, 40)] <- NA; XtN <- Xt; XtN[sample(12 * p, 10)] <- NA
X0 <- X; X0[, 7] <- 2
w <- runif(n, 0.5, 1.5)
Y <- cbind(X[, 1] + rnorm(n), X[, 2] - X[, 3] + rnorm(n))
for (o in c("X", "Xt", "XN", "XtN", "X0", "cl", "w", "Y")) put("input", o, get(o))
nc <- function(case, x, xt, ..., y = cl) {
  set.seed(12345)
  r <- quiet(nearestCentroidPredictor(x, y, xt, ..., verbose = 0))
  for (f in c("predicted", "predictedTest", "featureSignificance", "selectedFeatures", "centroidProfiles",
              "testSample2centroidSimilarities", "featureValidationWeights", "CVpredicted"))
    if (!is.null(r[[f]])) put(case, f, r[[f]])
}
nc("nc.basic", X, Xt)
nc("nc.notest", X, NULL)
nc("nc.few", X, Xt, nFeatures.hi = 4, nFeatures.lo = 0)
nc("nc.dist", X, Xt, simFnc = "dist")
nc("nc.bicor", X, Xt, assocFnc = "bicor", simFnc = "bicor")
nc("nc.missing", XN, XtN)
nc("nc.const", X0, Xt)
nc("nc.cut", X, Xt, assocCut.hi = 0.2)
nc("nc.cut2", X, Xt, assocCut.hi = 0.25, assocCut.lo = -0.1)
nc("nc.noscale", X, Xt, scaleFeatureMean = FALSE, scaleFeatureVar = FALSE)
nc("nc.nocenter", X, Xt, scaleFeatureMean = FALSE)
nc("nc.novar", X, Xt, scaleFeatureVar = FALSE)
nc("nc.eigen", X, Xt, centroidMethod = "eigensample")
nc("nc.quant", X, Xt, useQuantile = 0.3)
nc("nc.weights", X, Xt, sampleWeights = w, weighFeaturesByAssociation = 1)
nc("nc.simpred", X, Xt, weighSimByPrediction = 2)
nc("nc.cv", X, Xt, CVfold = 5)
nc("nc.loo", X, NULL, CVfold = 100)
nc("nc.cvsimpred", X, Xt, CVfold = 3, weighSimByPrediction = 1)

vp <- function(case, x, y, xt, ...) {
  set.seed(12345)
  r <- quiet(votingLinearPredictor(x, y, xt, ..., verbose = 0))
  for (f in c("predicted", "predictedTest", "weightBase", "CVpredicted")) if (!is.null(r[[f]])) put(case, f, r[[f]])
  if (dim(r$variableImportance)[1] == 1) put(case, "variableImportance", r$variableImportance)
}
y1 <- Y[, 1]
vp("vp.basic", X, y1, NULL)
vp("vp.test", X, y1, Xt)
vp("vp.powers", X, y1, Xt, featureWeightPowers = c(0, 1, 3))
vp("vp.multi", X, Y, Xt, featureWeightPowers = c(1, 2))
vp("vp.keepdims", X, y1, Xt, dropUnusedDimensions = FALSE)
vp("vp.missing", XN, y1, XtN, featureWeightPowers = 2)
vp("vp.const", X0, y1, Xt, featureWeightPowers = 1)
vp("vp.nfeat", X, y1, Xt, nFeatures.hi = 5, featureWeightPowers = 1)
vp("vp.hilo", XN, Y, Xt, nFeatures.hi = 5, nFeatures.lo = 2, featureWeightPowers = 1)
vp("vp.bicor", X, y1, Xt, assocFnc = "bicor", featureWeightPowers = 1)
vp("vp.class", X, cl, Xt, classify = TRUE, featureWeightPowers = 2, CVfold = 4)
vp("vp.cv", X, Y, Xt, CVfold = 5, featureWeightPowers = c(1, 2))
PW <- matrix(runif(2 * p), 2, p); put("input", "PW", PW)
vp("vp.prior", X, y1, Xt, priorWeights = PW, featureWeightPowers = c(1, 2))
vp("vp.weigh", X, y1, Xt, weighByPrediction = 2, featureWeightPowers = 1)
finish("predictors")
