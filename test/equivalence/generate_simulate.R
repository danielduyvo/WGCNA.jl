#!/usr/bin/env Rscript
# Simulators, compared draw for draw through R's random stream.
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "refio.R"))
set.seed(11)
nS <- 12
ME <- matrix(rnorm(nS * 5), nS, 5); put("in", "ME", ME)

# x4 is reached at two depths; 6 has a parent but is not reached from the anchors.
cause <- matrix(0, 6, 6); cause[2, 1] <- 0.5; cause[3, 1] <- -0.8; cause[4, 2] <- 0.3; cause[4, 3] <- 1; cause[4, 1] <- 0.2; cause[6, 5] <- 0.7
put("in", "cause", cause)
net <- function(k, ...) { set.seed(5); r <- simulateEigengeneNetwork(...); put("net", paste0(k, "/x"), r$eigengenes); put("net", paste0(k, "/levels"), r$levels); put("net", paste0(k, "/next"), runif(1)) }
net("a", cause, 1, ME[, 1, drop = FALSE])
net("two", cause, c(1, 5), ME[, 1:2], noise = c(0.1, 0.2, 0.3, 0.4, 0.5, 0.6))
net("zero", cause, 1, ME[, 1, drop = FALSE], noise = c(1, 0, 1, 0, 1, 1))     # sd = 0 draws nothing
net("childless", cause, 4, ME[, 1, drop = FALSE])

mod <- function(k, ...) { set.seed(6); r <- simulateModule(ME[, 1], ...); put("module", paste0(k, "/x"), r); put("module", paste0(k, "/kME"), attributes(r)$trueKME); put("module", paste0(k, "/next"), runif(1)) }
mod("a", 20)
mod("near", 20, 15)
mod("signed", 9, 5, signed = TRUE, minCor = 0.5, maxCor = 0.9, corPower = 2.5)
mod("neg", 13, 7, propNegativeCor = 0.45, corPower = 0.5)
mod("allneg", 6, 3, propNegativeCor = 1)
mod("means", 4, 3, geneMeans = 1:7)
mod("one", 1)

layer <- function(k, n, ...) { set.seed(7); r <- simulateSmallLayer(n, nS, ..., verbose = 0); put("layer", paste0(k, "/x"), r); put("layer", paste0(k, "/next"), runif(1)) }
layer("a", 1:80, averageModuleSize = 8, averageExpr = 0.2, moduleSpacing = 2)
layer("rev", 60:1, minCor = 0.4, maxCor = 0.7, corPower = 2, averageModuleSize = 5, averageExpr = 1, moduleSpacing = 1)
layer("frac", 1:70, averageModuleSize = 4, averageExpr = 0.5, moduleSpacing = 1.3)
layer("frac2", 1:71, averageModuleSize = 9, averageExpr = 0.5, moduleSpacing = 1.15)

expr <- function(k, ...) {
  set.seed(8); r <- simulateDatExpr(..., verbose = 0)
  for (f in c("setLabels", "allLabels", "labelOrder", "trueKME", "trueKME.whichMod")) put("expr", paste0(k, "/", f), as.numeric(r[[f]]))
  put("expr", paste0(k, "/datExpr"), r$datExpr); put("expr", paste0(k, "/next"), runif(1))
}
pr <- c(0.2, 0.1, 0.2, 0.05, 0.15)
expr("a", ME[, 1:4], 60, pr)
expr("out", ME[, 1:4], 60, pr, leaveOut = c(1, 3), minCor = c(0.1, 0.2, 0.3, 0.4), maxCor = c(1, 0.9, 0.8, 0.7), signed = TRUE)
expr("layers", ME[, 1:4], 90, pr, nSubmoduleLayers = 2, nScatteredModuleLayers = 2, geneMeans = 1:90 / 10)
expr("quiet", ME[, 1:4], 41, pr, backgroundNoise = 0, corPower = 2, propNegativeCor = 0.2)
expr("full", ME[, 1:4], 30, c(0.3, 0.3, 0.2, 0.1, 0.1))

put("in", "leaveOut", matrix(c(0, 1, 0, 0, 1, 0), 3, 2))
multi <- function(k, ...) {
  set.seed(9); r <- simulateMultiExpr(multiData(A = ME[, 1:3], B = ME[1:9, 3:5]), 50, c(0.3, 0.2, 0.1, 0.1), ..., verbose = 0)
  for (s in 1:2) put("multi", paste0(k, "/x", s), r$multiExpr[[s]]$data)
  for (f in c("setLabels", "allLabels", "labelOrder")) put("multi", paste0(k, "/", f), r[[f]])
}
multi("a"); multi("out", leaveOut = matrix(c(FALSE, TRUE, FALSE, FALSE, TRUE, FALSE), 3, 2), nScatteredModuleLayers = 1)
multi("quiet", backgroundNoise = 0)

five <- function(k, ...) {
  set.seed(10); r <- simulateDatExpr5Modules(..., MEturquoise = ME[, 1], MEblue = ME[, 2], MEbrown = ME[, 3], MEyellow = ME[, 4], MEgreen = ME[, 5])
  put("five", paste0(k, "/x"), r$datExpr); put("five", paste0(k, "/truemodule"), r$truemodule)
}
five("a", nGenes = 100)
five("nobg", nGenes = 60, simulateProportions = c(0.2, 0.2, 0.15, 0.1, 0.05), SDnoise = 2, backgroundCor = FALSE, colorLabels = letters[1:5])
five("bg", nGenes = 50, simulateProportions = c(0.25, 0.15, 0.1, 0.1, 0.1), backgroundCor = TRUE)   # 12.5 and 7.5 round to even
finish("simulate")
