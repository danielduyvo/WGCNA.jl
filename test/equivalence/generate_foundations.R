#!/usr/bin/env Rscript
# MultiData tools, quantile normalization, rnorm/rexp, modifiedBisquareWeights, small utilities.
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "refio.R"))
for (s in c(1, 42, 12345)) {
  k <- paste0("rng/", s)
  set.seed(s); put(k, "norm", rnorm(400)); put(k, "norm2", rnorm(5, 3, 0.5)); put(k, "exp", rexp(400)); put(k, "exp2", rexp(5, 1/7)); put(k, "after", runif(3))
}
put("qnorm", "p", p <- c(1e-300, 1e-20, 1e-12, 0.01, 0.075, 0.0749999, 0.3, 0.5, 0.925, 0.92500001, 0.999, 1 - 1e-12, 0, 1)); put("qnorm", "q", qnorm(p))
set.seed(5)
nq <- function(k, x) { put(paste0("nq/", k), "x", x); put(paste0("nq/", k), "y", preprocessCore::normalize.quantiles(x)) }
x <- matrix(rnorm(60), 12, 5); nq("plain", x); nq("ties", round(x)); y <- x; y[sample(60, 14)] <- NA; nq("na", y); nq("natie", round(y))
z <- y; z[, 2] <- NA; z[2, 2] <- 1; nq("one", z); nq("tworow", x[1:2, ]); nq("small", cbind(c(5, 2, 3, 4), c(4, 1, 4, NA), c(3, 4, 6, 8)))
# modifiedBisquareWeights
set.seed(6)
x <- matrix(rt(24 * 6, 2), 24, 6); x[3, 1] <- NA; x[, 5] <- c(rep(1, 15), rnorm(9)); x[, 6] <- 2
cv <- cbind(rep(0:1, 12), rnorm(24), 1); g <- rep(c("a", "b", "c"), c(4, 19, 1)); g2 <- rep(1:3, 8)
put("mbw", "x", x); put("mbw", "cv", cv); put("mbw", "g", g); put("mbw", "g2", as.character(g2))
mb <- function(f, ...) { r <- quiet(modifiedBisquareWeights(x, ..., getFactors = TRUE)); put("mbw", paste0(f, "/w"), r$weights); put("mbw", paste0(f, "/f"), r$factors)
  if (!is.null(attr(r$weights, "scaleFactorsToMeetMinWeights"))) { put("mbw", paste0(f, "/cols"), as.numeric(attr(r$weights, "scaledColumnsToMeetMinWeight"))); put("mbw", paste0(f, "/scale"), attr(r$weights, "scaleFactorsToMeetMinWeights")) } }
mb("plain"); mb("mpo", maxPOutliers = 0.2, defaultWeight = 0.3); mb("nofb", pearsonFallback = FALSE)
mb("cv", removedCovariates = cv); mb("const", removedCovariates = cv[, 3]); mb("g", groupsForMinWeightRestriction = g, minWeightInGroups = 0.5)
mb("g2", groupsForMinWeightRestriction = g2, minWeightInGroups = 0.4, maxPropUnderMinWeight = 0.4); mb("gmpo", groupsForMinWeightRestriction = g, minWeightInGroups = 0.3, maxPropUnderMinWeight = 0.25)
x[24, 1:4] <- c(60, -60, 60, 60); put("mbw", "x1", x)      # the one-sample group "c" is an outlier in most columns
mb("one", groupsForMinWeightRestriction = g, minWeightInGroups = 0.5, maxPropUnderMinWeight = 0.5)
# multiData
set.seed(7)
a <- matrix(rnorm(20), 5, 4, dimnames = list(paste0("s", 1:5), c("w", "x", "y", "z"))); b <- matrix(rnorm(12), 3, 4, dimnames = list(NULL, c("z", "w", "q", "x")))
M <- multiData(A = a, B = b); put("md", "a", a); put("md", "b", b)
sets <- function(f, m) for (i in seq_along(m)) { put("md", paste0(f, "/", i), m[[i]]$data); cn <- colnames(m[[i]]$data); if (!is.null(cn)) put("md", paste0(f, "/cn", i), cn) }
sets("subnum", mtd.subset(M, list(c(1, 4), 3:1), c(4, 1))); sets("subname", mtd.subset(M, colIndex = c("x", "w")))
sets("subperm", mtd.subset(M, colIndex = c("x", "w"), permissive = TRUE)); sets("subinv", mtd.subset(M, list(c(1, 4), 2), 2, invert = TRUE))
sets("subinvname", mtd.subset(M, colIndex = c("x", "w"), permissive = TRUE, invert = TRUE)); sets("sublog", mtd.subset(M, colIndex = c(TRUE, FALSE, TRUE, TRUE)))
sets("common", quiet(keepCommonProbes(lapply(M, function(s) list(data = as.data.frame(s$data)))))); sets("common2", quiet(keepCommonProbes(lapply(M, function(s) list(data = as.data.frame(s$data))), orderBy = 2)))
put("md", "simp/mat", as.vector(mtd.simplify(mtd.apply(M, crossprod)))); put("md", "simp/vec", mtd.apply(M, colMeans, mdaSimplify = TRUE)); put("md", "simp/scalar", mtd.apply(M, sum, mdaSimplify = TRUE))
put("md", "rbind", quiet(mtd.rbindSelf(M))); old <- mtd.apply(M, function(x) sum(x) + 100)
put("md", "exist", mtd.apply(M, sum, mdaExistingResults = old, mdaUpdateIndex = 2, mdaSimplify = TRUE)); put("md", "exist1", mtd.apply(M, sum, mdaExistingResults = old[1], mdaSimplify = TRUE))
put("md", "mapply", mtd.mapply(function(x, k, e) sum(x) * k + e, M, c(2, 3), MoreArgs = list(e = 1), mdmaSimplify = TRUE))
cs <- checkSets(list(list(data = a), list(data = b[, 1:3]), list(data = 1:7)), checkStructure = TRUE); put("md", "check", as.numeric(unlist(cs)))
cs <- checkSets(M, useSets = 2); put("md", "check2", as.numeric(unlist(cs))); put("md", "nsets", nSets(M))
D <- array(c(1, NA, 3, 2, 5, NA, 1, NA, 3, 4, 0, NA, 0, NA, 3, 2, 0, NA), c(2, 3, 3)); r <- pminWhich.fromList(lapply(1:3, function(i) D[, , i])); put("pmw", "d", as.vector(D)); put("pmw", "min", r$min); put("pmw", "which", r$which)
# numbers
co <- c(-1, -0.999999, -0.4, 0, 1e-9, 0.3, 0.97, 1, NA); put("num", "cor", co)
for (n in c(2, 3, 4, 10, 500)) { put("num", paste0("fisher/", n), quiet(corPvalueFisher(co, n))); put("num", paste0("fisher1/", n), quiet(corPvalueFisher(co, n, FALSE))); put("num", paste0("student/", n), quiet(corPvalueStudent(co, n))) }
v <- c(3, NA, 1, 4, 1.5); put("num", "v", v); put("num", "stdErr", stdErr(v)); put("num", "nPresent", nPresent(v))
set.seed(8); m <- cbind(rnorm(30) * 10^(-14:15), 1:30, c(NA, 0.5 * (1:29)), rep(c(0.15, 2.25, -1.005), 10), rnorm(30) * rep(c(1e-200, 1e200), 15)); put("num", "m", m); for (d in c(0, 1, 3, 7)) put("num", paste0("signif/", d), signifNumeric(m, d))
s <- crossprod(matrix(1:12 / 7, 3)); put("num", "s", s); put("num", "vec/s", vectorizeMatrix(s)); put("num", "vec/sd", vectorizeMatrix(s, TRUE)); s2 <- s; s2[1, 2] <- s2[1, 2] + 1e-13; put("num", "s2", s2); put("num", "vec/s2", vectorizeMatrix(s2)); s4 <- s / 100; s4[1, 2] <- s4[1, 2] + 4e-15; put("num", "s4", s4); put("num", "vec/s4", vectorizeMatrix(s4)); put("num", "vec/m", vectorizeMatrix(m[1:3, ])); s3 <- s; s3[2, 1] <- NA; put("num", "s3", s3); put("num", "vec/s3", vectorizeMatrix(s3))
put("num", "lt", lowerTri2matrix(1:10)); put("num", "lt2", lowerTri2matrix(1:6, diag = c(9, 8, 7, 6))); put("num", "ltd", lowerTri2matrix(dist(t(s)), diag = 0))
for (w in 1:5) for (t in c(0, 1, 4, 5, 13)) put("num", paste("jobs", t, w, sep = "/"), sapply(allocateJobs(t, w), length))
put("num", "block", c(blockSize(1000, maxMemoryAllocation = 2^20), blockSize(1000, FALSE, 2^20), blockSize(10, maxMemoryAllocation = 2^30), blockSize(77, TRUE, 1e6, 2)))
# imputeByModule
set.seed(9); x <- matrix(rnorm(15 * 60), 15, 60) + outer(rnorm(15), rep(1:4, 15)); x[sample(900, 60)] <- NA; l <- rep(c(1, 2, 3, 0), 15); l[5] <- NA  # modules stay larger than k; see upstream bug 17
put("ibm", "x", x); put("ibm", "l", l); put("ibm", "a", quiet(imputeByModule(x, l))); put("ibm", "b", quiet(imputeByModule(x, l, excludeUnassigned = TRUE, scale = FALSE, k = 3))); put("ibm", "c", quiet(imputeByModule(x, ifelse(is.na(l), NA, c("grey", "red", "blue", "tan")[l + 1]), excludeUnassigned = TRUE)))
put("rm", "n", replaceMissing(c(1, NA, 3))); put("rm", "n9", replaceMissing(c(1, NA, 3), 9)); put("rm", "s", replaceMissing(c("a", NA))); put("rm", "l", as.numeric(replaceMissing(c(TRUE, NA))))
# text
S <- c("abc abc", "a.b", "", "xAbc", "b", "zz top abcdefghij klmnop qrstuv", "naïve éclair über alles forever", "nospacesinthislongstringatall", "1234567890 12345678901234 12345", "123456789 123456789012345 67890", "abcdefgh ijklmnop qrstuvw")
put("txt", "S", S); out <- function(f, ...) put("txt", f, ...)
out("gsub", multiGSub(c("b", "(a)(c)", "^", "\\."), c("<\\0>", "\\2\\1", "#", "\\\\"), S)); out("sub", multiSub(c("b", "a"), c("Q", "\\$"), S)); out("gsubf", multiGSub(c(".", "b"), c("\\1", "b."), S, fixed = TRUE)); out("gsubi", multiGSub("ABC", "-", S, ignore.case = TRUE))
out("grep", as.numeric(multiGrep(c("b", "^$", "a"), S))); out("grepns", as.numeric(multiGrep(c("^b", "^$", "a"), S, sort = FALSE))); out("grepinv", as.numeric(multiGrep(c("b", "zz"), S, invert = TRUE))); out("grepval", multiGrep(c("b", "zz"), S, value = TRUE)); out("grepl", as.numeric(multiGrepl(c("b$", "[0-9]"), S))); out("grepf", as.numeric(multiGrepl(".", S, fixed = TRUE)))
out("short", shortenStrings(S)); out("short2", shortenStrings(S, 16, 8, countEllipsisInLength = TRUE)); out("short3", shortenStrings(S, 12, 2, split = "[ai]", fixed = FALSE, ellipsis = "~")); out("short4", shortenStrings(S, 9, 2, split = character(0))); out("short5", shortenStrings(S, 8, 0, countEllipsisInLength = TRUE)); out("short6", shortenStrings(S, 9, 9)); out("short7", shortenStrings(S, 10, 9))
out("comma", prepComma(S)); out("pz", prependZeros(c(1.5, 10, 0.25))); out("pzi", prependZeros(c(-1L, 100L, 7L))); out("pzs", prependZeros(c("a", "bcd"), 5)); out("pzint", prependZeros.int(c(1.7, -12.2, 300))); out("spaste", spaste("a", 1:3, c(TRUE, FALSE, NA), 0.1 + 0.2, character(0), c(1e5, 123456.789, 1e-7))); out("spastec", spaste(1:3, "x", collapse = "+"))
sl <- list(c("b", "a", "b"), c("c", "a"), c("a", "d", "b", "c")); out("union", multiUnion(sl)); out("inter", multiIntersect(sl[c(1, 3)])); out("union1", multiUnion(sl[1])); 
p <- initProgInd("lead", "trail", quiet = TRUE); p <- updateProgInd(0.299, p, quiet = TRUE); out("prog", p$oldStr)
finish("foundations")
