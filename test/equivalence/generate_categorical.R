#!/usr/bin/env Rscript
# Categorical variables and gene list enrichment.
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "refio.R"))
invisible(Sys.setlocale("LC_COLLATE", "C")); options(stringsAsFactors = FALSE)
inp <- function(k, x) { put("in", k, x); invisible(x) }
bin <- function(k, r) { put("bin", paste0(k, "/null"), as.numeric(is.null(r))); if (is.null(r)) return(); put("bin", paste0(k, "/v"), matrix(as.numeric(r), nrow(r))); put("bin", paste0(k, "/names"), colnames(r)); l <- attr(r, "includedLevels"); if (!is.null(l)) put("bin", paste0(k, "/levels"), unname(l)) }
set.seed(31); n <- 40
v <- list(abc = sample(c("a", "b", "c", "Dd"), n, TRUE), rare = c(rep("x", 30), rep("y", 8), "z", "w"), two = rep(c("u", "v"), 20), num = sample(c(0.5, 10, 2), n, TRUE), one = rep("q", n), na = sample(c("a", "b", NA), n, TRUE))
for (k in names(v)) inp(k, v[[k]])
## random settings; those on which R stops are skipped and counted
bv <- get("binarizeCategoricalVariable", asNamespace("WGCNA")); skipped <- 0; count <- 0; spec <- c()
while (count < 90) {
  k <- sample(names(v), 1); o <- sample(0:2, 1); ig <- sample(0:1, 1); mc <- sample(c(1, 3, 9, 25), 1); val <- list(c(0, 1), c(-1, 2))[[sample(2, 1)]]; pw <- runif(1) < 0.5; va <- runif(1) < 0.7; dr <- sample(c("none", "binary", "all", "TRUE", "FALSE"), 1); un <- runif(1) < 0.7; sp <- sample(0:2, 1); all <- sample(c("all", "", "rest"), 1)
  r <- tryCatch(bv(v[[k]], levelOrder = list(NULL, c("c", "v", "10", "b"), "nothing")[[o + 1]], ignore = if (ig) c("a", "x") else NULL, minCount = mc, val1 = val[1], val2 = val[2], includePairwise = pw, includeLevelVsAll = va, dropFirstLevelVsAll = if (dr %in% c("TRUE", "FALSE")) as.logical(dr) else dr, dropUninformative = un, namePrefix = c("", "p.", "")[sp + 1], levelSep = if (sp == 2) "_" else NULL, nameForAll = all), error = function(e) "error")
  if (is.character(r)) { skipped <- skipped + 1; next }
  count <- count + 1; spec <- rbind(spec, c(k, o, ig, mc, val, pw, va, dr, un, sp, all)); bin(count, r)
}
put("bin", "spec", spec); stopifnot(skipped < 60)
## tables
D <- data.frame(sex = rep(c("M", "F"), 20), "my group" = v$abc, dose = v$num, age = round(rnorm(n, 50, 9)), const = "k", gone = NA, few = c(1, 2, NA, 1), flag = rep(c(TRUE, FALSE, FALSE, NA), 10), rare = v$rare, half = c(NA, rep(4, n - 1)), check.names = FALSE)
inp("age", D$age)
tb <- function(k, r) { put("tab", paste0(k, "/names"), names(r)); put("tab", paste0(k, "/v"), sapply(r, function(x) if (is.numeric(x)) x else match(x, sort(unique(x))))); l <- attr(r, "includedLevels"); if (!is.null(l)) put("tab", paste0(k, "/levels"), unname(l)) }
B <- function(f) get(paste0("binarizeCategoricalColumns", f), asNamespace("WGCNA"))
ord <- vector("list", ncol(D)); ord[[2]] <- c("c", "a"); ord[[1]] <- "M"
tb("basic", B("")(D)); tb("info", B("")(D, includeLevelInformation = TRUE, includePairwise = TRUE, dropFirstLevelVsAll = FALSE, minCount = 1)); tb("keep", B("")(D, dropUninformative = FALSE, checkNames = TRUE)); tb("order", B("")(D, levelOrder = ord, includePrefix = FALSE, val1 = -1, val2 = 3))
tb("names", B("")(D, convertColumns = c("sex", "age"), minCount = 2)); tb("index", B("")(D, convertColumns = c(2, 3), prefixSep = "_", levelSep = "/")); tb("consider", B("")(D, considerColumns = c("sex", "dose"))); tb("considerindex", B("")(D, considerColumns = 2:4, maxOrdinalLevels = 1)); tb("logical", B("")(D, convertColumns = rep(c(TRUE, FALSE), 5), considerColumns = rep(c(TRUE, TRUE, FALSE, TRUE, TRUE), 2)))
for (f in c("forRegression", "forPlots", "pairwise")) { b <- B(paste0(".", f)); tb(f, b(D)); tb(paste(f, 2), b(D, maxOrdinalLevels = 5, considerColumns = c(1:3, 7:9), levelOrder = ord, val1 = 2, val2 = 5, prefixSep = "-", checkNames = f == "pairwise")) }
tb("dup", B("")(data.frame(a = v$two, a = v$two, check.names = FALSE), checkNames = TRUE, convertColumns = c(TRUE, TRUE)))
tb("miss", B("")(data.frame(a = rep(c(1, 2, 3, NA), 10), b = rep(c(1, 2, 3, 1), 10))))
s <- c("a-b", "1a", ".1a", "", "_x", "if", "TRUE", "a b", "..x", ".", "...", "in", "x.y_z", "\u00e9t", "9", "-a", "NA"); put("misc", "raw", s); put("misc", "made", make.names(s))
## numbers in text
txt <- list(ok = c("1", " 2.5", "NA", "NULL", "-1e3"), bad = c("1", "x", "3", "4", "5"), none = c("NO DATA", "NA", NA, "NA", "NULL"), hex = c("0x1F", "inf", "-Inf", "NaN", "1e"), empty = c("", "1", "2", "3", "4"), odd = c("1d5", "1", "2", "3", "4"), under = c("1_0", "1", "2", "3", "4"), plus = c("+5", ".5", "5.", "1E+2", "007"), flag = c(TRUE, FALSE, NA, TRUE, TRUE), num = 1:5)
for (k in names(txt)) { x <- txt[[k]]; r <- quiet(get("convertNumericColumnsToNumeric", asNamespace("WGCNA"))(data.frame(a = x)))$a; put("num", paste(k, "in"), as.character(ifelse(is.na(x), "missing", x))); put("num", paste(k, "isnum"), as.numeric(is.numeric(r))); if (is.numeric(r)) put("num", paste(k, "v"), r) }
f <- get("factorizeNonNumericColumns", asNamespace("WGCNA"))(D); for (k in c(1, 2, 8, 9)) { put("fac", paste(k, "codes"), as.integer(f[[k]])); put("fac", paste(k, "levels"), levels(f[[k]])) }; put("fac", "is", as.numeric(sapply(f, is.factor)))
fu <- get("convertNumericColumnsToNumeric", asNamespace("WGCNA")); kept <- quiet(fu(data.frame(a = factor(c("30", "4", "4"))), unFactor = FALSE))$a; stopifnot(is.factor(kept)); put("fac", "kept", kept)

## enrichment
data(BrainLists); data(PWLists); pool <- unique(c(BrainLists[, 1], PWLists[, 1])); genes <- c(sample(pool, 1500), paste0("none", 1:200)); mod <- sample(c("grey", "blue", "turquoise", "brown", "background", "red"), 1700, TRUE)
inlist <- BrainLists[BrainLists[, 2] == BrainLists[20000, 2], 1]; mod[genes %in% inlist] <- "blue"; genes <- c(genes, genes[1:40]); mod <- c(mod, sample(c("blue", "red"), 40, TRUE)); inp("genes", genes); inp("mod", mod); inp("modn", mn <- match(mod, c("grey", "blue", "turquoise", "brown", "background", "red")) + 5)
dir <- tempfile(); dir.create(dir); fs <- file.path(dir, c("one.csv", "two.csv", "three.txt")); csv <- list(c("Gene,Set", paste0(genes[1:60], ",", rep(c("alpha", "\"be,\"\"ta\""), 30)), paste0(genes[1], ",alpha")), c("\"\",\"Gene\",\"Set\"", paste0("\"", 1:50, "\",\"", genes[401:450], "\",\"gam\"")), c("delta", genes[mod == "red"][1:25], "", "notthere"))
for (i in 1:3) { writeLines(csv[[i]], fs[i]); inp(paste0("file", i), gsub("|", "!", csv[[i]], fixed = TRUE)) }
enr <- function(k, ..., keep = NULL) { out <- file.path(dir, "out.csv"); r <- quiet(userListEnrichment(genes, ..., nameOut = out)); d <- r$pValues; if (is.null(keep)) keep <- seq_len(nrow(d))
  put("enr", paste(k, "n"), nrow(d)); keep <- keep[keep <= nrow(d)]; put("enr", paste(k, "keep"), keep); put("enr", paste(k, "text"), as.matrix(sapply(d[keep, 1:3], as.character))); put("enr", paste(k, "v"), as.matrix(d[keep, 4:6])); put("enr", paste(k, "ov"), vapply(r$ovGenes[keep], paste, "", collapse = ",")); put("enr", paste(k, "sum"), sum(d$Pvalues))
  put("enr", paste(k, "sig"), matrix(as.character(unlist(lapply(r$sigOverlaps[, 1:3], as.character))), ncol = 3)); put("enr", paste(k, "sigp"), r$sigOverlaps[, 4]); if (file.exists(out)) { put("enr", paste(k, "file"), readLines(out)); unlink(out) } }
enr("files", mod, fs, c("A", "B", "C"), outputGenes = TRUE); enr("raw", mod, fs, c("A", "B", "C"), outputCorrectedPvalues = FALSE, outputGenes = TRUE, minGenesInCategory = 4, omitCategories = c("grey", "red")); enr("numeric", mn, fs[c(1, 3)], c("A", "C"), omitCategories = 6)
some <- seq(1, 12000, 37); enr("brain", mod, useBrainLists = TRUE, useBloodAtlases = TRUE, keep = some); enr("rest", mod, fs[1], "A", useStemCellLists = TRUE, useBrainRegionMarkers = TRUE, useImmunePathwayLists = TRUE, keep = some); enr("pw", mod, usePalazzoloWang = TRUE, keep = some)
enr("rawbrain", mod, useBrainLists = TRUE, outputCorrectedPvalues = FALSE, minGenesInCategory = 12, keep = some)
writeLines(c("Gene,Set", paste0(genes[1:30], ",", sub("__.*", "", BrainLists[1, 2]))), fs[4] <- file.path(dir, "four.csv")); inp("file4", readLines(fs[4])); enr("clash", mod, fs[4], sub(".*__", "", BrainLists[1, 2]), useBrainLists = TRUE, keep = 1:12)
gl <- function(k, r) { put("sets", paste(k, "names"), names(r)); put("sets", paste(k, "genes"), vapply(r, function(x) paste(c(length(x), x[seq(1, length(x), length.out = min(3, length(x)))], x[length(x)]), collapse = ","), "")) }
gl("files", quiet(returnGeneSetsAsList(fs[1:3], c("A", "B", "C")))); gl("subset", quiet(returnGeneSetsAsList(fs[1], "A", useBrainLists = TRUE, geneSubset = genes[1:300]))); gl("all", quiet(returnGeneSetsAsList(useBrainLists = TRUE, useBloodAtlases = TRUE, useStemCellLists = TRUE, useBrainRegionMarkers = TRUE, useImmunePathwayLists = TRUE)))
finish("categorical")
