#!/usr/bin/env Rscript
# Network export: returned tables and the exact bytes of the files.
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "refio.R"))
set.seed(61)
p <- 9; A <- cor(matrix(rnorm(12 * p), 12, p))
A[2, 5] <- A[5, 2] <- NA; A[1, 3] <- A[3, 1] <- 0.5; A[4, 6] <- A[6, 4] <- -0.5; A[7, 8] <- A[8, 7] <- 1e-4
A[1, 9] <- A[9, 1] <- 1.25e-7; A[2, 9] <- A[9, 2] <- 1
nm <- paste0("p", 1:p); dimnames(A) <- list(nm, nm)
put("input", "A", A); put("input", "names", nm)
tab <- cbind(rev(nm), paste0("GENE", p:1)); put("input", "table", tab)
f <- tempfile(); g <- tempfile()
vis <- function(case, ...) {
  r <- exportNetworkToVisANT(A, file = f, ...)
  put(case, "from", r$from); put(case, "to", r$to); put(case, "weight", as.numeric(r$weight))
  put(case, "file", readLines(f))
}
vis("vis", threshold = 0.2); vis("vis.low", threshold = 0); vis("vis.unw", threshold = 0.2, weighted = FALSE)
vis("vis.max", threshold = 0.1, maxNConnections = 6); vis("vis.tie", threshold = 0.1, maxNConnections = 3)
vis("vis.gene", threshold = 0.2, probeToGene = tab)
at <- (1:p) / 3
cyt <- function(case, ...) {
  r <- exportNetworkToCytoscape(A, edgeFile = f, nodeFile = g, ...)
  put(case, "fromNode", r$edgeData$fromNode); put(case, "toNode", r$edgeData$toNode)
  put(case, "weight", as.numeric(r$edgeData$weight)); put(case, "nodeName", r$nodeData$nodeName)
  put(case, "edgeFile", gsub("\t", " ", readLines(f))); put(case, "nodeFile", gsub("\t", " ", readLines(g)))
}
cyt("cyt", threshold = 0.3); cyt("cyt.low", threshold = 0)
cyt("cyt.alt", threshold = 0.3, altNodeNames = toupper(nm), nodeAttr = at)
cyt("cyt.attr", threshold = 0.3, nodeAttr = data.frame(u = at, v = letters[1:p]), includeColNames = FALSE)
cyt("cyt.unw", threshold = 0.6, weighted = FALSE)
finish("export")
