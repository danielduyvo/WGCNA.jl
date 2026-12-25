# Three data sets shared by the generate_consensus*.R scripts. Values are multiples of 1/1024, which print short.
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "refio.R"))
wd <- tempfile("cons"); dir.create(wd); setwd(wd)
set.seed(31); p <- 300; grid10 <- function(x) round(x * 1024) / 1024
mod <- rep(c(1:8, 0), c(45, 40, 38, 32, 30, 28, 25, 22, 40)); load <- runif(p, 0.35, 1) * sample(c(1, 1, 1, 1, 1, -1), p, TRUE)
mk <- function(n, lost = integer(0)) {
  E <- matrix(rnorm(n * 8), n, 8); E[, 2] <- E[, 1] + rnorm(n, sd = 0.5); E[, 5] <- E[, 4] + rnorm(n, sd = 0.8)
  x <- sapply(1:p, function(j) rnorm(n, sd = 0.7) + if (mod[j] == 0 || mod[j] %in% lost) 0 else load[j] * E[, mod[j]])
  dimnames(x) <- list(paste0("s", 1:n), paste0("g", 1:p)); grid10(x) }
X <- list(a = mk(26), b = mk(19), c = mk(22, 8)); D <- list2multiData(X)
XB <- X; XB$a[sample(length(XB$a), 100)] <- NA; XB$b[, c(3, 100, 101)] <- NA; XB$c[1:18, 200] <- NA; XB$a[c(6, 17), 1:220] <- NA; DB <- list2multiData(XB)
WT <- lapply(X, function(x) grid10(matrix(runif(length(x), 0.3, 1), nrow(x)))); DW <- list2multiData(WT)
sl <- matrix(sample(1:6, p * 8, TRUE), p, 8); sl[, 1:6] <- mod; for (j in 1:6) { k <- sample(p, 80); sl[k, j] <- sample(0:8, 80, TRUE) }
co <- function(...) newConsensusOptions(...); tr <- function(o, i, ...) newConsensusTree(o, i, ...)
pick <- function(v) v[[sample(length(v), 1)]]
# R's simpleConsensusCalculation fails with useMean=TRUE: it passes the list of sets as one set. This does what was meant.
f <- get(".consensusCalculation.base.FromList", asNamespace("WGCNA")); b <- deparse(f)
stopifnot(sum(grepl("pmean(dataList, setWeights)", b, fixed = TRUE)) == 1)
f2 <- eval(parse(text = sub("pmean(dataList, setWeights)", "pmean.fromList(dataList, setWeights)", b, fixed = TRUE))); environment(f2) <- environment(f)
assignInNamespace(".consensusCalculation.base.FromList", f2, "WGCNA")
