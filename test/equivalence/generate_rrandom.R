#!/usr/bin/env Rscript
# R's default stream: runif and sample, including mixed draws from one stream.
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "refio.R"))
for (s in c(0, 1, 12345, 362436069, 2147483647, -5)) {
  k <- paste0("seed", s)
  put(k, "seed", s)
  set.seed(s)
  put(k, "runif", runif(700))              # crosses a state refresh
  put(k, "perm", sample(97))
  put(k, "one", sample.int(1000, 1))
  put(k, "part", sample.int(100000, 50))   # needs two 16-bit chunks
  put(k, "boot", sample.int(64, 200, replace = TRUE))
  put(k, "unit", sample.int(1, 1))
  put(k, "after", runif(3))
}
# Above 1e7 R draws by hashing.
for (n in c(10000001, 3e7)) { set.seed(5); put("big", paste0("a", n), sample(n, 3000)); put("big", paste0("b", n), runif(2)) }
finish("rrandom")
