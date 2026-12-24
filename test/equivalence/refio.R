# Shared by the newer generate_*.R scripts. Writes ref/<family>.tsv, one line per value:
#   case <TAB> field <TAB> n|s <TAB> dims (e.g. 3x4) <TAB> column-major entries, "|" separated
# Numbers carry 17 significant digits. Read back by EquivHarness.loadcases.
suppressWarnings(suppressPackageStartupMessages(library(WGCNA)))
refio.dir <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  file.path(if (length(f)) dirname(normalizePath(f)) else ".", "ref")
})
# WGCNA calls gc() repeatedly inside small helpers; skipping it changes no result.
assignInNamespace("collectGarbage", function() invisible(NULL), "WGCNA")
refio.lines <- character(0)
put <- function(case, field, x) {
  if (is.data.frame(x)) x <- as.matrix(x)
  if (is.factor(x)) x <- as.character(x)
  d <- if (is.null(dim(x))) length(x) else dim(x)
  s <- is.character(x)
  v <- if (s) ifelse(is.na(x), "NA", x) else ifelse(is.na(x), "NA", sprintf("%.17g", as.numeric(x)))
  refio.lines <<- c(refio.lines, paste(case, field, if (s) "s" else "n",
                                       paste(d, collapse = "x"), paste(v, collapse = "|"), sep = "\t"))
}
finish <- function(family) {
  writeLines(refio.lines, file.path(refio.dir, paste0(family, ".tsv")))
  cat(family, length(refio.lines), "fields\n")
}
quiet <- function(e) { r <- NULL; utils::capture.output(r <- suppressWarnings(e)); r }
