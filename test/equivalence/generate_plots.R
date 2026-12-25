#!/usr/bin/env Rscript
# Plots. R draws each case into an uncompressed PDF, which is read back as a list of drawn items
# with their positions in points: the whole drawing is the reference, not a few numbers from it.
#   L lines | R rectangle | P polygon | C circle | T text;  then color, fill, width, dash, clip, positions
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "refio.R"))
invisible(Sys.setlocale("LC_COLLATE", "C")); options(stringsAsFactors = FALSE)
W <- asNamespace("WGCNA")
hexcol <- function(a) { v <- as.numeric(a[1:3]); sprintf("#%02X%02X%02X", round(255 * v[1]), round(255 * v[2]), round(255 * v[3])) }
nums <- function(a) as.numeric(a)
readpdf <- function(file) {
  l <- readLines(file, warn = FALSE, encoding = "latin1"); l <- iconv(l, "latin1", "ASCII", sub = "?")
  s <- which(l == "stream"); e <- which(l == "endstream"); out <- character(0); page <- 0
  for (k in seq_along(s)) {
    z <- l[(s[k] + 1):(e[k] - 1)]; if (z[1] != "1 J 1 j q") next
    page <- page + 1; col <- "none"; fil <- "none"; lwd <- 0; dash <- ""; clip <- "all"; path <- NULL; rect <- NULL; curve <- FALSE
    emit <- function(kind, stroke, fill, xy) out <<- c(out, paste(page, kind, if (stroke) col else "none", if (fill) fil else "none", if (stroke) lwd else 0, if (stroke) dash else "", clip, paste(xy, collapse = " "), sep = ";"))
    for (a in z) {
      a <- sub(" +$", "", sub("^ +", "", a)); t <- strsplit(a, " +")[[1]]; n <- length(t); op <- if (n) t[n] else ""
      if (grepl("^Q q", a)) { clip <- if (grepl("re W n$", a)) paste(t[3:6], collapse = " ") else "all" }
      else if (op == "SCN") col <- hexcol(t) else if (op == "scn") fil <- hexcol(t)
      else if (op == "w") lwd <- nums(t[1]) else if (op == "d") dash <- gsub("[][]", "", sub("\\].*", "", a))
      else if (op == "Tj" || grepl("\\) Tj$", a)) {
        m <- regmatches(a, regexec("^/F([0-9]+) 1 Tf ([-0-9.]+) ([-0-9.]+) ([-0-9.]+) ([-0-9.]+) ([-0-9.]+) ([-0-9.]+) Tm \\((.*)\\) Tj$", a))[[1]]; stopifnot(length(m) == 9)
        str <- gsub("\\\\(.)", "\\1", m[9]); if (grepl("[^ ]", str)) out <- c(out, paste(page, "T", fil, m[2], m[3], m[4], clip, paste(m[7], m[8]), gsub(";", ",", gsub("|", "!", str, fixed = TRUE)), sep = ";"))
      }
      else if (op == "re") rect <- nums(t[1:4])
      else if (op %in% c("m", "l") ) { v <- nums(t[1:2]); if (op == "m") { path <- v; curve <- FALSE } else path <- c(path, v) }
      else if (op == "c") { curve <- TRUE; path <- c(path, nums(t[5:6])) }
      else if (op %in% c("S", "B", "f", "f*", "B*")) {
        st <- op != "f" && op != "f*"; fi <- op != "S"
        if (n > 1 && "l" %in% t) { path <- c(nums(t[1:2]), nums(t[4:5])) }
        closed <- "h" %in% t
        if (!is.null(rect)) emit("R", st, fi, rect)
        else if (curve) { x <- path[c(TRUE, FALSE)]; y <- path[c(FALSE, TRUE)]; emit("C", st, fi, c((min(x) + max(x)) / 2, (min(y) + max(y)) / 2, (max(x) - min(x)) / 2)) }
        else if (closed || fi) emit("P", st, fi, path) else emit("L", st, FALSE, path)
        rect <- NULL; path <- NULL; curve <- FALSE
      }
      else if (!op %in% c("J", "j", "M", "BT", "ET", "CS", "cs", "q", "Q", "") && !grepl("sRGB", a)) stop("not understood: ", a)
    }
  }
  out
}
failed <- character(0)
draw <- function(case, expr, width = 7, height = 7) {
  f <- tempfile(fileext = ".pdf"); pdf(f, width = width, height = height, compress = FALSE, useKerning = FALSE, useDingbats = FALSE)
  ok <- TRUE; r <- tryCatch(quiet(expr), error = function(e) { ok <<- FALSE; failed <<- c(failed, paste(case, conditionMessage(e))) }); invisible(dev.off()); if (!ok) return(invisible(NULL))
  ops <- readpdf(f); stopifnot(length(ops) > 0); put("draw", case, ops); invisible(r)
}
inp <- function(k, x) { put("in", k, x); invisible(x) }

## data ------------------------------------------------------------------------------------------
set.seed(71)
n <- 30; X <- matrix(rnorm(n * 24), n, 24); X[, 1:8] <- X[, 1:8] + 1.5 * rnorm(n); X[, 9:16] <- X[, 9:16] + 1.2 * rnorm(n); colnames(X) <- paste0("g", 1:24); inp("X", X)
D <- as.matrix(dist(t(X))); hc <- fastcluster::hclust(as.dist(D), "average"); inp("D", D)
cols <- cbind(module = c(rep("turquoise", 8), rep("blue", 8), rep("grey", 8)), trait = rep(c("red", NA, "darkgreen"), 8), third = rep(c("#123456", "white", "grey60", "black"), 6)); inp("cols", cols)
txt <- cbind(rep(c("alpha", "beta", "gamma", "alpha"), each = 6), c(rep("one", 10), rep("", 4), rep("two", 10)), rep(c("p", "qq", "r"), 8)); inp("txt", txt)
sm <- fastcluster::hclust(dist(X), "average")

## colors ----------------------------------------------------------------------------------------
for (k in c(2, 3, 7, 10, 50)) for (g in c(1, 2.2)) {
  for (f in c("greenBlackRed", "greenWhiteRed", "redWhiteGreen")) put("pal", paste(f, k, g), suppressWarnings(W[[f]](k, g)))
  if (k > 2) put("pal", paste("blueWhiteRed", k, g), blueWhiteRed(k, g))
}
put("pal", "sat", blueWhiteRed(11, endSaturation = 0.4)); put("pal", "ends", blueWhiteRed(6, blueEnd = c(0, 0.2, 0.3), redEnd = c(0.9, 0.1, 0), middle = c(0.5, 0.5, 0.4)))
put("pal", "heat", heat.colors(30)); put("pal", "heat7", heat.colors(7)); put("pal", "terrain", terrain.colors(100)); put("pal", "gray", gray.colors(5)); put("pal", "image", hcl.colors(12, "YlOrRd", rev = TRUE))
nc <- cbind(round(rnorm(12), 2), abs(rnorm(12)), c(NA, 1:11), -(1:12)); nc[3, 1] <- NA; inp("nc", nc)
N <- function(k, ...) put("num", k, as.vector(quiet(numbers2colors(...))))
N("all", nc); N("unsigned", nc, signed = FALSE); N("notcentered", nc, signed = TRUE, centered = FALSE); N("common", nc, commonLim = TRUE); N("lim", nc, lim = c(-1, 5), naColor = "green")
N("limmat", nc, lim = cbind(c(-1, 0, 2, -9), c(1, 3, 12, 0))); N("vec", nc[, 2]); N("three", nc[, 1], colors = c("red", "white", "blue")); N("const", cbind(rep(2, 12), nc[, 1])); N("onesided", nc, signed = FALSE, commonLim = TRUE)

## text ------------------------------------------------------------------------------------------
lab <- c("a short one", "A LONG LABEL IN CAPITALS", "somethingwithoutspaces but then some", "x", "two\nlines of text here", " leading and  double spaces ", "one two three four five six seven eight nine ten")
inp("lab", gsub("\n", "\\n", lab, fixed = TRUE)); esc <- function(x) gsub("\n", "\\n", as.vector(x), fixed = TRUE)
F <- function(k, ...) put("fmt", k, esc(formatLabels(lab, ...)))
F("default"); F("eight", maxCharPerLine = 8); F("lines", maxCharPerLine = 12, maxLines = 2); F("min", maxCharPerLine = 10, minCharPerLine = 6, keepSplitAtEOL = FALSE); F("newsplit", newsplit = "_", maxCharPerLine = 16); F("regex", split = "[ea]", fixed = FALSE, newsplit = "+"); F("cap", capitalMultiplier = 3); F("one", maxLines = 1, ellipsis = "~")
pdf(NULL, 7, 7, useKerning = FALSE); par(mar = c(0, 0, 0, 0)); plot(0, xlim = c(0, 7), ylim = c(0, 7), xaxs = "i", yaxs = "i"); F("width", maxWidth = 1); F("widthlines", maxWidth = 1.2, maxLines = 2, cex = 1.3, font = 2)
s <- c("M", "Wide text, 123", "two\nlines", "-", "é~"); put("fmt", "sw", c(strwidth(s[1:4], units = "inches"), strwidth(s[1:4], units = "inches", cex = 0.66), strwidth(s[1:4], units = "inches", font = 2, cex = 1.7), strheight(s[1:4], units = "inches", cex = 0.9))); invisible(dev.off())

## small additions -------------------------------------------------------------------------------
draw("bars", { barplot(c(3, 5, 2)); W$addErrorBars(c(3, 5, 2), c(0.5, 1, 0.2)) }); draw("barsmat", { m <- matrix(c(1, 2, 3, 4, 5, 6), 2); barplot(m, beside = TRUE); W$addErrorBars(m, m / 5, two.side = TRUE) })
draw("grid", { plot(c(0.5, 7.3), c(-120, 455), xlab = "x", ylab = "y"); addGrid(); addGrid(linesPerTick = 3, horiz = FALSE, vert = TRUE, col = "red", lty = 2) }); draw("grid2", { plot(1:9, (1:9) / 1e5, xlab = "x", ylab = "y"); addGrid(linesPerTick.vert = 1, vert = TRUE) })
draw("tree", plot(hc, xlab = "", sub = "")); draw("tree2", plot(hc, xlab = "x", sub = "s", hang = -1, labels = FALSE, main = "T", cex = 0.6)); draw("tree3", plot(hc, xlab = "", sub = "", hang = 0.02, cex = 1.4), 5, 4)
for (k in 2:9) draw(paste0("treeh", k), plot(fastcluster::hclust(as.dist(D^(k / 3)), "average"), xlab = "", sub = ""))
draw("same", plot(rep(2, 3), c(-7, -7, -7), xlab = "", ylab = ""))
draw("guide", { plot(hc, xlab = "", sub = "", labels = FALSE); addGuideLines(hc, count = 12, hang = 0.1) }); draw("guideall", { plot(hc, xlab = "", sub = "", labels = FALSE); addGuideLines(hc, all = TRUE, col = "blue") }); draw("guidepos", { plot(hc, xlab = "", sub = "", labels = FALSE); addGuideLines(hc, positions = c(1.5, 3, 20.2), hang = 0.5) })
draw("colors", displayColors()); draw("colors2", displayColors(c("red", "blue", "#00FF00")), 4, 3)
px <- c(1, 1.1, 1.1, 2, 5, 5.05, 9, 10, 3); py <- c(1, 1.2, 0.9, 7, 5, 5, 9.9, 0, 3); inp("px", px); inp("py", py); pl <- c("one", "two", "three", "four", "five", "a longer label", "seven", "eight", "nine\nlines")
LP <- function(k, ...) draw(paste0("points", k), { plot(px, py, xlab = "", ylab = ""); r <- labelPoints(px, py, pl, ...); put("lp", paste0(k, "x"), r$x); put("lp", paste0(k, "y"), r$y) })
LP(1); LP(2, cex = 1.5, offs = 0.1); LP(3, protectEdges = FALSE, cex = 1.2, col = "red"); set.seed(5); LP(4, jiggle = 0.1, offs = 0.03)
bx <- c(0, 0.1, 5, 5.2, 10, 10); by <- c(0, 0.02, 0, 0.3, 0, 10); inp("bx", bx); inp("by", by); draw("pointslow", { plot(bx, by, xlab = "", ylab = "", xaxs = "i", yaxs = "i"); labelPoints(bx, by, c("low left corner", "b", "cc", "dd", "low right corner", "top right"), cex = 1.3) })
draw("point1", { plot(1:3, 1:3, xlab = "", ylab = ""); labelPoints(3, 3, "top right corner"); labelPoints(1, 1, "low left") ; labelPoints(2, 2, "mid", protectEdges = FALSE) })

## scatter plots ---------------------------------------------------------------------------------
a <- inp("a", round(rnorm(40), 3)); b <- inp("b", round(0.6 * a + rnorm(40, sd = 0.7), 3)); am <- a; am[c(4, 9)] <- NA; inp("am", am)
S <- function(k, ...) draw(paste0("scatter", k), verboseScatterplot(..., xlab = "x", ylab = "y"))
S(1, a, b); S(2, am, b, abline = TRUE, abline.color = "red", abline.lty = 2, main = "Main", col = c("red", "blue"), pch = 19); S(3, a, b, corFnc = "bicor", corOptions = "maxPOutliers = 0.1", cex = 2, cex.axis = 1, cex.lab = 0.8, cex.main = 1, showPValue = FALSE)
S(4, a, b, sample = c(3, 9, 12, 30), corLabel = NA, main = "only main", pch = 21, bg = 1:4, plotPriority = rep(c(2, 1), 20)); S(5, a, a * 2 + 1, ylim = c(-10, 10), xlim = c(-3, 3)); S(6, a, rep(1:2, 20) * 0 + rep(c(1, -1), 20) , pch = 20, plotPriority = 40:1, col = rainbow(40))
set.seed(8); draw("scatterrandom", put("misc", "sample", verboseScatterplot(a, b, sample = 11, xlab = "x", ylab = "y")))
I <- function(k, ...) draw(paste0("iplot", k), verboseIplot(..., xlab = "x", ylab = "y"))
I(1, a, b, nBinsX = 12, nBinsY = 9); I(2, am, b, nBinsX = 5, nBinsY = 7, abline = TRUE, abline.color = "red", ztransf = function(x) log10(x + 1), gamma = 2, main = "M", showMSE = FALSE); I(3, a, b, xlim = c(-1, 1), ylim = c(-2, 1), nBinsX = 6, nBinsY = 6, corLabel = NA, main = "q", sample = c(1:10, 39)); I(4, a, b)
k <- inp("k", round(rexp(200, 0.1), 2)); SF <- function(id, ...) draw(paste0("sf", id), put("misc", paste0("sf", id), as.matrix(scaleFreePlot(...))))
SF(1, k); SF(2, k, truncated = TRUE, main = "net"); SF(3, k, nBreaks = 6, removeFirst = TRUE, ylim = c(-4, 0)); SF(4, c(k, 500), nBreaks = 15, truncated = TRUE)
mh <- list(k / 10, rnorm(100, 5), 1:7 + 0.5); inp("mh2", mh[[2]]); MH <- function(id, ...) draw(paste0("mh", id), { r <- plotMultiHist(mh, xlab = "x", ylab = "y", ...); put("misc", paste0("mh", id), unlist(r$y)); put("misc", paste0("mhx", id), r$x[[1]]) })
MH(1); MH(2, nBreaks = 20, scaleBy = "max", col = c("red", "blue", "green"), lwd = 1:3); MH(3, nBreaks = 15, scaleBy = "none", lty = c(1, 2, 3), addGrid = TRUE, main = "H"); MH(4, nBreaks = 30, cumulative = TRUE, ylim = c(0, 2))

## bars and boxes --------------------------------------------------------------------------------
g <- inp("g", sample(c("blue", "brown", "red", "yellow"), 60, TRUE)); gs <- inp("gs", round(abs(rnorm(60)) + (g == "red"), 3)); gs[5] <- 9.5; inp("gs", gs); gm <- gs; gm[c(1, 7)] <- NA; inp("gm", gm)
draw("ms1", plotModuleSignificance(gs, g)); draw("ms2", plotModuleSignificance(gm, g, main = "M", ylab = "GS", ylim = c(0, 4))); draw("ms3", plotModuleSignificance(gs, g, boxplot = TRUE)); draw("ms4", plotModuleSignificance(gs[g == "red"], g[g == "red"]))
B <- function(k, ...) draw(paste0("box", k), { r <- verboseBoxplot(..., xlab = "g", ylab = "x"); put("misc", paste0("box", k), c(r$stats, r$conf, r$n, r$out, r$group)) })
B(1, gs, g); B(2, gm, g, notch = FALSE, varwidth = FALSE, main = "Box", col = c("red", "blue", "tan", "cyan"), cex.axis = 1); B(3, gs, factor(g, levels = c("yellow", "red", "blue", "brown")), addScatterplot = TRUE, pt.col = c("red", "black"), ylim = c(-1, 10))
V <- function(k, ...) draw(paste0("bar", k), { r <- verboseBarplot(..., xlab = "g", ylab = "x"); put("misc", paste0("bar", k), c(r, attr(r, "height"), attr(r, "stdErr"))) })
V(1, gs, g); V(2, gm, g, AnovaTest = TRUE, main = "Bars", color = c("red", "blue"), addCellCounts = TRUE, two.sided = FALSE, numberStandardErrors = 1.96); V(3, gs, g, addScatterplot = TRUE, pt.cex = 1.1, pch = 21, jitter = 0.4); V(4, gs, g, addScatterplot = TRUE, adjustYLim = FALSE, KruskalTest = FALSE, numberStandardErrors = 0)
V(5, as.numeric(gs > 1), g); V(6, gs - 3, g, cex.axis = 1, cex.lab = 1, cex.main = 1, ylim = c(-4, 3)); V(7, gs[1:12], g[1:12], addScatterplot = TRUE, pointLabels = paste0("s", 1:12), randomSeed = 4); bin <- rep(c(1, 5, 5), 20); inp("bin", bin); V(8, bin, rep(c("u", "v"), each = 30))
f2 <- NULL; for (i in 1:60) { m <- sample(2:6, 1); a1 <- rpois(m, 3); a2 <- rpois(m, 4) + 1; f2 <- c(f2, m, a1, a2, fisher.test(rbind(a1, a2))$p.value) }; put("misc", "fisher", f2)
sp <- inp("sp", rep(c("t2", "t1", "t3"), 20)); gg <- inp("gg", rep(c("ctl", "ctl", "trt", "abc"), 15)); E <- matrix(rexp(60 * 6), 60); colnames(E) <- paste0("G", 1:6); inp("E", E)
ST <- function(k, sub, ...) draw(paste0("strat", k), { r <- stratifiedBarplot(E, gg, sp, sub, ...); put("misc", paste0("strat", k), c(r[[1]], r[[2]], r[[3]], r[[4]])) })
ST(1, "G2"); set <- c("My genes", "G1", "G3", "G5"); ST(2, set); ST(3, set, scale = "A"); ST(4, set, scale = "Z"); ST(5, set, scale = "H"); ST(6, set, scale = "M", las1 = 0, cex1 = 1); ST(7, c("One", "G4"), scale = "Z")

## trees with colors -----------------------------------------------------------------------------
O <- function(k, ...) draw(paste0("ord", k), { r <- plotOrderedColors(...); q <- r$colorRectangles[[1]]; put("misc", paste0("ord", k), c(q$xl, q$yb, q$xr, q$yt)) })
O(1, 24:1, cols); O(2, 1:24, cols[, 1], main = "one", rowLabels = "R", align = "edge"); O(3, hc$order, cols, rowText = txt, rowWidths = c(1, 2, 1, 2, 2, 1.5), startAt = 1, separatorLine.col = NA); O(4, hc$order, cols, rowText = txt[, 2:3], textPositions = c(1, 3), rowTextAlignment = "center", rowTextIgnore = "", cex.rowText = 0.5, col.rowLabels = c("red", "blue"), font.rowLabels = 2)
O(5, 1:24, cols, rowText = txt[, 1, drop = FALSE], textPositions = c(FALSE, TRUE, FALSE), rowTextAlignment = "right", addTextGuide = FALSE, cex.rowLabels = 0.7)
DC <- function(k, ...) draw(paste0("dend", k), plotDendroAndColors(..., xlab = "", sub = "")); DC(1, hc, cols); DC(2, hc, cols[, 1], "Module", dendroLabels = FALSE, hang = 0.03, addGuide = TRUE, guideCount = 20, guideHang = 0.05, main = "Tree", abHeight = 8); DC(3, hc, cols, c("a", "b", "c"), rowText = txt, addTextGuide = TRUE, autoColorHeight = TRUE, cex.rowText = 0.4, cex.colorLabels = 1.1, marAll = c(2, 6, 4, 0), abHeight = 6, abCol = "blue")
draw("dend4", plotDendroAndColors(hc, cols[, 1:2], autoColorHeight = FALSE, colorHeight = 0.4, addGuide = TRUE, guideAll = TRUE, xlab = "", sub = "", cex.dendroLabels = 0.5), 9, 5)
y <- cbind(age = c(3, 1, 2, NA, rep(5:9, 5), 7), wt = round(rnorm(30), 2)); inp("y", y); draw("samples1", plotClusterTreeSamples(X)); draw("samples2", plotClusterTreeSamples(X, y, xlab = "", sub = "")); draw("samples3", plotClusterTreeSamples(X, as.integer(y[, 1]) - 4L, traitLabels = "T", xlab = "", sub = "", addGuide = TRUE))

## heatmaps --------------------------------------------------------------------------------------
M <- matrix(round(rnorm(20, sd = 2), 2), 4, 5); M[2, 3] <- NA; inp("M", M); xl <- c("MEblue", "MEred", "first", "MEgrey60", "long label"); yl <- c("MEtan", "row two", "MEpink", "r4"); tm <- matrix(paste0("t", 1:20), 4)
H <- function(k, ..., width = 7, height = 7) draw(paste0("heat", k), { r <- labeledHeatmap(...); put("misc", paste0("heat", k), c(r$xMid, r$yMid, r$box, r$xLeft, r$xRight, r$yTop, r$yBot)) }, width, height)
H(1, M, xl, yl); H(2, M, paste0("ME", c("blue", "red", "tan", "pink", "cyan")), paste0("ME", c("grey", "gold", "navy", "red")), colorLabels = TRUE, colors = blueWhiteRed(50), zlim = c(-5, 5), main = "Colors", textMatrix = tm, xSymbols = letters[1:5], ySymbols = LETTERS[1:4])
H(3, M, letters[1:5], LETTERS[1:4], colors = greenBlackRed(20), textMatrix = tm, cex.text = 0.6, textAdj = c(0, 1), xLabelsAngle = 90, cex.lab = 0.8, colors.lab.x = c("red", "blue"), font.lab.y = 2, naColor = "yellow", plotLegend = FALSE, invertColors = TRUE)
H(4, M, letters[1:5], LETTERS[1:4], legendLabel = "legend", cex.legendLabel = 0.9, bg.lab.x = c("grey90", "white"), bg.lab.y = c("pink", "cyan"), verticalSeparator.x = c(1, 2, 5), verticalSeparator.ext = c(1, 0.5, 0), verticalSeparator.col = c("red", "green", "blue"), horizontalSeparator.y = c(0, 1, 3), horizontalSeparator.ext = 1, horizontalSeparator.lwd = 2, horizontalSeparator.lty = 2, width = 9, height = 6)
H(5, M, xl, yl, xLabelsPosition = "top", yLabelsPosition = "right", x.adj.lab.y = 0.5, xLabelsAdj = 0, xLabelsAngle = 30, keepLegendSpace = TRUE, plotLegend = FALSE, verticalSeparator.interval = 2, horizontalSeparator.interval = 1, verticalSeparator.ext = 1, bg.lab.x = "grey80", bg.lab.y = "grey90", setStdMargins = FALSE)
H(6, M, xl, yl, showRows = c(1, 3, 4), showCols = c(2, 3, 5), textMatrix = tm, horizontalSeparator.y = c(0, 1, 2, 3), verticalSeparator.x = c(1, 3, 4), zlim = c(-3, 3), legendShrink = 0.5, legendSpace = 1, legendWidth = 0.3); H(7, matrix(1:9 / 9, 3), c("MEa", "MEb", "MEc"), checkColorsValid = TRUE, colorLabels = FALSE, xColorOffset = 0.05, yColorOffset = 0.1, xLabelsAngle = 45, cex.lab.x = 0.7, cex.lab.y = 1.2, x.adj.lab.y = 0)
H(8, M, paste0("ME", c("blue", "red", "tan", "pink", "cyan")), paste0("ME", c("grey", "gold", "navy", "red")), xColorWidth = 0.1, yColorWidth = 0.05, colorMatrix = matrix(rep(c("red", "blue"), 10), 4), xLabelsPosition = "top", maxLegendSize = 2, main = "two\nlines", cex.main = 0.9)
for (z in c(0.03, 0.3, 0.7, 4, 37)) H(paste0("z", z), abs(M) / 4 * z, letters[1:5], LETTERS[1:4], zlim = c(0, z))
B2 <- matrix(rnorm(26 * 12), 26); inp("B2", B2); draw("pages", labeledHeatmap.multiPage(B2, paste0("c", 1:12), paste0("r", 1:26), main = "big ")); draw("pages2", labeledHeatmap.multiPage(M, xl, yl, main = "small", signed = FALSE)); draw("pages3", labeledHeatmap.multiPage(M, xl, yl, rowsPerPage = list(1:3, 4), colsPerPage = list(c(1, 5)), addPageNumberToMain = FALSE, textMatrix = tm))
LB <- function(k, ...) draw(paste0("lbar", k), { labeledBarplot(...) }); v <- c(2, 3.5, 1, 4, 2.2); LB(1, v, xl); LB(2, v, xl, colorLabels = TRUE, stdErrors = v / 10, main = "B", ylim = c(0, 6)); LB(3, abs(M[c(1, 3), ]), xl, colorLabels = TRUE, colored = FALSE, cex.lab = 0.7); LB(4, v, paste0("ME", c("blue", "red", "tan", "pink", "cyan")), setStdMargins = FALSE, xLabelsAngle = 90)
dc <- rep(c("red", "blue", "white"), 8); draw("tom1", TOMplot(D, hc, dc)); draw("tom2", TOMplot(D^2, hc, dc, rev(dc), terrainColors = TRUE, main = "TOM")); draw("tom3", TOMplot(D, hc, col = blueWhiteRed(9)), 8, 5)
draw("net1", plotNetworkHeatmap(X, colnames(X)[c(1:5, 12:16)], power = 2)); draw("net2", plotNetworkHeatmap(X, colnames(X)[20:3], useTOM = FALSE, power = 1, networkType = "signed", main = "N"))
co <- cor(X[, 1:6]); draw("cor1", plotCor(co)); draw("cor2", plotCor(X[, 1:6], new = TRUE, nrgcols = 11, labels = letters[1:6], labcols = rep(c("red", "blue"), 3), title = "T", zlim = c(-1, 1))); draw("mat1", plotMat(M)); draw("mat2", plotMat(X[1:7, 1:5], rlabels = paste0("r", 1:7), clabels = letters[1:5], ccols = c("red", "blue", "red", "green", "blue"), rcols = 2, title = "Mat"))

## eigengenes ------------------------------------------------------------------------------------
Z <- matrix(rnorm(25 * 5), 25); Z[, 2] <- Z[, 1] + rnorm(25); Z[, 5] <- -Z[, 3] + rnorm(25); Z2 <- matrix(rnorm(20 * 5), 20); Z2[, 4] <- Z2[, 1] + rnorm(20); mn <- paste0("ME", c("blue", "red", "grey", "tan", "pink")); colnames(Z) <- colnames(Z2) <- mn; inp("Z", Z); inp("Z2", Z2)
draw("pairs0", plotMEpairs(Z[, 1, drop = FALSE]))
draw("pairs1", plotMEpairs(as.data.frame(Z[, 1:3]))); draw("pairs2", plotMEpairs(as.data.frame(Z), y = Z[, 1]^2, main = "P")); draw("pairs3", plotMEpairs(as.data.frame(Z[, 1:2]), clusterMEs = FALSE))
MS <- list(list(data = as.data.frame(Z)), list(data = as.data.frame(Z2))); md <- c(1, 4, 2, 1)
EN <- function(k, ..., width = 8, height = 10) draw(paste0("eig", k), plotEigengeneNetworks(..., marDendro = md), width, height)
EN(1, MS, c("Set A", "Set B"), marHeatmap = c(3, 4, 2, 2)); EN(2, MS, c("A", "B"), letterSubPlots = TRUE, colorLabels = FALSE, printAdjacency = TRUE, printPreservation = FALSE, plotPreservation = "hyper", barplotErrors = TRUE); EN(3, MS, c("A", "B"), excludeGrey = FALSE, plotDendrograms = FALSE, signed = FALSE, printAdjacency = TRUE, barplotMeans = FALSE, plotPreservation = "both", coloredBarplot = FALSE, Letters = "zyxwvut", letterSubPlots = TRUE)
EN(4, MS, c("A", "B"), plotAdjacency = FALSE, zlimPreservation = c(0.5, 1), printPreservation = TRUE, heatmapColors = greenBlackRed(20), cex.preservation = 0.5); EN(5, as.data.frame(Z), "one", plotHeatmaps = FALSE, width = 5, height = 4); EN(6, as.data.frame(Z), "one", printAdjacency = TRUE, plotAdjacency = FALSE, cex.adjacency = 0.7)
if (length(failed)) { writeLines(failed); stop("R failed in the cases above") }
## This one opens its own file
KM <- function(k, ...) { f <- tempfile(fileext = ".pdf"); quiet(kMEcomparisonScatterplot(..., fileName = f)); put("draw", paste0("kme", k), readpdf(f)) }
grDevices::pdf.options(compress = FALSE, useKerning = FALSE, useDingbats = FALSE); kc <- rep(c("blue", "white", "grey"), each = 8)
KM(1, X[1:15, ], X[16:30, ], kc); set.seed(1); KM(2, X, NULL, kc, inA = 1:15, inB = 16:30, plotAll = TRUE, maxPlot = 11, noGrey = FALSE, nameA = "one", nameB = "two")
finish("plots")
