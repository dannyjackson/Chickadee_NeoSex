#!/usr/bin/env Rscript
# 8c_rnd_autosome_grid.R: relative node depth (RND) along every autosome, one panel per chromosome,
# from the per-window table written by 8b_dxy_summary.R. Base R only; no packages required.
#
#   Rscript 8c_rnd_autosome_grid.R dxy_Z.windows.tsv [--out rnd_autosomes] [--outgroup BOCH]
#                                  [--ncol 6] [--smooth 11] [--names chrom_names.tsv]
#
# Input: <out>.windows.tsv from 8b (windows already filtered for callable sites). Only windows labelled
# "autosomes" are used.
#
# Each panel shows per-window RND (dXY / mean dXY of the three ingroup species to the outgroup in the
# same window) for each ingroup pair, as thin lines, with a centred rolling median over --smooth windows
# as thick lines. Dashed lines give the autosome-wide RND of each pair, computed from summed counts as in
# 8b. All panels share the same y-axis; x-axes are scaled to each chromosome. Chromosomes are ordered by
# length. Lines are broken where consecutive windows are more than 1 Mb apart.
#
# --names: optional two-column, tab-separated file (accession, label), e.g. "CM059930.1  chr1", used for
# panel titles. Accessions are used otherwise.
#
# Outputs: <out>.png, <out>.pdf

PAIRCOL <- c(BCCH_CACH = "#6a4ce2", BCCH_MOCH = "#008a17", CACH_MOCH = "#ec4647")
PAIRNAME <- c(BCCH_CACH = "Black-capped vs Carolina", BCCH_MOCH = "Black-capped vs Mountain",
              CACH_MOCH = "Carolina vs Mountain")
ORDER <- c("BCCH", "CACH", "MOCH", "BOCH")
TEXT2 <- "#666666"


## ---- helpers ---------------------------------------------------------------------------------

pick <- function(named, key, default = "#888888") {
  ifelse(key %in% names(named), named[key], default)
}

rank_pop <- function(x) { r <- match(x, ORDER); r[is.na(r)] <- 99; r }

pair_key <- function(a, b) {
  ifelse(rank_pop(a) > rank_pop(b), paste(b, a, sep = "_"), paste(a, b, sep = "_"))
}

# Centred rolling median that skips missing values.
roll_median <- function(y, k = 11, minp = 3) {
  n <- length(y); h <- k %/% 2
  vapply(seq_len(n), function(i) {
    v <- y[max(1, i - h):min(n, i + h)]
    v <- v[is.finite(v)]
    if (length(v) >= minp) median(v) else NA_real_
  }, numeric(1))
}

# Insert NA wherever consecutive windows are more than 1 Mb apart.
break_gaps <- function(x, y) {
  gap <- which(diff(x) > 1)
  if (!length(gap)) return(list(x = x, y = y))
  o <- order(c(seq_along(x), gap + 0.5))
  list(x = c(x, rep(NA, length(gap)))[o], y = c(y, rep(NA, length(gap)))[o])
}


## ---- arguments ------------------------------------------------------------------------------

usage <- "Usage: Rscript 8c_rnd_autosome_grid.R <windows.tsv> [--out rnd_autosomes] [--outgroup BOCH]
       [--ncol 6] [--smooth 11] [--names chrom_names.tsv]\n"
opt <- list(out = "rnd_autosomes", outgroup = "BOCH", ncol = "6", smooth = "11", names = "")
argv <- commandArgs(trailingOnly = TRUE)
pos <- character(0)
i <- 1
while (i <= length(argv)) {
  if (startsWith(argv[i], "--")) {
    k <- gsub("-", "_", substring(argv[i], 3))
    if (k %in% c("help", "h")) { cat(usage); quit(status = 0) }
    if (!k %in% names(opt) || i == length(argv)) stop("Unknown or incomplete option: ", argv[i])
    opt[[k]] <- argv[i + 1]
    i <- i + 2
  } else {
    pos <- c(pos, argv[i])
    i <- i + 1
  }
}
if (length(pos) != 1) { cat(usage); quit(status = 1) }
out_pref <- opt$out
out <- toupper(opt$outgroup)
ncols <- as.integer(opt$ncol)
smooth <- as.integer(opt$smooth)


## ---- data -----------------------------------------------------------------------------------

W <- read.delim(pos[1], check.names = FALSE, stringsAsFactors = FALSE)
W <- W[W$compartment == "autosomes", ]
if (!nrow(W)) stop("no autosomal windows in ", pos[1], "; run 8a with autosomes before 8b")

pairs <- sub("^dxy_n:", "", grep("^dxy_n:", names(W), value = TRUE))
pairs <- pairs[order(match(pairs, names(PAIRCOL)))]
pops <- unique(unlist(strsplit(pairs, "_")))

# Autosome-wide RND from summed counts (as in 8b).
tot <- function(p) sum(W[[paste0("count_diffs:", p)]]) / sum(W[[paste0("count_comparisons:", p)]])
R_auto <- mean(vapply(pops, function(q) tot(pair_key(q, out)), numeric(1)))
rnd_auto <- vapply(pairs, function(p) tot(p) / R_auto, numeric(1))

labels <- setNames(unique(W$chrom), unique(W$chrom))
if (nzchar(opt$names)) {
  nm <- read.delim(opt$names, header = FALSE, stringsAsFactors = FALSE)
  hit <- nm[[1]] %in% names(labels)
  labels[nm[[1]][hit]] <- nm[[2]][hit]
}

len <- tapply(W$end, W$chrom, max)
chroms <- names(sort(len, decreasing = TRUE))

yv <- unlist(W[paste0("dxy_n:", pairs)])
yr <- quantile(yv[is.finite(yv)], c(0.002, 0.998))
yr <- range(c(yr, rnd_auto))

cat(sprintf("%d autosomes, %d windows; autosome-wide RND: %s\n", length(chroms), nrow(W),
            paste(sprintf("%s %.3f", pairs, rnd_auto), collapse = ", ")))


## ---- figure ---------------------------------------------------------------------------------

nrows <- ceiling(length(chroms) / ncols)
fig_w <- 3 * ncols
fig_h <- 2 * nrows + 1

draw_figure <- function() {
  par(mfrow = c(nrows, ncols), mar = c(2, 2, 1.6, 0.6), oma = c(2.5, 3.5, 4, 0.5),
      fg = "#bbbbbb", col.axis = TEXT2, las = 1, mgp = c(2, 0.5, 0), tcl = -0.25, cex.axis = 0.8)
  for (j in seq_along(chroms)) {
    cw <- W[W$chrom == chroms[j], ]
    cw <- cw[order(cw$start), ]
    x <- (cw$start + cw$end) / 2e6
    plot(NA, xlim = c(0, max(cw$end) / 1e6), ylim = yr, xaxs = "i", bty = "l", xlab = "", ylab = "",
         yaxt = "n")
    axis(2, labels = (j - 1) %% ncols == 0)
    abline(h = pretty(yr), col = "#eeeeee", lwd = 0.8)
    for (p in pairs) {
      col <- pick(PAIRCOL, p)
      y <- cw[[paste0("dxy_n:", p)]]
      raw <- break_gaps(x, y)
      smo <- break_gaps(x, roll_median(y, smooth))
      lines(raw$x, raw$y, col = adjustcolor(col, alpha.f = 0.3), lwd = 0.4)
      lines(smo$x, smo$y, col = col, lwd = 1.4)
      abline(h = rnd_auto[p], col = col, lwd = 0.8, lty = "42")
    }
    box(bty = "l")
    mtext(sprintf("%s  (%.0f Mb)", labels[chroms[j]], max(cw$end) / 1e6), side = 3, adj = 0,
          line = 0.3, cex = 0.7, col = "#191919")
  }
  mtext("Position (Mb, BCCH reference)", side = 1, outer = TRUE, line = 1, col = "#191919")
  mtext(paste0("RND (dXY / dXY to ", out, ")"), side = 2, outer = TRUE, line = 2, las = 0,
        col = "#191919")
  mtext("RND along the autosomes (thick: rolling median; dashed: autosome-wide value)", side = 3,
        outer = TRUE, adj = 0, line = 2.4, cex = 1.1, col = "#191919")
  par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0), new = TRUE)
  plot.new()
  legend("topright", horiz = TRUE, bty = "n", cex = 0.9, text.col = "#191919",
         inset = c(0.01, 0.12 / fig_h),
         legend = pick(PAIRNAME, pairs, ""), col = pick(PAIRCOL, pairs), lwd = 2, seg.len = 2)
}

png(paste0(out_pref, ".png"), width = fig_w, height = fig_h, units = "in", res = 200)
draw_figure()
invisible(dev.off())

pdf(paste0(out_pref, ".pdf"), width = fig_w, height = fig_h)
draw_figure()
invisible(dev.off())

cat("wrote ", out_pref, ".png, ", out_pref, ".pdf\n", sep = "")
