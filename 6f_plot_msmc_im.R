#!/usr/bin/env Rscript
# 6f_plot_msmc_im.R: summarise and plot MSMC-IM estimates for each species pair and regularisation
# setting. Base R only; no packages required.
#
#   Rscript 6f_plot_msmc_im.R <imdir> [--out msmc_im] [--gen bcch=3.0,cach=2.3,moch=2.6]
#                             [--default_beta 1e-08,1e-06] [--check_years 50000,150000,350000,1000000]
#
# Input: every <pair>.b1_<beta1>.b2_<beta2>.MSMC_IM.estimates.txt in <imdir> (from 6c_run_msmc_rccr.sh
# with RUN_IM=1). MSMC-IM reports time in generations; years = generations x the mean generation length
# of the two species in the pair (lower and upper bounds use the shorter and longer of the two).
#
# For each pair and regularisation setting (beta1, beta2), the summary reports:
#   * the times at which M(t) reaches 0.01, 0.25, 0.5, 0.75 and 0.99. M(t) is the cumulative probability
#     that two lineages, one from each species, have merged into one population by time t (Wang et al.
#     2020). Times are interpolated on a log-time scale.
#   * the maximum of the symmetric migration rate m(t) and the time at which it occurs.
#   * M(t) at fixed times (--check_years).
#   * M_recent, the mean M(t) over the three most recent intervals. Values > 0.5 contradict the near-zero
#     recent cross-coalescence of all pairs and indicate a failed fit; these rows are flagged.
#
# Under a clean split, M(t) rises from ~0 to ~1 over a short interval and m(t) has a single peak. Under
# an older split followed by gene flow, M(t) rises during the gene-flow period, plateaus through the
# period of isolation and reaches 1 only at the older split; the plateau height approximates the share
# of ancestry exchanged. MSMC-IM fits symmetric, continuous migration, so pulses are spread over
# neighbouring intervals and the direction of gene flow is not estimated.
#
# Outputs: <out>.summary.tsv, <out>.png, <out>.pdf

PAIRCOL <- c(bcch_cach = "#6a4ce2", bcch_moch = "#008a17", cach_moch = "#ec4647")
NAMES <- c(bcch = "Black-capped", cach = "Carolina", moch = "Mountain")
GLACIAL <- data.frame(name = c("LGM", "PGM"), years = c(21000, 140000),
                      col = c("#9d196a", "#e78ac3"), stringsAsFactors = FALSE)
LEVELS <- c(0.01, 0.25, 0.5, 0.75, 0.99)
TEXT2 <- "#666666"
WANT <- c("left_time_boundary", "im_N1", "im_N2", "m", "M")


## ---- helpers ---------------------------------------------------------------------------------

pick <- function(named, key, default = "#888888") {
  ifelse(key %in% names(named), named[key], default)
}

parse_gen <- function(s) {
  kv <- strsplit(strsplit(s, ",")[[1]], "=")
  setNames(as.numeric(vapply(kv, `[`, "", 2)), tolower(vapply(kv, `[`, "", 1)))
}

read_est <- function(fn) {
  d <- read.table(fn, header = TRUE, stringsAsFactors = FALSE, check.names = FALSE)
  names(d)[names(d) %in% c("left_boundaries", "left_boundary")] <- "left_time_boundary"
  if (!all(WANT %in% names(d))) {
    d <- read.table(fn, header = FALSE, comment.char = "#", stringsAsFactors = FALSE)
    if (any(grepl("[A-Za-z]", unlist(d[1, ])))) d <- d[-1, ]
    d <- d[, 1:5]
    names(d) <- WANT
    message("note: ", basename(fn), " has unexpected headers; assumed column order ",
            paste(WANT, collapse = ", "))
  }
  d <- d[, WANT]
  d[] <- lapply(d, as.numeric)
  d
}

# First time, going back from the present, at which M(t) reaches `level` (log-time interpolation).
cross_time <- function(t, M, level) {
  ok <- t > 0
  t <- t[ok]; M <- M[ok]
  idx <- which(M >= level)
  if (!length(idx)) return(NA_real_)
  i <- idx[1]
  if (i == 1) return(t[1])
  exp(approx(M[(i - 1):i], log(t[(i - 1):i]), xout = level, ties = "ordered")$y)
}

write_tsv <- function(df, path, digits = 6) {
  num <- vapply(df, is.numeric, logical(1))
  df[num] <- lapply(df[num], signif, digits = digits)
  write.table(df, path, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
}


## ---- arguments ------------------------------------------------------------------------------

usage <- "Usage: Rscript 6f_plot_msmc_im.R <imdir> [--out msmc_im] [--gen bcch=3.0,cach=2.3,moch=2.6]
       [--default_beta 1e-08,1e-06] [--check_years 50000,150000,350000,1000000]\n"
opt <- list(out = "msmc_im", gen = "bcch=3.0,cach=2.3,moch=2.6", default_beta = "1e-08,1e-06",
            check_years = "50000,150000,350000,1000000")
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
imdir <- pos[1]
out_pref <- opt$out
gen <- parse_gen(opt$gen)
checks <- as.numeric(strsplit(opt$check_years, ",")[[1]])
bd <- as.numeric(strsplit(opt$default_beta, ",")[[1]])


## ---- read and summarise ----------------------------------------------------------------------

files <- sort(list.files(imdir, pattern = "\\.MSMC_IM\\.estimates\\.txt$", full.names = TRUE))
if (!length(files)) stop("no *.MSMC_IM.estimates.txt in ", imdir)
pat <- "^(.+?)\\.b1_(.+?)\\.b2_(.+?)\\.MSMC_IM\\.estimates\\.txt$"

runs <- list()
rows <- list()
for (f in files) {
  bn <- basename(f)
  if (!grepl(pat, bn, perl = TRUE)) { message("skip (name not recognised): ", f); next }
  pair <- sub(pat, "\\1", bn, perl = TRUE)
  b1 <- as.numeric(sub(pat, "\\2", bn, perl = TRUE))
  b2 <- as.numeric(sub(pat, "\\3", bn, perl = TRUE))
  sp <- strsplit(pair, "_")[[1]]
  if (!all(sp %in% names(gen))) stop("no generation length for ", pair, " (see --gen)")
  g <- gen[sp]
  g_mid <- mean(g); g_lo <- min(g); g_hi <- max(g)

  d <- read_est(f)
  if (max(d$left_time_boundary) < 50)
    message("warning: ", pair, " times look coalescent-scaled, not generations; check MSMC-IM was run with -mu")
  d$years <- d$left_time_boundary * g_mid

  r <- data.frame(pair = pair, beta1 = b1, beta2 = b2, gen_mean = g_mid, stringsAsFactors = FALSE)
  for (lv in LEVELS) {
    tg <- cross_time(d$left_time_boundary, d$M, lv)
    r[[paste0("M", lv, "_years")]] <- tg * g_mid
    r[[paste0("M", lv, "_years_lo")]] <- tg * g_lo
    r[[paste0("M", lv, "_years_hi")]] <- tg * g_hi
  }
  p <- d[d$left_time_boundary > 0, ]
  r$M_recent <- mean(head(p$M, 3))
  r$fit_flag <- if (r$M_recent > 0.5) "CHECK FIT: M~1 at present" else ""
  if (nzchar(r$fit_flag))
    message(sprintf("warning: %s beta %g,%g: M(t) = %.2f in the most recent intervals; the fit has probably failed. Check the fittingdetails PDF.",
                    pair, b1, b2, r$M_recent))
  k <- which.max(p$m)
  r$peak_m <- p$m[k]
  r$peak_m_years <- p$years[k]
  for (cy in checks) {
    r[[paste0("M_at_", cy / 1000, "ka")]] <- approx(log(p$years), p$M, xout = log(cy), rule = 2,
                                                    ties = "ordered")$y
  }
  rows[[length(rows) + 1]] <- r
  runs[[length(runs) + 1]] <- list(pair = pair, b1 = b1, b2 = b2, d = p)
}
if (!length(rows)) stop("no MSMC-IM estimate files with recognised names in ", imdir)

S <- do.call(rbind, rows)
S <- S[order(S$pair, S$beta1, S$beta2), ]
write_tsv(S, paste0(out_pref, ".summary.tsv"))

show <- c("pair", "beta1", "beta2", paste0("M", LEVELS, "_years"), "peak_m_years",
          paste0("M_at_", checks / 1000, "ka"), "fit_flag")
s2 <- S[, show]
num <- vapply(s2, is.numeric, logical(1))
s2[num] <- lapply(s2[num], signif, 3)
print(s2, row.names = FALSE)


## ---- figure ---------------------------------------------------------------------------------

is_main <- function(b1, b2) {
  isTRUE(all.equal(b1, bd[1], tolerance = 1e-6)) && isTRUE(all.equal(b2, bd[2], tolerance = 1e-6))
}

log_axis <- function() {
  at <- 10^(2:8)
  lab <- c("100 yr", "1 ka", "10 ka", "100 ka", "1 Ma", "10 Ma", "100 Ma")
  axis(1, at = at, labels = lab)
  axis(1, at = rep(10^(2:7), each = 8) * rep(2:9, 6), labels = FALSE, tcl = -0.2)
}

draw_figure <- function() {
  xr <- range(unlist(lapply(runs, function(r) r$d$years)))
  layout(matrix(1:2, ncol = 1))
  par(fg = "#bbbbbb", col.axis = TEXT2, col.lab = "#191919", las = 1, mgp = c(3.2, 0.7, 0),
      oma = c(0, 0, 0, 13))

  for (panel in c("M", "m")) {
    par(mar = c(if (panel == "M") 1.5 else 4.5, 6, 2.5, 1))
    yv <- unlist(lapply(runs, function(r) r$d[[panel]]))
    yr <- if (panel == "M") c(-0.02, 1.02) else range(c(0, yv), na.rm = TRUE)
    plot(NA, xlim = xr, ylim = yr, log = "x", xaxt = "n", yaxt = "n", xlab = "", ylab = "", bty = "l")
    abline(v = GLACIAL$years, col = adjustcolor(GLACIAL$col, alpha.f = 0.35), lwd = 7)
    ticks <- pretty(yr)
    abline(h = ticks, col = "#eeeeee", lwd = 0.8)
    if (panel == "M") {
      axis(2, at = ticks)
      axis(1, at = 10^(2:8), labels = FALSE)
      abline(h = c(0.25, 0.5, 0.75), col = "#bbbbbb", lwd = 0.8, lty = "dotted")
      title(ylab = "M(t): cumulative merged probability", line = 3.5)
      mtext("A   MSMC-IM cumulative migration probability", side = 3, adj = 0, line = 0.8, cex = 1.1,
            col = "#191919")
    } else {
      axis(2, at = ticks, labels = formatC(ticks, format = "e", digits = 1))
      title(ylab = "m(t): symmetric migration rate\n(per generation)", line = 3.5)
      mtext("B   Migration rate through time", side = 3, adj = 0, line = 0.8, cex = 1.1, col = "#191919")
      log_axis()
      title(xlab = "Years before present (log scale; pair mean generation length)", line = 2.5)
    }
    # Default beta drawn last so that it sits on top of the sensitivity runs.
    ord <- order(vapply(runs, function(r) is_main(r$b1, r$b2), logical(1)))
    for (r in runs[ord]) {
      main <- is_main(r$b1, r$b2)
      col <- pick(PAIRCOL, r$pair)
      lines(r$d$years, r$d[[panel]], type = "s",
            col = if (main) col else adjustcolor(col, alpha.f = 0.7),
            lwd = if (main) 2 else 1, lty = if (main) "solid" else "42")
    }
    box(bty = "l")
    if (panel == "M") {
      pairs <- unique(vapply(runs, `[[`, "", "pair"))
      pairs <- pairs[order(match(pairs, names(PAIRCOL)))]
      labs <- vapply(strsplit(pairs, "_"), function(s) paste(pick(NAMES, s, s), collapse = " vs "), "")
      legend("topleft", inset = c(1.01, 0), xpd = NA, bty = "n", cex = 0.8, text.col = "#191919",
             legend = c(labs, sprintf("beta %g, %g", bd[1], bd[2]), "other beta settings", GLACIAL$name),
             col = c(pick(PAIRCOL, pairs), TEXT2, TEXT2, adjustcolor(GLACIAL$col, alpha.f = 0.35)),
             lwd = c(rep(2, length(pairs)), 2, 1, 7, 7),
             lty = c(rep("solid", length(pairs)), "solid", "42", "solid", "solid"),
             seg.len = 2.5)
    }
  }
}

png(paste0(out_pref, ".png"), width = 11, height = 7.5, units = "in", res = 200)
draw_figure()
invisible(dev.off())

pdf(paste0(out_pref, ".pdf"), width = 11, height = 7.5)
draw_figure()
invisible(dev.off())

cat("\nwrote ", out_pref, ".summary.tsv, ", out_pref, ".png, ", out_pref, ".pdf\n", sep = "")
