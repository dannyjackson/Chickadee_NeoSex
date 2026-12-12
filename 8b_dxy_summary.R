#!/usr/bin/env Rscript
# 8b_dxy_summary.R: relative node depth (RND) of species pairs along the Z chromosome and on the
# autosomes, from pixy windows produced by 8a_dxy_allsites.sh. Base R only; no packages required.
#
#   Rscript 8b_dxy_summary.R <pixydir> [--out dxy_Z] [--outgroup BOCH] [--min_sites 10000]
#                                      [--block 1e6] [--boot 1000] [--seed 1]
#                                      [--auto_chroms CM059930.1,CM059931.1,CM059932.1]
#                                      [--auto_labels "Chr 1,Chr 2,Chr 3"]
#
# Input: <pixydir>/Z_{pi,dxy}.txt and, if present, <pixydir>/autosomes_{pi,dxy}.txt.
#
# Method
#   * Each Z window is assigned to a compartment using sex-chromosome boundaries in BCCH reference
#     coordinates (Z_REGIONS). Windows spanning a boundary are labelled "boundary" and excluded
#     from compartment totals.
#   * Compartment totals are sum(count_diffs) / sum(count_comparisons) across windows.
#   * RND = dXY / R, where R is the mean dXY between each ingroup species and the outgroup (BOCH)
#     in the same compartment. Scaling by outgroup divergence removes differences in mutation rate
#     among compartments, including male-biased mutation on the Z (Feder et al. 2005;
#     Rosenzweig et al. 2016).
#   * Net divergence Da = dXY - (pi1 + pi2) / 2 is reported as a descriptive statistic, scaled by R.
#   * 95% confidence intervals come from a block bootstrap over 1 Mb blocks. Compartments with
#     fewer than MIN_BLOCKS blocks are resampled by window; those intervals ignore autocorrelation
#     and are flagged as too narrow.
#   * Test statistic: Q = RND(BCCH, MOCH; ancestral non-PAR) / RND(BCCH, CACH; autosomes).
#     Q > 1 indicates that BCCH-MOCH similarity on the Z is older than BCCH-CACH similarity on the
#     autosomes.
#
# Figure: (A) RND along selected autosomes, one subplot each (--auto_chroms; only if autosomes are present),
# (B) RND along the Z, (C) RND by compartment. Panels A and B share the same y-axis.
#
# Outputs: <out>.windows.tsv, <out>.summary.tsv, <out>.test.tsv, <out>.png, <out>.pdf

# Z chromosome (CM059970.1 = NC_081289.1) compartments in BCCH reference coordinates.
Z_REGIONS <- data.frame(
  start = c(0,          14782500,       25440000,  62170000,       63070000,
            65197050,   65501052,             146352500),
  end   = c(14782500,   25440000,       62170000,  63070000,       65197050,
            65501052,   146352500,            1e9),
  label = c("neo_PAR",  "MOCH_stratum", "neo_PAR", "MOCH_stratum", "neo_nonPAR",
            "uncertain", "anc_nonPAR",           "anc_PAR"),
  stringsAsFactors = FALSE)
# neo_PAR:            PAR in BCCH and MOCH; autosomal in CACH
# MOCH_stratum:       PAR in BCCH, non-PAR in MOCH
# neo_nonPAR:         non-PAR in BCCH and MOCH
# anc_PAR:            PAR in MOCH and CACH; not detected in BCCH

# Compartments summarised in panel B and in the summary table. All Z windows up to the ancestral PAR are drawn in panel A.
COMPARTMENTS <- c("autosomes", "neo_PAR", "anc_nonPAR")
NONPAR <- c("anc_nonPAR")   # Z compartment on which Q is evaluated
LABEL <- c(autosomes = "Autosomes", neo_PAR = "Neo-PAR", anc_nonPAR = "Ancestral\nnon-PAR")
# Shading for the window plot follows recombination status in BCCH.
SHADE <- data.frame(start = c(0, 65501052),
                    end   = c(63070000, 1e9),
                    label = c("neo-PAR", "ancestral non-PAR"),
                    col   = c("#f2f2f2", "#ffffff"),
                    stringsAsFactors = FALSE)
# Z intervals plotted in panel A but excluded from compartment totals in panel B, because their
# inheritance differs among species or is unresolved. density > 0 draws hatching at the given
# angle; density < 0 gives a solid fill.
EXCLUDED_STYLE <- data.frame(
  region  = c("MOCH_stratum", "neo_nonPAR", "uncertain"),
  legend  = c("MOCH-specific stratum", "Neo non-PAR", "Neo/ancestral boundary"),
  col     = c("#a6a6a6", "#d4d4d4", "#a6a6a6"),
  density = c(14, -1, 14),
  angle   = c(45, 0, 135),
  stringsAsFactors = FALSE)
ORDER <- c("BCCH", "CACH", "MOCH", "BOCH")
PAIRCOL <- c(BCCH_CACH = "#6a4ce2", BCCH_MOCH = "#008a17", CACH_MOCH = "#ec4647")
PAIRNAME <- c(BCCH_CACH = "Black-capped vs Carolina", BCCH_MOCH = "Black-capped vs Mountain",
              CACH_MOCH = "Carolina vs Mountain")
TEXT2 <- "#666666"
MIN_BLOCKS <- 5


## ---- helpers ---------------------------------------------------------------------------------

rank_pop <- function(x) { r <- match(x, ORDER); r[is.na(r)] <- 99; r }

pair_key <- function(a, b) {
  swap <- rank_pop(a) > rank_pop(b)
  ifelse(swap, paste(b, a, sep = "_"), paste(a, b, sep = "_"))
}

pick <- function(named, key, default = "#888888") {
  ifelse(key %in% names(named), named[key], default)
}

# Sum value columns per window and group, one output column per value x group ("<value>:<group>").
widen <- function(d, group, values, prefix = "") {
  d$key <- paste(d$chromosome, d$window_pos_1, d$window_pos_2, sep = "|")
  keys <- unique(d$key)
  out <- data.frame(key = keys, stringsAsFactors = FALSE)
  for (g in sort(unique(d[[group]]))) {
    s <- d[d[[group]] == g, ]
    for (v in values) {
      x <- tapply(s[[v]], s$key, sum, na.rm = TRUE)
      col <- as.numeric(x[keys])
      col[is.na(col)] <- 0
      out[[paste0(prefix, v, ":", g)]] <- col
    }
  }
  out
}

# One row per window with difference and comparison counts for each population and pair.
read_pixy <- function(pixydir, prefix) {
  fd <- file.path(pixydir, paste0(prefix, "_dxy.txt"))
  fp <- file.path(pixydir, paste0(prefix, "_pi.txt"))
  if (!file.exists(fd) || !file.exists(fp)) return(NULL)
  d <- read.delim(fd, na.strings = "NA", stringsAsFactors = FALSE)
  d$pair <- pair_key(d$pop1, d$pop2)
  d <- widen(d, "pair", c("count_diffs", "count_comparisons", "no_sites"))
  p <- read.delim(fp, na.strings = "NA", stringsAsFactors = FALSE)
  p <- widen(p, "pop", c("count_diffs", "count_comparisons"), prefix = "pi_")
  w <- merge(d, p, by = "key", all = TRUE, sort = FALSE)
  w[is.na(w)] <- 0
  k <- do.call(rbind, strsplit(w$key, "|", fixed = TRUE))
  w <- data.frame(chrom = k[, 1], start = as.numeric(k[, 2]), end = as.numeric(k[, 3]),
                  w[, setdiff(names(w), "key")], check.names = FALSE, stringsAsFactors = FALSE)
  w[order(w$chrom, w$start), ]
}

z_compartment <- function(s, e) {
  lab <- rep("boundary", length(s))
  # pixy windows are 1-based and inclusive; the first matching region is used
  for (i in rev(seq_len(nrow(Z_REGIONS)))) {
    hit <- s >= Z_REGIONS$start[i] & e <= Z_REGIONS$end[i] + 1
    lab[hit] <- Z_REGIONS$label[i]
  }
  lab
}

# Statistics from summed counts S (named list: column -> value, or vector of bootstrap replicates).
stats <- function(S, pairs, pops, out) {
  dxy <- setNames(lapply(pairs, function(p)
    S[[paste0("count_diffs:", p)]] / S[[paste0("count_comparisons:", p)]]), pairs)
  pi <- setNames(lapply(pops, function(q)
    S[[paste0("pi_count_diffs:", q)]] / S[[paste0("pi_count_comparisons:", q)]]), pops)
  ing <- setdiff(pops, out)
  R <- Reduce(`+`, lapply(ing, function(q) dxy[[pair_key(q, out)]])) / length(ing)
  res <- list(R = R)
  for (p in pairs) {
    ab <- strsplit(p, "_")[[1]]
    if (out %in% ab) next
    res[[paste0("dxy:", p)]] <- dxy[[p]]
    res[[paste0("dxy_n:", p)]] <- dxy[[p]] / R
    res[[paste0("da_n:", p)]] <- (dxy[[p]] - (pi[[ab[1]]] + pi[[ab[2]]]) / 2) / R
  }
  res
}

# Point totals and bootstrap totals. Resamples 1 Mb blocks, or single windows when a compartment
# has fewer than MIN_BLOCKS blocks (returned as a negative unit count).
summed <- function(sub, cols, boot) {
  unit <- if (length(unique(sub$block)) >= MIN_BLOCKS) sub$block else as.character(sub$start)
  M <- rowsum(as.matrix(sub[, cols]), unit)
  n <- nrow(M)
  idx <- matrix(sample.int(n, boot * n, replace = TRUE), nrow = boot)
  pt <- as.list(colSums(M))
  bs <- lapply(setNames(cols, cols), function(cl) rowSums(matrix(M[, cl][idx], nrow = boot)))
  list(pt = pt, bs = bs, nblocks = if (length(unique(sub$block)) >= MIN_BLOCKS) n else -n)
}

ci <- function(x) unname(quantile(x, c(0.025, 0.975), na.rm = TRUE, type = 7))

# Centred rolling median that skips missing values (min_periods as in pandas).
roll_median <- function(y, k = 11, minp = 3) {
  n <- length(y); h <- k %/% 2
  vapply(seq_len(n), function(i) {
    v <- y[max(1, i - h):min(n, i + h)]
    v <- v[is.finite(v)]
    if (length(v) >= minp) median(v) else NA_real_
  }, numeric(1))
}

write_tsv <- function(df, path, digits = 6) {
  num <- vapply(df, is.numeric, logical(1))
  df[num] <- lapply(df[num], signif, digits = digits)
  write.table(df, path, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
}


## ---- arguments ------------------------------------------------------------------------------

usage <- "Usage: Rscript 8b_dxy_summary.R <pixydir> [--out dxy_Z] [--outgroup BOCH]
       [--min_sites 10000] [--block 1e6] [--boot 1000] [--seed 1]
       [--auto_chroms CM059930.1,CM059931.1,CM059932.1] [--auto_labels 'Chr 1,Chr 2,Chr 3']\n"
opt <- list(out = "dxy_Z", outgroup = "BOCH", min_sites = "10000", block = "1e6",
            boot = "1000", seed = "1", auto_chroms = "CM059930.1,CM059931.1,CM059932.1",
            auto_labels = "Chr 1,Chr 2,Chr 3")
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
pixydir   <- pos[1]
out_pref  <- opt$out
out       <- toupper(opt$outgroup)
min_sites <- as.numeric(opt$min_sites)
block     <- as.numeric(opt$block)
boot      <- as.integer(opt$boot)
set.seed(as.integer(opt$seed))
auto_chroms <- strsplit(opt$auto_chroms, ",")[[1]]
auto_labels <- strsplit(opt$auto_labels, ",")[[1]]
if (length(auto_labels) != length(auto_chroms)) auto_labels <- auto_chroms
names(auto_labels) <- auto_chroms


## ---- windows --------------------------------------------------------------------------------

z <- read_pixy(pixydir, "Z")
if (is.null(z)) stop("No Z_dxy.txt / Z_pi.txt in ", pixydir)
z$compartment <- z_compartment(z$start, z$end)
auto <- read_pixy(pixydir, "autosomes")

pairs <- sort(unique(sub("^count_diffs:", "", grep("^count_diffs:", names(z), value = TRUE))))
pops <- unique(sub("^pi_count_diffs:", "", grep("^pi_count_diffs:", names(z), value = TRUE)))
pops <- pops[order(rank_pop(pops), pops)]
if (!out %in% pops) stop("Outgroup ", out, " not among pixy populations ", paste(pops, collapse = ", "))
ingroup_pairs <- pairs[!vapply(strsplit(pairs, "_"), function(x) out %in% x, logical(1))]
cols <- grep("^(count_|pi_count_)", names(z), value = TRUE)

W <- z
if (!is.null(auto)) {
  auto$compartment <- "autosomes"
  W <- rbind(z, auto[, names(z)])
}

# Exclude windows in which any pair has fewer than min_sites callable sites.
W$min_sites <- do.call(pmin, W[paste0("no_sites:", pairs)])
W <- W[W$min_sites >= min_sites, ]
W$block <- paste0(W$chrom, ":", floor(W$start / block))

# Per-window RND, for plotting.
ing <- setdiff(pops, out)
Rw <- rowMeans(sapply(ing, function(q) {
  pk <- pair_key(q, out)
  W[[paste0("count_diffs:", pk)]] / W[[paste0("count_comparisons:", pk)]]
}))
for (p in ingroup_pairs) {
  W[[paste0("dxy:", p)]] <- W[[paste0("count_diffs:", p)]] / W[[paste0("count_comparisons:", p)]]
  W[[paste0("dxy_n:", p)]] <- W[[paste0("dxy:", p)]] / Rw
}
write.table(W, paste0(out_pref, ".windows.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

comps <- COMPARTMENTS[COMPARTMENTS %in% unique(W$compartment)]


## ---- compartment summaries -------------------------------------------------------------------

rows <- list()
draws <- list()
for (comp in comps) {
  sub <- W[W$compartment == comp, ]
  sm <- summed(sub, cols, boot)
  s_pt <- stats(sm$pt, pairs, pops, out)
  s_bs <- stats(sm$bs, pairs, pops, out)
  draws[[comp]] <- list(pt = s_pt, bs = s_bs, nblocks = sm$nblocks)
  for (p in ingroup_pairs) {
    r <- data.frame(compartment = comp, pair = p, n_windows = nrow(sub),
                    ci_unit = if (sm$nblocks > 0) "1Mb blocks" else "windows (CI too narrow)",
                    n_units = abs(sm$nblocks), R_outgroup_dxy = s_pt$R, stringsAsFactors = FALSE)
    for (k in c("dxy", "dxy_n", "da_n")) {
      key <- paste0(k, ":", p)
      b <- ci(s_bs[[key]])
      r[[k]] <- s_pt[[key]]
      r[[paste0(k, "_lo")]] <- b[1]
      r[[paste0(k, "_hi")]] <- b[2]
    }
    rows[[length(rows) + 1]] <- r
  }
}
summ <- do.call(rbind, rows)
write_tsv(summ, paste0(out_pref, ".summary.tsv"))


## ---- Q = RND(BCCH, MOCH; ancestral non-PAR) / RND(BCCH, CACH; autosomes) -----------------------

tests <- NULL
if ("autosomes" %in% comps) {
  num <- "dxy_n:BCCH_MOCH"
  den <- "dxy_n:BCCH_CACH"
  rec <- list()
  for (zc in comps[comps %in% NONPAR]) {
    q <- draws[[zc]]$pt[[num]] / draws[["autosomes"]]$pt[[den]]
    b <- ci(draws[[zc]]$bs[[num]] / draws[["autosomes"]]$bs[[den]])
    outcome <- if (b[1] > 1) "Q > 1" else if (b[2] < 1) "Q < 1" else "CI includes 1"
    if (draws[[zc]]$nblocks < 0) outcome <- paste(outcome, "(window-level CI, too narrow)")
    rec[[length(rec) + 1]] <- data.frame(Z_compartment = zc, Q = q, lo = b[1], hi = b[2],
                                         outcome = outcome, stringsAsFactors = FALSE)
  }
  tests <- do.call(rbind, rec)
  write_tsv(tests, paste0(out_pref, ".test.tsv"), digits = 4)
}

show <- summ[, c("compartment", "pair", "n_windows", "dxy", "dxy_n", "dxy_n_lo", "dxy_n_hi")]
show[4:7] <- lapply(show[4:7], signif, 4)
print(show, row.names = FALSE)
if (!is.null(tests)) {
  cat("\nQ = RND(BCCH, MOCH; Z) / RND(BCCH, CACH; autosomes)\n")
  t2 <- tests
  t2[2:4] <- lapply(t2[2:4], round, 3)
  print(t2, row.names = FALSE)
}


## ---- figure ---------------------------------------------------------------------------------

# Insert NA wherever consecutive windows are more than 1 Mb apart (runs of filtered windows), so
# that lines are not drawn across missing data.
break_gaps <- function(x, y) {
  gap <- which(diff(x) > 1)
  if (!length(gap)) return(list(x = x, y = y))
  pos <- c(seq_along(x), gap + 0.5)
  o <- order(pos)
  list(x = c(x, rep(NA, length(gap)))[o], y = c(y, rep(NA, length(gap)))[o])
}

draw_figure <- function() {
  ylab <- paste0("RND (dXY / dXY to ", out, ")")
  has_auto <- "autosomes" %in% summ$compartment

  # Z windows (panel B)
  zw <- W[!W$compartment %in% c("autosomes", "anc_PAR"), ]
  zw <- zw[order(zw$start), ]
  x <- (zw$start + zw$end) / 2e6
  xmax <- max(x)
  yv <- unlist(zw[paste0("dxy_n:", ingroup_pairs)])

  # Selected autosomes (panel A), one subplot per chromosome
  aw <- W[W$compartment == "autosomes" & W$chrom %in% auto_chroms, ]
  achr <- auto_chroms[auto_chroms %in% aw$chrom]
  has_a <- length(achr) > 0
  if (has_a) {
    alen <- vapply(achr, function(cc) max(aw$end[aw$chrom == cc]) / 1e6, numeric(1))
    yv <- c(yv, unlist(aw[paste0("dxy_n:", ingroup_pairs)]))
  }
  yr <- range(yv[is.finite(yv)])     # shared by panels A and B

  if (has_a) {
    # Top row: one cell per chromosome, widths proportional to length. Bottom row: Z (B) and
    # compartments (C) at 2.4 : 1. Both rows are mapped onto a common grid of 200 columns.
    nc <- 200
    top <- findInterval(seq_len(nc) - 0.5, c(0, cumsum(alen) / sum(alen) * nc), rightmost.closed = TRUE)
    bottom <- ifelse(seq_len(nc) <= round(nc * 2.4 / 3.4), length(achr) + 1, length(achr) + 2)
    layout(rbind(top, bottom), heights = c(1, 1.3))
  } else {
    layout(matrix(1:2, nrow = 1), widths = c(2.4, 1))
  }
  # layout() shrinks the base text size when the grid has 3+ rows or columns; reset it so that
  # text is drawn at the device point size.
  par(cex = 1, fg = "#bbbbbb", col.axis = TEXT2, col.lab = "#191919", las = 1, mgp = c(2.6, 0.6, 0),
      cex.axis = 0.8, cex.lab = 0.9, tcl = -0.3)
  # Bold panel letter at the top-left corner of the current figure region.
  panel_letter <- function(l, line) {
    op <- par(xpd = NA)
    mtext(l, side = 3, line = line, at = grconvertX(0.005, "nfc", "user"), adj = 0, font = 2,
          cex = 1.2, col = "#191919")
    par(op)
  }
  letters_used <- if (has_a) c("A", "B", "C") else c("", "A", "B")

  # A: RND along selected autosomes
  if (has_a) {
    for (j in seq_along(achr)) {
      cc <- achr[j]
      par(mar = c(4, if (j == 1) 4.5 else 2.5, 2.5, 1))
      cw <- aw[aw$chrom == cc, ]
      cw <- cw[order(cw$start), ]
      ax <- (cw$start + cw$end) / 2e6
      plot(NA, xlim = c(0, alen[j]), ylim = yr, xaxs = "i", xlab = "", ylab = "", bty = "l")
      if (j == 1) title(ylab = ylab, line = 3.2)
      title(xlab = "Position (Mb)", line = 2.2)
      abline(h = pretty(yr), col = "#eeeeee", lwd = 0.8)
      for (p in ingroup_pairs) {
        col <- pick(PAIRCOL, p)
        y <- cw[[paste0("dxy_n:", p)]]
        raw <- break_gaps(ax, y)
        smo <- break_gaps(ax, roll_median(y))
        lines(raw$x, raw$y, col = adjustcolor(col, alpha.f = 0.35), lwd = 0.5)
        lines(smo$x, smo$y, col = col, lwd = 2)
        a <- summ[summ$compartment == "autosomes" & summ$pair == p, ]
        if (nrow(a)) abline(h = a$dxy_n, col = col, lwd = 1, lty = "42")
      }
      box(bty = "l")
      mtext(auto_labels[cc], side = 3, adj = 0.5, line = 0.3, cex = 0.85, col = "#191919")
      if (j == 1) panel_letter(letters_used[1], line = 1)
    }
  }

  # B: RND along the Z, shaded by recombination status in BCCH
  par(mar = c(6.2, 4.5, 5, 1))
  plot(NA, xlim = c(0, xmax), ylim = yr, xaxs = "i", xlab = "", ylab = "", bty = "l")
  title(ylab = ylab, line = 3.2)
  title(xlab = "Position on Z (Mb)", line = 2.2)
  for (j in seq_len(nrow(SHADE))) {
    e <- min(SHADE$end[j] / 1e6, xmax)
    rect(SHADE$start[j] / 1e6, yr[1] - 1, e, yr[2] + 1, col = SHADE$col[j], border = NA)
    mtext(SHADE$label[j], side = 3, at = (SHADE$start[j] / 1e6 + e) / 2, line = 0.2,
          cex = 0.8, col = TEXT2)
  }
  ex <- merge(Z_REGIONS, EXCLUDED_STYLE, by.x = "label", by.y = "region")
  for (j in seq_len(nrow(ex))) {
    rect(ex$start[j] / 1e6, yr[1] - 1, min(ex$end[j] / 1e6, xmax), yr[2] + 1, border = NA,
         col = ex$col[j], density = ex$density[j], angle = ex$angle[j], lwd = 0.6)
  }
  abline(h = pretty(yr), col = "#eeeeee", lwd = 0.8)
  seg <- cumsum(c(TRUE, zw$compartment[-1] != zw$compartment[-nrow(zw)]))   # no smoothing across boundaries
  for (p in ingroup_pairs) {
    col <- pick(PAIRCOL, p)
    y <- zw[[paste0("dxy_n:", p)]]
    raw <- break_gaps(x, y)
    smo <- break_gaps(x, ave(y, seg, FUN = roll_median))
    lines(raw$x, raw$y, col = adjustcolor(col, alpha.f = 0.35), lwd = 0.5)
    lines(smo$x, smo$y, col = col, lwd = 2)
    a <- summ[summ$compartment == "autosomes" & summ$pair == p, ]
    if (nrow(a)) abline(h = a$dxy_n, col = col, lwd = 1, lty = "42")
  }
  box(bty = "l")
  leg_lab <- c(pick(PAIRNAME, ingroup_pairs, ""), if (has_auto) "Autosome-wide RND")
  # Line legend above the plot; shading legend below the x-axis title. Positions are set in lines
  # of text from the plot edge so that they do not depend on the plot's size.
  ln <- par("csi") / par("pin")[2]                 # one text line as a fraction of plot height
  legend(grconvertX(0, "npc", "user"), grconvertY(1 + 1.3 * ln, "npc", "user"), xjust = 0, yjust = 0,
         xpd = NA, ncol = 2, bty = "n", cex = 0.85,
         text.col = "#191919", seg.len = 2.2, legend = leg_lab,
         col = c(pick(PAIRCOL, ingroup_pairs), if (has_auto) TEXT2),
         lwd = c(rep(2, length(ingroup_pairs)), if (has_auto) 1.2),
         lty = c(rep("solid", length(ingroup_pairs)), if (has_auto) "42"))
  panel_letter(letters_used[2], line = 3.6)
  sh_lab <- c("Neo-PAR (BCCH)", "Ancestral non-PAR", EXCLUDED_STYLE$legend)
  legend(grconvertX(0, "npc", "user"), grconvertY(-3.2 * ln, "npc", "user"), xjust = 0, yjust = 1,
         xpd = NA, ncol = 3, bty = "n", cex = 0.8, text.col = "#191919",
         legend = c(sh_lab[1:2], paste(sh_lab[-(1:2)], "(excluded)")),
         fill = c(SHADE$col[1], "#ffffff", EXCLUDED_STYLE$col), border = "#8c8c8c",
         density = c(-1, -1, EXCLUDED_STYLE$density), angle = c(0, 0, EXCLUDED_STYLE$angle))

  # C: compartment totals with block-bootstrap confidence intervals
  k <- length(ingroup_pairs)
  yr_c <- range(c(summ$dxy_n_lo, summ$dxy_n_hi), na.rm = TRUE)
  par(mar = c(6.2, 4.5, 5, 1))
  plot(NA, xlim = c(0.5, length(comps) + 0.5), ylim = yr_c, xaxt = "n", xlab = "", ylab = "", bty = "l")
  title(ylab = ylab, line = 3.2)
  abline(h = pretty(yr_c), col = "#eeeeee", lwd = 0.8)
  axis(1, at = seq_along(comps), labels = LABEL[comps], tick = TRUE, padj = 0.5)
  for (j in seq_along(ingroup_pairs)) {
    p <- ingroup_pairs[j]
    s <- summ[summ$pair == p, ]
    s <- s[match(comps, s$compartment), ]
    xs <- seq_along(comps) + (j - (k + 1) / 2) * 0.22
    col <- pick(PAIRCOL, p)
    segments(xs, s$dxy_n_lo, xs, s$dxy_n_hi, col = col, lwd = 1.5)
    points(xs, s$dxy_n, pch = 19, col = col, cex = 1.1)
  }
  box(bty = "l")
  panel_letter(letters_used[3], line = 3.6)
}

fig_h <- if (any(W$compartment == "autosomes" & W$chrom %in% auto_chroms)) 12 else 6.5
sel <- W[W$compartment == "autosomes" & W$chrom %in% auto_chroms, ]
if (nrow(sel)) {
  cat("\nPanel A chromosomes (length, Mb): ",
      paste(sprintf("%s = %s (%.1f)", auto_labels[unique(sel$chrom)], unique(sel$chrom),
                    tapply(sel$end, sel$chrom, max)[unique(sel$chrom)] / 1e6), collapse = "; "), "\n", sep = "")
}

png(paste0(out_pref, ".png"), width = 15, height = fig_h, units = "in", res = 300, pointsize = 20)
draw_figure()
invisible(dev.off())

pdf(paste0(out_pref, ".pdf"), width = 15, height = fig_h, pointsize = 20)
draw_figure()
invisible(dev.off())

cat("\nwrote ", out_pref, ".windows.tsv, ", out_pref, ".summary.tsv, ",
    if (!is.null(tests)) paste0(out_pref, ".test.tsv, ") else "",
    out_pref, ".png, ", out_pref, ".pdf\n", sep = "")
