#!/usr/bin/env Rscript
# Step 2 of 2: read-level pictures of each inversion candidate, Samplot-style.
#   Rscript plot_inversion_reads.R inv_reads
# Base R only, no packages. Reads the folder written by extract_inversion_reads.sh and writes:
#   <window>.png                      one picture per window, three animals stacked
#   inversion_read_summary.tsv        read counts per window and animal
#
# How to read a picture: each horizontal line is one read; coloured pieces are where its
# parts align (blue = + strand, orange = - strand), joined by a thin grey line. A real
# inversion shows reads that run + outside the dashed breakpoints and - between them.
# Pieces of opposite strand lying on top of each other are more likely an ONT fold-back
# read than an inversion.

args <- commandArgs(trailingOnly = TRUE)
dir <- if (length(args) >= 1) args[1] else "inv_reads"
SAMPLES <- c("Thai", "WBFC01", "WBFC02")
MAX_READS <- 40            # unsplit reads drawn per animal; informative reads always shown
COL_PLUS <- "#2a78d6"; COL_MINUS <- "#eb6834"; COL_PLAIN <- "#c9c8c3"; COL_BP <- "#b2182b"

read_tsv <- function(f, cols) {
  if (!file.exists(f) || file.info(f)$size == 0) {
    return(setNames(data.frame(matrix(ncol = length(cols), nrow = 0)), cols))
  }
  read.delim(f, header = FALSE, col.names = cols, stringsAsFactors = FALSE)
}

win <- read_tsv(file.path(dir, "windows.tsv"), c("name", "chr", "from", "to", "bp1", "bp2"))
if (nrow(win) == 0) stop("no windows in ", file.path(dir, "windows.tsv"))
summary_rows <- list()

for (k in seq_len(nrow(win))) {
  w <- win[k, ]
  rd <- read_tsv(file.path(dir, paste0(w$name, ".reads.tsv")),
                 c("sample", "read", "chr", "start", "end", "strand"))
  dp <- read_tsv(file.path(dir, paste0(w$name, ".depth.tsv")), c("sample", "pos", "depth"))
  xl <- c(w$from, w$to)

  png(file.path(dir, paste0(w$name, ".png")), width = 2000, height = 1750, res = 170)
  layout(matrix(1:6, ncol = 1), heights = rep(c(1, 3), 3))
  par(oma = c(1.8, 0, 2.6, 0), cex.axis = 0.85)

  for (s in SAMPLES) {
    r <- rd[rd$sample == s, ]
    d <- dp[dp$sample == s, ]
    d <- d[order(d$pos), ]

    # one entry per read; classify by its aligned pieces
    by <- split(r, r$read)
    ov <- vapply(by, function(x) any(x$end >= w$from & x$start <= w$to), TRUE)
    by <- by[ov]
    cls <- vapply(by, function(x) {
      if (length(unique(x$strand)) > 1) "switch" else if (nrow(x) > 1) "split" else "plain"
    }, "")
    n_sw <- sum(cls == "switch"); n_sp <- sum(cls == "split"); n_all <- length(by)
    mean_dp <- if (nrow(d)) mean(d$depth) else NA
    summary_rows[[length(summary_rows) + 1]] <- data.frame(
      window = w$name, sample = s, reads = n_all, strand_switch = n_sw,
      split_same_strand = n_sp, mean_depth = round(mean_dp, 1))

    # ---- depth strip ----
    par(mar = c(0.3, 6, 1.7, 1))
    ymax <- max(c(d$depth, 1), na.rm = TRUE) * 1.15
    plot(NA, xlim = xl, ylim = c(0, ymax), xaxt = "n", las = 1, ylab = "depth",
         xlab = "", bty = "n")
    if (nrow(d)) polygon(c(d$pos[1], d$pos, d$pos[nrow(d)]), c(0, d$depth, 0),
                         col = "#d9d8d3", border = "#8a8984")
    abline(v = c(w$bp1, w$bp2), lty = 2, col = COL_BP)
    mtext(sprintf("%s    strand-switch reads: %d    split, same strand: %d    reads: %d    mean depth: %.1fx",
                  s, n_sw, n_sp, n_all, mean_dp), side = 3, adj = 0, line = 0.25, cex = 0.8, font = 2)

    # ---- reads: strand-switching first, then same-strand splits, then a sample of plain reads ----
    inf <- head(c(which(cls == "switch"), which(cls == "split")), 2 * MAX_READS)
    pl <- which(cls == "plain")
    room <- max(0, MAX_READS - length(inf))
    if (length(pl) > room) pl <- pl[unique(round(seq(1, length(pl), length.out = room)))]
    ord <- c(inf, pl)
    n <- length(ord)

    last <- identical(s, SAMPLES[length(SAMPLES)])
    par(mar = c(if (last) 2.6 else 0.3, 6, 0.3, 1))
    plot(NA, xlim = xl, ylim = c(max(n, 1) + 0.5, 0.5), xaxt = "n", yaxt = "n",
         ylab = "reads", xlab = "", bty = "n")
    abline(v = c(w$bp1, w$bp2), lty = 2, col = COL_BP)
    lw <- if (n > 25) 3 else 5
    for (i in seq_len(n)) {
      x <- by[[ord[i]]]
      x <- x[order(x$start), ]
      if (nrow(x) > 1) {
        segments(max(min(x$start), w$from), i, min(max(x$end), w$to), i, col = "#8a8984", lwd = 0.6)
      }
      x <- x[x$end >= w$from & x$start <= w$to, ]
      if (nrow(x) == 0) next
      col <- if (cls[ord[i]] == "plain") COL_PLAIN else ifelse(x$strand == "+", COL_PLUS, COL_MINUS)
      segments(pmax(x$start, w$from), i, pmin(x$end, w$to), i, col = col, lwd = lw, lend = 1)
    }
    if (last) {
      at <- pretty(xl)
      axis(1, at = at, labels = format(at, big.mark = ",", scientific = FALSE))
    }
  }

  mtext(sprintf("%s    %s:%s-%s", w$name, w$chr,
                format(w$from, big.mark = ","), format(w$to, big.mark = ",")),
        outer = TRUE, side = 3, line = 0.9, font = 2)
  mtext("blue = + strand piece    orange = - strand piece    grey = unsplit read    dashed red = called breakpoints",
        outer = TRUE, side = 1, line = 0.5, cex = 0.75)
  dev.off()
  cat("wrote", file.path(dir, paste0(w$name, ".png")), "\n")
}

sm <- do.call(rbind, summary_rows)
write.table(sm, file.path(dir, "inversion_read_summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("wrote", file.path(dir, "inversion_read_summary.tsv"), "\n")
print(sm, row.names = FALSE)
