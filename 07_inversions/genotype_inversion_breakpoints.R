#!/usr/bin/env Rscript
# Genotype each inversion candidate from the reads at its breakpoints.
#   Rscript genotype_inversion_breakpoints.R inv_reads
# Base R only. Uses the folder written by extract_inversion_reads.sh (no new extraction).
#
# At each breakpoint, per animal:
#   ref_spanning  reads with one aligned piece running straight through the breakpoint
#                 (covering at least FL bp on both sides) = the reference orientation
#   inv_junction  reads that switch strand with a piece ending within JW bp of the breakpoint
#                 = the inverted orientation
#   frac_inverted inv_junction / (ref_spanning + inv_junction)
#     ~0 -> no inversion   ~0.5 -> heterozygous   ~1 -> homozygous inverted
# With ~9x per animal only a few reads cross each breakpoint, so a call needs MIN_N reads;
# trust a homozygous call only with at least 6 crossing reads, all inverted.

args <- commandArgs(trailingOnly = TRUE)
dir <- if (length(args) >= 1) args[1] else "inv_reads"
SAMPLES <- c("Thai", "WBFC01", "WBFC02")
FL <- 300      # bp a straight-through read must cover on each side of the breakpoint
JW <- 1000     # bp tolerance for where a strand-switching read's piece ends
MIN_N <- 4     # fewer crossing reads than this -> "too few reads"

read_tsv <- function(f, cols) {
  if (!file.exists(f) || file.info(f)$size == 0) {
    return(setNames(data.frame(matrix(ncol = length(cols), nrow = 0)), cols))
  }
  read.delim(f, header = FALSE, col.names = cols, stringsAsFactors = FALSE)
}

win <- read_tsv(file.path(dir, "windows.tsv"), c("name", "chr", "from", "to", "bp1", "bp2"))
if (nrow(win) == 0) stop("no windows in ", file.path(dir, "windows.tsv"))
out <- list()

for (k in seq_len(nrow(win))) {
  w <- win[k, ]
  rd <- read_tsv(file.path(dir, paste0(w$name, ".reads.tsv")),
                 c("sample", "read", "chr", "start", "end", "strand"))
  for (bp in unique(c(w$bp1, w$bp2))) {
    for (s in SAMPLES) {
      by <- split(rd[rd$sample == s, ], rd$read[rd$sample == s])
      ref <- sum(vapply(by, function(x) any(x$start <= bp - FL & x$end >= bp + FL), TRUE))
      inv <- sum(vapply(by, function(x) {
        length(unique(x$strand)) > 1 && any(abs(x$start - bp) <= JW | abs(x$end - bp) <= JW)
      }, TRUE))
      n <- ref + inv
      f <- if (n > 0) inv / n else NA
      call <- if (n < MIN_N) "too few reads" else if (f < 0.15) "no inversion" else
              if (f > 0.85) "homozygous inverted" else "heterozygous"
      out[[length(out) + 1]] <- data.frame(window = w$name, breakpoint = bp, sample = s,
                                           ref_spanning = ref, inv_junction = inv,
                                           frac_inverted = round(f, 2), call = call)
    }
  }
}

res <- do.call(rbind, out)
write.table(res, file.path(dir, "inversion_breakpoint_genotypes.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
cat("wrote", file.path(dir, "inversion_breakpoint_genotypes.tsv"), "\n")
print(res, row.names = FALSE)
