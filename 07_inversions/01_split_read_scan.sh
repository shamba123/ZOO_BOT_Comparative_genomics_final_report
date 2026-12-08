#!/bin/bash
# RECONSTRUCTED from the project's split-read inversion scan - check against the version run.
# Genome-wide scan for inversion junctions, independent of Sniffles2.
#   bash 01_split_read_scan.sh > split_read_bins.tsv
# A read crossing an inversion breakpoint aligns in two pieces on opposite strands of the same
# chromosome (primary + SA tag). For every such read with pieces 1 kb - 10 Mb apart, record the
# 100 kb bins of the two pieces. A real inversion gives the same bin pair in several reads,
# and in more than one animal if it is shared.
# Tier 1 (tier1_candidates.bed): both Indian cats >= 4 split reads, Thai cat 0.
set -eo pipefail
source "$(dirname "$0")/../00_setup/config.sh"
module load samtools
BIN=100000

for B in "$THAI_BAM" "$WBFC01_BAM" "$WBFC02_BAM"; do
  S=$(basename "$B" .rg.bam)
  samtools view -F 0x904 -q 20 "$B" | awk -v s="$S" -v bin=$BIN -F'\t' '
    { sa = ""; for (i = 12; i <= NF; i++) if ($i ~ /^SA:Z:/) sa = substr($i, 6)
      if (sa == "") next
      st = (int($2 / 16) % 2 ? "-" : "+")
      n = split(sa, A, ";")
      for (k = 1; k < n; k++) { split(A[k], f, ",")
        if (f[1] != $3 || f[3] == st || f[5] < 20) continue          # same chromosome, opposite strand, MAPQ >= 20
        d = f[2] - $4; if (d < 0) d = -d
        if (d < 1000 || d > 10000000) continue
        b1 = int($4 / bin); b2 = int(f[2] / bin); if (b1 > b2) { t = b1; b1 = b2; b2 = t }
        print s "\t" $3 "\t" b1 "\t" b2 } }'
done | sort | uniq -c | awk '{print $2 "\t" $3 "\t" $4 "\t" $5 "\t" $1}' \
  | awk 'BEGIN {print "sample\tchr\tbin1\tbin2\tsplit_reads"} {print}'
