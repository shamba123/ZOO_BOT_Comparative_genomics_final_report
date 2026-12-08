#!/bin/bash
# Per-chromosome depth and breadth; sex from X depth relative to the autosomes.
#   bash coverage_and_sex.sh
# Cheap (needs only the BAM index) and catches sex, aneuploidy, large CNVs and contamination
# before any variant caller runs. A male (hemizygous X) shows X depth ~0.5x the autosomes.
set -eo pipefail
source "$(dirname "$0")/../00_setup/config.sh"
module load samtools

for B in "$THAI_BAM" "$WBFC01_BAM" "$WBFC02_BAM"; do
  S=$(basename "$B" .rg.bam)
  samtools coverage "$B" > "$S.coverage.tsv"
  awk -v s="$S" -v x="$ANNA_X" -v mt="$ANNA_MT" -F'\t' '
    $1 ~ /^NC_/ && $1 != x && $1 != mt { d += $7 * $3; L += $3; b += $6 * $3 }
    $1 == x  { xd = $7 }
    $1 == mt { mtd = $7 }
    END { auto = d / L
          printf "%s\tautosomal_depth %.2f\tbreadth %.1f%%\tX/auto %.2f (%s)\tmito_depth %.1f\n",
                 s, auto, b / L, xd / auto, (xd / auto < 0.75 ? "male" : "female"), mtd }' "$S.coverage.tsv"
done
