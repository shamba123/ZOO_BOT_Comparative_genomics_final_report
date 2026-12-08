#!/bin/bash
#SBATCH --job-name=sniffles_anna
#SBATCH --account=baer
#SBATCH --qos=baer
#SBATCH --cpus-per-task=8
#SBATCH --mem=48gb
#SBATCH --time=24:00:00
#SBATCH --output=sniffles_anna_%j.log
# Structural variants on Anna: per-sample Sniffles2 candidates (.snf), then one multi-sample
# merge. Mirrors 06_reference_bias_leopard_cat/sniffles_leopardcat.sbatch.
# A .snf is a permissive per-sample candidate set, not a result: weak evidence in one animal
# can be confirmed by another at the merge, which is what makes ~10x usable.
set -euo pipefail
source "$(dirname "$0")/../00_setup/config.sh"
module load sniffles2/2.0.6 bcftools          # NOT sniffles/1.0.x (different program)
sniffles --version | grep -q "2\.0" || { echo "wrong Sniffles version"; exit 1; }

OUT=$PROJECT/sv_analysis; mkdir -p "$OUT"
TR=anna_tandem_repeats.bed                    # from 01_tandem_repeats.sbatch

declare -A BAM=( [FCat_HiFi]=$THAI_BAM [WBFC01]=$WBFC01_BAM [WBFC02]=$WBFC02_BAM )
for S in FCat_HiFi WBFC01 WBFC02; do
  sniffles --input "${BAM[$S]}" --reference "$ANNA_FA" --tandem-repeats "$TR" --threads 8 \
           --sample-id "$S" --snf "$OUT/$S.snf" --vcf "$OUT/$S.vcf.gz"
done

sniffles --input "$OUT/FCat_HiFi.snf" "$OUT/WBFC01.snf" "$OUT/WBFC02.snf" \
         --reference "$ANNA_FA" --vcf "$OUT/FCat_SV_multi.vcf.gz" --threads 8
[ -f "$OUT/FCat_SV_multi.vcf.gz.tbi" ] || bcftools index -t "$OUT/FCat_SV_multi.vcf.gz"
