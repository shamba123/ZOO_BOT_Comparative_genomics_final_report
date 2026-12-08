#!/bin/bash
#SBATCH --job-name=sniffles_alc
#SBATCH --account=baer
#SBATCH --qos=baer
#SBATCH --cpus-per-task=8
#SBATCH --mem=48gb
#SBATCH --time=24:00:00
#SBATCH --output=/orange/baer/shambadeb/FCat_Long_Read/logs/sniffles_alc_%j.log
#
# SVs (including inversions) for the three wild cats on the leopard cat reference, called the
# same way as the Anna call set: per-sample Sniffles2, then a multi-sample merge.
# Use the same Sniffles2 version as the Anna run (2.0.6) so the two call sets are comparable.
set -euo pipefail
module load sniffles bcftools

B=/orange/baer/shambadeb/FCat_Long_Read
REF=/orange/baer/shambadeb/ref_data/GCF_016509475.1/GCF_016509475.1_Fcat_Pben_1.1_paternal_pri_genomic.fna
OUT=$B/sv_analysis_leopc
mkdir -p "$OUT"

for S in FCat_HiFi WBFC01 WBFC02; do
  # if your Sniffles2 build rejects --sample-id, delete it; names then come from the BAM read groups
  sniffles --input "$B/leop_cat_mapping/$S.alc.bam" --reference "$REF" --threads 8 \
           --sample-id "$S" --snf "$OUT/$S.alc.snf" --vcf "$OUT/$S.alc.vcf.gz"
done

sniffles --input "$OUT/FCat_HiFi.alc.snf" "$OUT/WBFC01.alc.snf" "$OUT/WBFC02.alc.snf" \
         --vcf "$OUT/FCat_SV_multi_alc.vcf.gz" --threads 8
[ -f "$OUT/FCat_SV_multi_alc.vcf.gz.tbi" ] || bcftools index -t "$OUT/FCat_SV_multi_alc.vcf.gz"

# same inventory as for the Anna call set, for a side-by-side comparison
bcftools query -f '%INFO/SVTYPE\t%FILTER\n' "$OUT/FCat_SV_multi_alc.vcf.gz" | sort | uniq -c
