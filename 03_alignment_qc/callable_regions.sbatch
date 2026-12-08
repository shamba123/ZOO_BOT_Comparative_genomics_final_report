#!/bin/bash
#SBATCH --job-name=callable
#SBATCH --account=baer
#SBATCH --qos=baer
#SBATCH --cpus-per-task=4
#SBATCH --mem=16gb
#SBATCH --time=06:00:00
#SBATCH --output=callable_%j.log
# RECONSTRUCTED from project notes - check against the version run on HiPerGator.
# Callable regions: 5-25x per sample at MAPQ >= 20, then the intersection of all three.
# All per-sample statistics (heterozygosity, SV density) are computed inside this shared
# mask so that depth differences between the animals cannot drive the comparison.
set -eo pipefail
source "$(dirname "$0")/../00_setup/config.sh"
module load mosdepth bedtools

for B in "$THAI_BAM" "$WBFC01_BAM" "$WBFC02_BAM"; do
  S=$(basename "$B" .rg.bam)
  MOSDEPTH_Q0=LOW MOSDEPTH_Q1=CALLABLE MOSDEPTH_Q2=HIGH \
    mosdepth -t 4 --no-per-base --mapq 20 --quantize 0:5:25: "$S" "$B"
  zcat "$S.quantized.bed.gz" | awk '$4=="CALLABLE" && $1 ~ /^NC_/' | cut -f1-3 > "$S.callable.bed"
done
bedtools intersect -a FCat_t_aligned.callable.bed -b WBFC01_NRun.callable.bed \
  | bedtools intersect -a - -b WBFC02_NRun.callable.bed | sort -k1,1 -k2,2n | bedtools merge > shared_callable.bed
awk '{s += $3 - $2} END {printf "shared callable: %.3f Gb\n", s / 1e9}' shared_callable.bed
