#!/bin/bash
#SBATCH --job-name=qualimap
#SBATCH --account=baer
#SBATCH --qos=baer
#SBATCH --cpus-per-task=8
#SBATCH --mem=32gb
#SBATCH --time=24:00:00
#SBATCH --output=qualimap_%j.log
# RECONSTRUCTED from project notes - check against the version run on HiPerGator.
# Mapping quality, coverage distribution and error profile per BAM.
# Qualimap loads mapped reads only, so "100% mapped" in its summary is expected;
# use samtools flagstat for the true mapped/unmapped split.
set -eo pipefail
source "$(dirname "$0")/../00_setup/config.sh"
module load qualimap/2.1.2 samtools

for B in "$THAI_BAM" "$WBFC01_BAM" "$WBFC02_BAM"; do
  S=$(basename "$B" .rg.bam)
  qualimap bamqc -bam "$B" -outdir "${S}_qc_report" -nt 8 --java-mem-size=24G -outformat HTML
  samtools flagstat -@ 4 "$B" > "${S}.flagstat.txt"
done
# Keep each *_qc_report/ folder whole: the HTML refers to its images by relative path.
# raw_data_qualimapReport/genome_fraction_coverage.txt holds the % of genome at each depth.
