#!/bin/bash
#SBATCH --job-name=align_hifi
#SBATCH --account=baer
#SBATCH --qos=baer
#SBATCH --cpus-per-task=8
#SBATCH --mem=48gb
#SBATCH --time=24:00:00
#SBATCH --output=align_hifi_%j.log
# RECONSTRUCTED from project notes - check against the version run on HiPerGator.
# Thai cat (PacBio HiFi) -> Anna. pbmm2 wraps minimap2 with HiFi settings, sorts, and writes
# the read group. It does not write unmapped reads (use the FASTQ for read statistics).
set -eo pipefail
source "$(dirname "$0")/../00_setup/config.sh"
module load pbmm2 samtools

pbmm2 align "$ANNA_FA" "$HIFI_FQ" "$THAI_BAM" --preset CCS --sort -j 8 \
      --rg '@RG\tID:FCat_HiFi\tSM:FCat_HiFi\tPL:PACBIO'
samtools index "$THAI_BAM"
samtools view -H "$THAI_BAM" | grep '^@RG'
