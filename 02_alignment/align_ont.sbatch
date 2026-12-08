#!/bin/bash
#SBATCH --job-name=align_ont
#SBATCH --account=baer
#SBATCH --qos=baer
#SBATCH --cpus-per-task=8
#SBATCH --mem=48gb
#SBATCH --time=48:00:00
#SBATCH --output=align_ont_%j.log
# RECONSTRUCTED from project notes - check against the version run on HiPerGator.
# Indian cats (ONT R10.4.1) -> Anna, all sequencing batches merged ("NRun").
#   -ax map-ont : ONT preset, SAM output
#   -L          : very long CIGARs go to the CG tag (reads with > 65,535 operations)
#   -Y          : soft-clip supplementary alignments, so split reads keep their full sequence
#   -R          : read group, so every downstream tool sees the sample name (avoids reheadering)
# Unmapped reads are kept in the BAM.
set -eo pipefail
source "$(dirname "$0")/../00_setup/config.sh"
module load minimap2 samtools

for S in WBFC01 WBFC02; do
  FQ=$ONT_DIR/${S}_NRun.fastq.gz          # <- all batches for this animal, after repair.sh
  OUT=$BAM_DIR/${S}_NRun.rg.bam
  minimap2 -ax map-ont -L -Y -t 8 -R "@RG\tID:$S\tSM:$S\tPL:ONT" "$ANNA_FA" "$FQ" \
    | samtools sort -@ 4 -m 2G -o "$OUT" -
  samtools index "$OUT"
done
