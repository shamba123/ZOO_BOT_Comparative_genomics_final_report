#!/bin/bash
#SBATCH --job-name=remap_alc
#SBATCH --account=baer
#SBATCH --qos=baer
#SBATCH --cpus-per-task=8
#SBATCH --mem=48gb
#SBATCH --time=48:00:00
#SBATCH --output=remap_alc_%j.log
# RECONSTRUCTED from project notes - check against the version run on HiPerGator.
# Reference-bias control: remap all three wild cats to the Asian leopard cat.
# Anna descends from Sri Lankan, Thai and Cambodian founders and has no Indian ancestry, so on
# Anna the Thai cat may look artificially "close" and the Indian cats carry extra differences.
# The leopard cat is an outgroup roughly equidistant from all three, so any result that holds
# on both references is not an artefact of Anna's ancestry.
# Fcat_Pben_1.1_paternal_pri was chosen over the ONT-hybrid GCA_005406085.2 (contig N50 20 kb).
set -eo pipefail
source "$(dirname "$0")/../00_setup/config.sh"
module load minimap2 samtools
mkdir -p "$ALC_BAM_DIR"

# HiFi: from the raw FASTQ (the Anna BAM made by pbmm2 has no unmapped reads)
minimap2 -ax map-hifi -t 8 -R '@RG\tID:FCat_HiFi\tSM:FCat_HiFi\tPL:PACBIO' "$ALC_FA" "$HIFI_FQ" \
  | samtools sort -@ 4 -m 2G -o "$ALC_BAM_DIR/FCat_HiFi.alc.bam" -
# ONT: reads back out of the Anna BAMs (they keep unmapped reads and every batch)
for S in WBFC01 WBFC02; do
  samtools fastq -F 0x900 -@ 4 "$BAM_DIR/${S}_NRun.rg.bam" \
    | minimap2 -ax map-ont -L -Y -t 8 -R "@RG\tID:$S\tSM:$S\tPL:ONT" "$ALC_FA" - \
    | samtools sort -@ 4 -m 2G -o "$ALC_BAM_DIR/$S.alc.bam" -
done
for B in "$ALC_BAM_DIR"/*.alc.bam; do samtools index "$B"; done
# Small variants on the leopard cat: the same DeepVariant + GLnexus scripts (04_small_variants)
# with REF and BAM paths pointed here; GLnexus was run in per-chromosome chunks.
