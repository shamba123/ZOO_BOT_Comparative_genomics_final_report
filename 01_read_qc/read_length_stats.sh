#!/bin/bash
# Read-length and quality statistics for the three wild cats.
#   bash read_length_stats.sh > read_length_stats.tsv
#
# Thai (HiFi): statistics from the FASTQ (its BAM was made with pbmm2, which drops
#              unmapped reads, so the FASTQ is the complete record).
# WBFC01/02  : statistics from the final BAMs. The FASTQs in FCat_WB_Data hold only the
#              early sequencing batches (~59-61% of the data); the BAMs hold every batch.
#              `samtools fastq -F 0x900` writes each read once (primary + unmapped; secondary
#              0x100 and supplementary 0x800 records skipped), with its full sequence.
set -eo pipefail
source "$(dirname "$0")/../00_setup/config.sh"
module load seqkit samtools

seqkit stats -a -T "$HIFI_FQ" | sed "2s|^[^\t]*|FCat_HiFi|"
for S in WBFC01 WBFC02; do
  B=$BAM_DIR/${S}_NRun.rg.bam
  samtools fastq -F 0x900 -@ 4 "$B" 2>/dev/null | seqkit stats -a -T | sed -n 2p | sed "s|^-|$S|"
done
