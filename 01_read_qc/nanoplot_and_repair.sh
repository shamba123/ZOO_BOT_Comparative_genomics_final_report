#!/bin/bash
# RECONSTRUCTED from project notes - check against the version run on HiPerGator.
# ONT read QC (NanoPlot) and repair of malformed FASTQ records.
#   bash nanoplot_and_repair.sh
# LongQC was tried first but its entry point differed between module versions; NanoPlot was
# used instead. Some ONT FASTQ records had SEQ/QUAL length mismatches, which surfaced later as
# "samtools sort: truncated file"; BBMap repair.sh fixed them before alignment.
set -eo pipefail
source "$(dirname "$0")/../00_setup/config.sh"
cd "$ONT_DIR"

module load bbmap
for S in WBFC01 WBFC02; do
  repair.sh in=$S.fastq.gz out=$S.fixed.fastq.gz repair=f
  ls -lh $S.fixed.fastq.gz        # a failed repair once wrote a ~20-byte file: check the size
done

module load nanoplot
for S in WBFC01 WBFC02; do        # one report per sample (passing both files pools them)
  NanoPlot --fastq $S.fastq.gz --threads 8 --outdir nanoplot_$S
done
