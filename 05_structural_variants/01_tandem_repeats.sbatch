#!/bin/bash
#SBATCH --job-name=trf
#SBATCH --account=baer
#SBATCH --qos=baer
#SBATCH --cpus-per-task=1
#SBATCH --mem=16gb
#SBATCH --time=24:00:00
#SBATCH --output=trf_%j.log
# RECONSTRUCTED from project notes - check against the version run on HiPerGator.
# Tandem-repeat annotation of Anna for Sniffles2 (--tandem-repeats). Inside tandem repeats a
# single SV can align in several equivalent ways; giving Sniffles2 the repeat intervals lets it
# cluster those reads as one event. Project result: 707,927 intervals, 53 Mb (2.2% of genome).
set -eo pipefail
source "$(dirname "$0")/../00_setup/config.sh"
module load trf bedtools

trf "$ANNA_FA" 2 7 7 80 10 50 500 -h -ngs > anna.trf.ngs
awk '/^@/ {chr = substr($1, 2); next} {print chr "\t" $1 - 1 "\t" $2}' anna.trf.ngs \
  | sort -k1,1 -k2,2n | bedtools merge > anna_tandem_repeats.bed
awk '{n++; s += $3 - $2} END {printf "%d intervals, %.1f Mb\n", n, s / 1e6}' anna_tandem_repeats.bed
