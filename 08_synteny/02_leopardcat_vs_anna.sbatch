#!/bin/bash
#SBATCH --job-name=syri_alc_anna
#SBATCH --account=bot4935
#SBATCH --qos=bot4935
#SBATCH --mail-type=END,FAIL
#SBATCH --cpus-per-task=12
#SBATCH --mem=96gb
#SBATCH --time=48:00:00
#SBATCH --output=syri_alc_anna_%j.log
# Leopard cat (reference) vs Anna (query, strand-fixed): whole-genome alignment, then SyRI.
# SAM, not BAM: a BAM record holds at most 65,535 CIGAR operations and whole-chromosome
# alignments exceed it. SyRI 1.5.4 cannot read PAF.
set -eo pipefail
D=/orange/baer/shambadeb/synteny_file
REF=$D/genomes/Leopard_cat.fa
QRY=$D/genomes/Fishing_cat.oriented.fa
P=Leopard_cat_vs_Fishing_cat
SAM=$D/align/$P.sam

module purge; module load minimap2
minimap2 -ax asm20 --eqx -t "$SLURM_CPUS_PER_TASK" -I 4G "$REF" "$QRY" > "$SAM"
[[ -s "$SAM" ]] || { echo "ERROR: SAM is empty or missing"; exit 1; }

module purge; module load syri/1.5.4
cd "$D/syri"
syri -c "$SAM" -r "$REF" -q "$QRY" -F S --prefix "$P." --nc 6 --nosnp --lf "$P.syri.log"

awk '$11 ~ /^(SYN|INV|TRANS|INVTR|DUP|INVDP)$/ {n[$11]++; s[$11] += $3 - $2 + 1} END {for (k in n) printf "%s\t%d\t%.1f Mb\n", k, n[k], s[k] / 1e6}' "$P.syri.out" | sort | tee "$P.summary.tsv"
