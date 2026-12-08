#!/bin/bash
#SBATCH --job-name=syri_anna_felis
#SBATCH --account=bot4935
#SBATCH --qos=bot4935
#SBATCH --mail-type=END,FAIL
#SBATCH --cpus-per-task=12
#SBATCH --mem=96gb
#SBATCH --time=48:00:00
#SBATCH --output=syri_anna_felis_%j.log
# Anna (reference, as already strand-fixed against the leopard cat) vs house cat OcraZ1 (query).
# Using Anna's oriented copy keeps her coordinates identical in both comparisons, so the two
# SyRI outputs chain together in plotsr: leopard cat -> Anna -> house cat.
set -eo pipefail
S=/blue/bot4935/sbasu/Test
D=/orange/baer/shambadeb/synteny_file
source "$S/synteny.config"
REF=$D/genomes/Fishing_cat.oriented.fa
P=Fishing_cat_vs_Domestic_cat

# house cat chromosomes, renamed A1..X (separate folder so the existing files stay untouched)
module purge; module load python
python3 "$S/prep_chroms.py" "$D/genomes_felis" Fishing_cat="$ANNA_FA" Domestic_cat="$FELIS_FA"
cp "$D"/genomes_felis/Domestic_cat.{fa,chrlen,chrmap.tsv} "$D/genomes/"

# strand check of the house cat against Anna
module purge; module load minimap2 python
minimap2 -x asm20 -t "$SLURM_CPUS_PER_TASK" -I 4G "$REF" "$D/genomes/Domestic_cat.fa" > "$D/align/$P.quick.paf"
python3 "$S/orient_query.py" "$D/align/$P.quick.paf" "$D/genomes/Domestic_cat.fa" "$D/genomes/Domestic_cat.oriented"
column -t "$D/genomes/Domestic_cat.oriented.orientation.tsv"

# alignment (SAM) and SyRI
minimap2 -ax asm20 --eqx -t "$SLURM_CPUS_PER_TASK" -I 4G "$REF" "$D/genomes/Domestic_cat.oriented.fa" > "$D/align/$P.sam"
[[ -s "$D/align/$P.sam" ]] || { echo "ERROR: SAM is empty or missing"; exit 1; }
module purge; module load syri/1.5.4
cd "$D/syri"
syri -c "$D/align/$P.sam" -r "$REF" -q "$D/genomes/Domestic_cat.oriented.fa" -F S --prefix "$P." --nc 6 --nosnp --lf "$P.syri.log"
awk '$11 ~ /^(SYN|INV|TRANS|INVTR|DUP|INVDP)$/ {n[$11]++; s[$11] += $3 - $2 + 1} END {for (k in n) printf "%s\t%d\t%.1f Mb\n", k, n[k], s[k] / 1e6}' "$P.syri.out" | sort | tee "$P.summary.tsv"
