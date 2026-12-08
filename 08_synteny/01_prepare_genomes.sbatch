#!/bin/bash
#SBATCH --job-name=syn_prep
#SBATCH --account=bot4935
#SBATCH --qos=bot4935
#SBATCH --cpus-per-task=12
#SBATCH --mem=96gb
#SBATCH --time=06:00:00
#SBATCH --output=syn_prep_%j.log
# Leopard cat (reference) and Anna (query): chromosomes only, renamed A1..X, and Anna's
# chromosomes reverse-complemented where her assembly stores them the other way round.
# SyRI needs matching names and matching strand; otherwise a chromosome stored backwards
# is reported as one chromosome-long inversion.
set -eo pipefail
source "/blue/bot4935/sbasu/Test/synteny.config"
mkdir -p "$SYN_DIR"/{genomes,align,syri}

use_modules $MOD_PYTHON
args=(Leopard_cat="$ALC_FA" Fishing_cat="$ANNA_FA")
for a in "${CHR_ALIAS[@]}"; do args+=(--alias "$a"); done
python3 "$SCRIPTS/prep_chroms.py" "$SYN_DIR/genomes" "${args[@]}"

use_modules $MOD_ALIGN $MOD_PYTHON
P=Leopard_cat_vs_Fishing_cat
minimap2 -x asm20 -t "$SLURM_CPUS_PER_TASK" -I 4G "$SYN_DIR/genomes/Leopard_cat.fa" "$SYN_DIR/genomes/Fishing_cat.fa" > "$SYN_DIR/align/$P.quick.paf"
python3 "$SCRIPTS/orient_query.py" "$SYN_DIR/align/$P.quick.paf" "$SYN_DIR/genomes/Fishing_cat.fa" "$SYN_DIR/genomes/Fishing_cat.oriented"
column -t "$SYN_DIR/genomes/Fishing_cat.oriented.orientation.tsv"
