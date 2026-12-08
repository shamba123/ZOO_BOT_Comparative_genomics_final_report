#!/bin/bash
# Chromosome-to-chromosome synteny plots with plotsr, from the SyRI outputs of 02 and 03.
#   bash 04_plotsr.sh            (takes a few minutes; fine on a login node or a short srun)
# Output: $SYN_DIR/plots/*.pdf and *.png
set -eo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
source "${CONFIG:-$HERE/synteny.config}"

G=$SYN_DIR/genomes; O=$SYN_DIR/plots; mkdir -p "$O"; cd "$O"

# genomes file: chromosome-length files are much faster than FASTAs
# (line colours avoid the orange used for inversions)
LC=("#2a78d6" "#1b1b1b" "#8f6bc9")
{ printf "#file\tname\ttags\n"
  for i in "${!CHAIN[@]}"; do
      printf "%s\t%s\tft:cl;lw:2;lc:%s\n" "$G/${CHAIN[i]}.chrlen" "${CHAIN[i]}" "${LC[i]}"; done; } > genomes.txt

# plotting order A1 A2 A3 B1 ... F2 X (the leopard cat FASTA stores them A1 B1 C1 D1 ...)
cut -f1 "$G/${CHAIN[0]}.chrlen" | sort -V > chrord.txt

# one --sr per neighbouring pair, in chain order
SR=()
for ((i = 1; i < ${#CHAIN[@]}; i++)); do SR+=(--sr "$SYN_DIR/syri/${CHAIN[i-1]}_vs_${CHAIN[i]}.syri.out"); done

[[ -z "${NO_MODULES:-}" ]] && use_modules $MOD_PYTHON
# markers: our wild-cat regions on the fishing cat (Anna) chromosomes
python3 "$SCRIPTS/make_markers.py" "$SCRIPTS/wildcat_features.tsv" "$G" > markers.bed
# genome-wide views: bars only, no text (labels would overlap at this scale)
sed -E 's/tt:[^;]*;//' markers.bed > markers_notext.bed

[[ -z "${NO_MODULES:-}" ]] && use_modules $MOD_PLOTSR
P=(plotsr "${SR[@]}" --genomes genomes.txt --cfg "$SCRIPTS/plotsr_felid.cfg" -d 300)

# 1. whole genome, chromosomes horizontal and stacked (rearrangements >= 100 kb)
"${P[@]}" --markers markers_notext.bed -s 100000 -R -S 0.5 -W 9 -H 16 -f 9 --chrord chrord.txt -o genome_stacked.pdf
"${P[@]}" --markers markers_notext.bed -s 100000 -R -S 0.5 -W 9 -H 16 -f 9 --chrord chrord.txt -o genome_stacked.png

# 2. whole genome, chromosomes vertical side by side (karyotype layout, like Fig. 2a)
"${P[@]}" --markers markers_notext.bed -s 100000 -R -S 0.6 -W 16 -H 8 -f 9 -v --chrord chrord.txt -o genome_vertical.pdf
"${P[@]}" --markers markers_notext.bed -s 100000 -R -S 0.6 -W 16 -H 8 -f 9 -v --chrord chrord.txt -o genome_vertical.png

# 3. inter-chromosomal mode: all chromosomes of a genome on one line, so any
#    translocation between different chromosomes shows as a crossing ribbon
"${P[@]}" -s 100000 -R --itx -S 0.7 -W 18 -H 5 -f 9 --chrord chrord.txt -o genome_itx.pdf
"${P[@]}" -s 100000 -R --itx -S 0.7 -W 18 -H 5 -f 9 --chrord chrord.txt -o genome_itx.png

# 4. single chromosomes at full resolution (rearrangements >= 10 kb)
for c in D1 B1 D4 E2; do
    awk -v c="$c" 'NR == 1 || $1 == c' markers.bed > "markers_$c.bed"
    "${P[@]}" --markers "markers_$c.bed" --chr "$c" -s 10000 -S 0.5 -W 8 -H 3.5 -f 9 -o "chr_${c}.pdf"
    "${P[@]}" --markers "markers_$c.bed" --chr "$c" -s 10000 -S 0.5 -W 8 -H 3.5 -f 9 -o "chr_${c}.png"
done

# 5. zoom on the D1 inversion and the B1 region (coordinates on the Anna assembly;
#    the end is trimmed to the chromosome length if needed)
zoom() {  # zoom <genome> <chr> <start> <end> <outfile>
    local len; len=$(awk -v c="$2" '$1 == c {print $2}' "$G/$1.chrlen")
    local e=$(( $4 < len ? $4 : len ))
    awk -v c="$2" 'NR == 1 || $1 == c' markers.bed > "markers_$2.bed"
    "${P[@]}" --markers "markers_$2.bed" --reg "$1:$2:$3-$e" -s 10000 -S 0.5 -W 8 -H 3.5 -f 9 -o "$5"
}
zoom Fishing_cat D1 100000000 117000000 zoom_D1.png
zoom Fishing_cat D1 100000000 117000000 zoom_D1.pdf
zoom Fishing_cat B1 148000000 168000000 zoom_B1.png
zoom Fishing_cat B1 148000000 168000000 zoom_B1.pdf

[[ -z "${NO_MODULES:-}" ]] && use_modules $MOD_PYTHON
# 6. karyotype painting, Circos plots and the table of large rearrangements
python3 "$SCRIPTS/synteny_figures.py" --genome-dir "$G" --syri-dir "$SYN_DIR/syri" --out "$O" \
    --chain "${CHAIN[@]}" --min 100000

ls -lh "$O"
