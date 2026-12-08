#!/bin/bash
# How did each inversion form? Looks for inverted repeats shared by the two breakpoints.
#   module load samtools ncbi_blast
#   bash breakpoint_flank_repeats.sh tier1_candidates.bed > breakpoint_repeats.tsv
# Takes +-2 kb around each breakpoint from the Anna assembly and BLASTs one against the other.
#   long inverted matches (hundreds of bp+, high identity) -> repeat-mediated (NAHR): can recur,
#                                                             so the same inversion may arise twice
#   no inverted match, or only a few bp                    -> NHEJ-type: a single origin, so all
#                                                             carriers share one ancestral event
# Inversions under 4 kb are skipped: their two windows overlap and would just match themselves.
ANNA=/orange/baer/shambadeb/ref_data/new_genome_fcat/ncbi_dataset/data/GCF_022837055.1/GCF_022837055.1_UM_Priviv_1.0_genomic.fna
BED=${1:-tier1_candidates.bed}
W=2000
printf "candidate\tleft_start\tleft_end\tright_start\tright_end\tlength\tpct_identity\tevalue\n"
while read -r CHR S E NAME; do
  [ -z "${CHR:-}" ] && continue
  [ $(( E - S )) -lt $(( 2 * W )) ] && { printf "%s\tskipped: under %d bp\n" "$NAME" $(( 2 * W )); continue; }
  samtools faidx "$ANNA" "$CHR:$(( S - W ))-$(( S + W ))" > _l.fa
  samtools faidx "$ANNA" "$CHR:$(( E - W ))-$(( E + W ))" > _r.fa
  HITS=$(blastn -query _l.fa -subject _r.fa -evalue 1e-10 \
           -outfmt "6 qstart qend sstart send length pident evalue" | awk '$3 > $4')   # minus strand only
  if [ -z "$HITS" ]; then printf "%s\tno inverted repeat\n" "$NAME"
  else echo "$HITS" | awk -v n="$NAME" 'BEGIN{OFS="\t"}{print n, $1, $2, $4, $3, $5, $6, $7}'; fi
done < "$BED"
rm -f _l.fa _r.fa
