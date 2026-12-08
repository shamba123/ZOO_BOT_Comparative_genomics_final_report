#!/bin/bash
#SBATCH --job-name=inv_polarise
#SBATCH --account=baer
#SBATCH --qos=baer
#SBATCH --cpus-per-task=8
#SBATCH --mem=32gb
#SBATCH --time=02:00:00
#SBATCH --output=inv_polarise_%j.log
#
# Which arrangement is ancestral? A sequence-only test, no reads needed.
# For each candidate, cut four pieces out of the Anna assembly - left flank, the first and
# last 3 kb inside the inversion, right flank - and map them to the leopard cat assembly.
#   inside on the SAME strand as the flanks     -> Anna = leopard cat; the Indian arrangement is DERIVED
#   inside on the OPPOSITE strand to the flanks -> Anna is inverted vs leopard cat; the Indian
#                                                  arrangement matches the outgroup = ANCESTRAL
#   sbatch polarise_with_leopardcat.sh            (reads tier1_candidates.bed in this folder)
set -euo pipefail
module load samtools minimap2

ANNA=/orange/baer/shambadeb/ref_data/new_genome_fcat/ncbi_dataset/data/GCF_022837055.1/GCF_022837055.1_UM_Priviv_1.0_genomic.fna
ALC=/orange/baer/shambadeb/ref_data/GCF_016509475.1/GCF_016509475.1_Fcat_Pben_1.1_paternal_pri_genomic.fna
BED=${1:-tier1_candidates.bed}
FL=3000

: > segments.fa
while read -r CHR S E NAME; do
  [ -z "${CHR:-}" ] && continue
  LEN=$(( E - S + 1 ))
  IN=$FL; [ "$LEN" -lt $(( 2 * FL )) ] && IN=$LEN      # small inversions: use the whole inside
  for P in "left:$(( S - FL ))-$(( S - 1 ))" "inner_start:$S-$(( S + IN - 1 ))" \
           "inner_end:$(( E - IN + 1 ))-$E" "right:$(( E + 1 ))-$(( E + FL ))"; do
    samtools faidx "$ANNA" "$CHR:${P#*:}" | sed "1s/.*/>${NAME}|${P%%:*}/" >> segments.fa
  done
done < "$BED"

minimap2 -x asm20 -t 8 --secondary=no "$ALC" segments.fa > segments_vs_alc.paf

# best hit per segment: candidate, piece, leopard cat chromosome, start, end, strand, MAPQ, matches/length
sort -k1,1 -k12,12nr -k10,10nr segments_vs_alc.paf | awk '!seen[$1]++' \
| awk 'BEGIN{OFS="\t"}{split($1,a,"|"); print a[1], a[2], $6, $8, $9, $5, $12, $10"/"$2}' > segments_best_hits.tsv

awk -F'\t' '{ k=$1; st[k,$2]=$6; ch[k,$2]=$3; if(!(k in seen)){ o[++n]=k; seen[k]=1 } }
  END{ print "candidate\tleft\tinner_start\tinner_end\tright\tverdict"
       for(i=1;i<=n;i++){ k=o[i]; L=st[k,"left"]; R=st[k,"right"]; I1=st[k,"inner_start"]; I2=st[k,"inner_end"]
         v="unclear - check segments_best_hits.tsv"
         if(L!="" && L==R && ch[k,"left"]==ch[k,"right"] && I1!=""){
           if(I1==L && (I2=="" || I2==L))      v="Anna = leopard cat -> Indian arrangement DERIVED"
           else if(I1!=L && (I2=="" || I2!=L)) v="Anna inverted vs leopard cat -> Indian arrangement ANCESTRAL" }
         printf "%s\t%s(%s)\t%s\t%s\t%s(%s)\t%s\n", k, L, ch[k,"left"], I1, I2, R, ch[k,"right"], v } }' \
  segments_best_hits.tsv | tee polarisation_verdicts.tsv
