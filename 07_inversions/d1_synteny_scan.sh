#!/bin/bash
#SBATCH --job-name=d1_synteny
#SBATCH --account=baer
#SBATCH --qos=baer
#SBATCH --cpus-per-task=4
#SBATCH --mem=32gb
#SBATCH --time=03:00:00
#SBATCH --output=d1_synteny_%j.log
#
# Where exactly is Carroll et al.'s ~6 Mb D1 inversion (Anna vs leopard cat)?
# Cuts the end of Anna's D1 (NC_062570.1) into 50 kb pieces, maps each to the leopard cat
# assembly, and merges neighbouring pieces into blocks by leopard cat chromosome and strand.
# A block running on the opposite strand to its neighbours = the inverted segment; its first
# and last Anna positions are the breakpoints (to within one 50 kb piece).
#   sbatch d1_synteny_scan.sh            # scans from 90 Mb to the end of D1
#   sbatch d1_synteny_scan.sh 80000000   # or from another start
set -euo pipefail
module load samtools minimap2

ANNA=/orange/baer/shambadeb/ref_data/new_genome_fcat/ncbi_dataset/data/GCF_022837055.1/GCF_022837055.1_UM_Priviv_1.0_genomic.fna
ALC=/orange/baer/shambadeb/ref_data/GCF_016509475.1/GCF_016509475.1_Fcat_Pben_1.1_paternal_pri_genomic.fna
CHR=NC_062570.1
FROM=${1:-90000000}
STEP=50000

[ -s "$ANNA.fai" ] || samtools faidx "$ANNA"
LEN=$(awk -v c=$CHR '$1==c{print $2}' "$ANNA.fai")
echo "$CHR length: $LEN bp; scanning $FROM to end in $STEP bp pieces"

awk -v c=$CHR -v f=$FROM -v L=$LEN -v s=$STEP \
  'BEGIN{for(p=f; p<L; p+=s){ e=p+s; if(e>L) e=L; print c ":" p+1 "-" e }}' > d1_chunks.txt
samtools faidx -r d1_chunks.txt "$ANNA" > d1_chunks.fa
minimap2 -x asm20 -t 4 --secondary=no "$ALC" d1_chunks.fa > d1_chunks_vs_alc.paf

# best confident hit per piece: Anna start, leopard cat chromosome, position, strand, MAPQ, matches/length
sort -k1,1 -k12,12nr -k10,10nr d1_chunks_vs_alc.paf | awk '!seen[$1]++ && $12>=20' \
| awk 'BEGIN{OFS="\t"}{split($1,a,":"); split(a[2],b,"-"); print b[1], $6, $8, $5, $12, $10"/"$2}' \
| sort -k1,1n > d1_chunk_hits.tsv

# merge runs of pieces on the same leopard cat chromosome and strand
awk -v s=$STEP 'BEGIN{OFS="\t"; print "anna_start_Mb","anna_end_Mb","alc_chr","alc_start_Mb","alc_end_Mb","strand","pieces"}
  { key=$2 "|" $4
    if(key!=prev){ if(NR>1) printf "%.2f\t%.2f\t%s\t%.2f\t%.2f\t%s\t%d\n", bs/1e6, be/1e6, pc, as/1e6, ae/1e6, ps, n
                   bs=$1; as=$3; n=0 }
    be=$1+s-1; ae=$3; pc=$2; ps=$4; prev=key; n++ }
  END{ printf "%.2f\t%.2f\t%s\t%.2f\t%.2f\t%s\t%d\n", bs/1e6, be/1e6, pc, as/1e6, ae/1e6, ps, n }' \
  d1_chunk_hits.tsv | tee d1_synteny_blocks.tsv
