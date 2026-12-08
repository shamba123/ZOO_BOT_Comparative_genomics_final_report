#!/bin/bash
# Step 1 of 2: pull the reads and depth around each inversion candidate.
#   module load samtools
#   bash extract_inversion_reads.sh tier1_candidates.bed inv_reads
# Writes, in the output folder:
#   windows.tsv                    one line per plotting window
#   <window>.reads.tsv             every aligned piece of every read: sample read chr start end strand
#   <window>.depth.tsv             binned depth: sample pos depth
# Then run:  Rscript plot_inversion_reads.R inv_reads
set -euo pipefail

BED=${1:-tier1_candidates.bed}
OUT=${2:-inv_reads}

# ---- set these three to the Anna-mapped BAMs ----
declare -A BAM
BAM[Thai]=/path/to/Fcat_t_aligned.bam
BAM[WBFC01]=/path/to/WBFC01_NRun.bam
BAM[WBFC02]=/path/to/WBFC02_NRun.bam
SAMPLES="Thai WBFC01 WBFC02"

MINQ=20          # minimum mapping quality, for the read and for its supplementary pieces
BIG=200000       # events larger than this are plotted as two breakpoint windows
BPW=5000         # half-width of a breakpoint window
mkdir -p "$OUT"
: > "$OUT/windows.tsv"

for SM in $SAMPLES; do
  [ -s "${BAM[$SM]}" ] || { echo "BAM for $SM not found: ${BAM[$SM]}" >&2; exit 1; }
done

# every aligned piece of every read overlapping the window: the record itself plus each
# same-chromosome entry in its SA tag (so the inverted middle piece is captured even when
# it is a supplementary alignment)
pieces () {   # $1 sample, $2 bam, $3 region
  samtools view -F 0x104 -q $MINQ "$2" "$3" \
  | awk -v s="$1" -v q=$MINQ 'BEGIN{OFS="\t"}
      function reflen(c,   L, n, op){ L=0
        while(match(c, /[0-9]+[MIDNSHP=X]/)){
          n=substr(c, RSTART, RLENGTH-1); op=substr(c, RSTART+RLENGTH-1, 1)
          if(op ~ /[MDN=X]/) L+=n
          c=substr(c, RSTART+RLENGTH) }
        return L }
      { st = (int($2/16)%2 ? "-" : "+")
        print s, $1, $3, $4, $4+reflen($6)-1, st
        for(i=12;i<=NF;i++) if($i ~ /^SA:Z:/){
          n=split(substr($i,6), sa, ";")
          for(j=1;j<=n;j++){ if(sa[j]=="") continue
            split(sa[j], f, ",")
            if(f[1]==$3 && f[5]>=q) print s, $1, f[1], f[2], f[2]+reflen(f[4])-1, f[3] } } }'
}

window () {   # $1 name, $2 chr, $3 from, $4 to, $5 bp1, $6 bp2
  local name=$1 chr=$2 from=$3 to=$4 SM
  [ "$from" -lt 1 ] && from=1
  local bin=$(( (to - from) / 400 )); [ "$bin" -lt 50 ] && bin=50
  printf "%s\t%s\t%s\t%s\t%s\t%s\n" "$name" "$chr" "$from" "$to" "$5" "$6" >> "$OUT/windows.tsv"
  : > "$OUT/$name.reads.tsv"; : > "$OUT/$name.depth.tsv"
  for SM in $SAMPLES; do
    pieces "$SM" "${BAM[$SM]}" "$chr:$from-$to" >> "$OUT/$name.reads.tsv"
    samtools depth -a -Q $MINQ -r "$chr:$from-$to" "${BAM[$SM]}" \
    | awk -v s="$SM" -v w=$bin 'BEGIN{OFS="\t"}{b=int(($2-1)/w); t[b]+=$3; n[b]++}
                               END{for(b in t) print s, b*w+int(w/2), t[b]/n[b]}' \
    | sort -k2,2n >> "$OUT/$name.depth.tsv"
  done
  sort -u -o "$OUT/$name.reads.tsv" "$OUT/$name.reads.tsv"
  echo "  $name: $(cut -f2 "$OUT/$name.reads.tsv" | sort -u | wc -l) reads"
}

while read -r CHR S E NAME; do
  [ -z "${CHR:-}" ] && continue
  LEN=$(( E - S ))
  echo "$NAME ($LEN bp)"
  if [ "$LEN" -le "$BIG" ]; then
    FL=$(( LEN * 3 / 10 )); [ "$FL" -lt 2000 ] && FL=2000
    window "$NAME" "$CHR" $(( S - FL )) $(( E + FL )) "$S" "$E"
  else
    window "${NAME}_left"  "$CHR" $(( S - BPW )) $(( S + BPW )) "$S" "$S"
    window "${NAME}_right" "$CHR" $(( E - BPW )) $(( E + BPW )) "$E" "$E"
  fi
done < "$BED"
echo "done: $OUT/windows.tsv"
