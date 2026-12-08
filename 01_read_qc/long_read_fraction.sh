#!/bin/bash
# How much sequence sits in long reads (what a read must exceed to span an SV in one piece).
#   bash long_read_fraction.sh <reads.fastq.gz | reads.bam>
set -eo pipefail
IN=$1
if [[ "$IN" == *.bam ]]; then module load samtools; CMD=(samtools fastq -F 0x900 -@ 4 "$IN"); else CMD=(zcat "$IN"); fi
"${CMD[@]}" 2>/dev/null | awk 'NR%4==2 {n++; L=length($0); t+=L
    if (L>10000) {a++; ab+=L}; if (L>20000) {b++; bb+=L}; if (L>50000) c++}
  END {printf "reads %d | >10kb %d (%.1f%%), %.2f Gb (~%.1fx) | >20kb %d, %.2f Gb (~%.1fx) | >50kb %d\n",
              n, a, 100*a/n, ab/1e9, ab/2.42e9, b, bb/1e9, bb/2.42e9, c}'
