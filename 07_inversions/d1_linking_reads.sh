#!/bin/bash
# Do our three wild cats carry the D1 inversion? Counts reads that switch strand and link
# the two breakpoints, and prints where each piece ends (= exact breakpoint positions).
#   module load samtools
#   bash d1_linking_reads.sh <left_bp> <right_bp> > d1_linking_reads.tsv
# Defaults are the split-read scan cluster (105.2 / 111.1 Mb); use the breakpoints from
# d1_synteny_blocks.tsv once you have them. Window W is generous (+-150 kb) because the
# breakpoints are only known to ~100 kb.
set -euo pipefail
L=${1:-105200000}
R=${2:-111100000}
W=150000
CHR=NC_062570.1
declare -A BAM
BAM[Thai]=/path/to/Fcat_t_aligned.bam      # <- the same three Anna-mapped BAMs as before
BAM[WBFC01]=/path/to/WBFC01_NRun.bam
BAM[WBFC02]=/path/to/WBFC02_NRun.bam

printf "sample\tread\tpiece_at\tstart\tend\tstrand\tpartner_at\tpartner_start\tpartner_end\tpartner_strand\n"
for S in Thai WBFC01 WBFC02; do
  for SIDE in L R; do
    if [ $SIDE = L ]; then C=$L; O=$R; else C=$R; O=$L; fi
    samtools view -F 0x904 -q 20 "${BAM[$S]}" "$CHR:$((C-W))-$((C+W))" \
    | awk -v s=$S -v o=$O -v w=$W -v side=$SIDE 'BEGIN{OFS="\t"}
        function reflen(c,   n, op, L){ L=0
          while(match(c, /[0-9]+[MIDNSHP=X]/)){ n=substr(c,RSTART,RLENGTH-1); op=substr(c,RSTART+RLENGTH-1,1)
            if(op ~ /[MDN=X]/) L+=n; c=substr(c,RSTART+RLENGTH) }
          return L }
        { st=(int($2/16)%2 ? "-" : "+")
          for(i=12;i<=NF;i++) if($i ~ /^SA:Z:/){
            n=split(substr($i,6), sa, ";")
            for(j=1;j<=n;j++){ if(sa[j]=="") continue; split(sa[j], f, ",")
              if(f[1]==$3 && f[3]!=st && f[5]>=20 && f[2]>o-w && f[2]<o+w)
                print s, $1, side, $4, $4+reflen($6)-1, st, (side=="L"?"R":"L"), f[2], f[2]+reflen(f[4])-1, f[3] } } }'
  done
done | sort -u
