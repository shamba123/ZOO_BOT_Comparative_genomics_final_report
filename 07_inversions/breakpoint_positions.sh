#!/bin/bash
# Exact breakpoint positions from the strand-switching reads you already extracted.
#   bash breakpoint_positions.sh inv_reads > breakpoint_positions.tsv
# For every strand-switching read, takes the end of an aligned piece nearest the called
# breakpoint (within JW bp), then reports per animal the median position, its offset from
# the Sniffles2 call, and the spread. Tight spreads (a few bp) = a precise, single breakpoint.
DIR=${1:-inv_reads}
JW=2000
printf "window\tcalled_bp\tsample\tn_reads\tmedian_pos\toffset_bp\tspread_bp\n"
while IFS=$'\t' read -r NAME CHR FROM TO BP1 BP2; do
  for BP in $(printf "%s\n%s\n" "$BP1" "$BP2" | sort -u); do
    awk -F'\t' -v bp="$BP" -v jw=$JW '
      { k=$1 "\t" $2; st[k]=st[k] $6; n[k]++; s[k,n[k]]=$4; e[k,n[k]]=$5 }
      END{ for(k in n){
             if(st[k] !~ /[+]/ || st[k] !~ /-/) continue        # keep strand-switching reads only
             split(k, kk, "\t"); best=""; bd=jw+1
             for(i=1;i<=n[k];i++) for(t=0;t<2;t++){
               p=(t ? e[k,i] : s[k,i]); d=p-bp; if(d<0) d=-d
               if(d<bd){ bd=d; best=p } }
             if(best!="") print kk[1] "\t" best } }' "$DIR/$NAME.reads.tsv" \
    | sort -k1,1 -k2,2n \
    | awk -F'\t' -v name="$NAME" -v bp="$BP" '
        { v[$1, ++c[$1]] = $2 }
        END{ for(sm in c){ m=c[sm]
               printf "%s\t%d\t%s\t%d\t%d\t%+d\t%d\n", name, bp, sm, m, v[sm,int((m+1)/2)],
                      v[sm,int((m+1)/2)]-bp, v[sm,m]-v[sm,1] } }' | sort -k3,3
  done
done < "$DIR/windows.tsv"
