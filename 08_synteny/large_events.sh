#!/bin/bash
# List every rearrangement >= 100 kb in a SyRI output, largest first.
#   bash large_events.sh Leopard_cat_vs_Fishing_cat.syri.out
awk -F'\t' '$11 ~ /^(INV|INVTR|TRANS|DUP|INVDP)$/ && ($3-$2) >= 100000 {
    printf "%s\tref %s:%s-%s\tqry %s:%s-%s\t%.2f Mb\n", $11,$1,$2,$3,$6,$7,$8,($3-$2+1)/1e6 }' "$1" \
  | sort -t$'\t' -k4,4gr
