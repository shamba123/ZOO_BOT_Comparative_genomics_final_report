#!/bin/bash
# First look at a multi-sample Sniffles2 VCF: counts by type, size, filter and carrier pattern.
#   bash 03_sv_inventory.sh FCat_SV_multi.vcf.gz
# Carrier pattern = three 0/1 digits in VCF sample order (check with bcftools query -l);
# e.g. 011 = both Indian cats, not the Thai cat, when the order is FCat_HiFi WBFC01 WBFC02.
set -eo pipefail
VCF=$1
module load bcftools
echo "== samples"; bcftools query -l "$VCF" | tr '\n' ' '; echo
echo "== records by SVTYPE and FILTER"
bcftools query -f '%INFO/SVTYPE\t%FILTER\n' "$VCF" | sort | uniq -c
echo "== size (|SVLEN|), PASS, non-BND"
bcftools query -i 'FILTER="PASS" && INFO/SVTYPE!="BND"' -f '%INFO/SVLEN\n' "$VCF" \
  | awk '{print ($1 < 0 ? -$1 : $1)}' | sort -n \
  | awk '{a[NR] = $1} END {printf "n %d  median %d  max %d\n", NR, a[int(NR/2)+1], a[NR]}'
echo "== carrier pattern (PASS, >= 50 bp, non-BND)"
bcftools query -i 'FILTER="PASS" && INFO/SVTYPE!="BND" && abs(INFO/SVLEN)>=50' -f '[%GT\t]\n' "$VCF" \
  | awk '{p = ""; for (i = 1; i <= 3; i++) p = p ($i ~ /1/ ? 1 : 0); n[p]++} END {for (k in n) print k, n[k]}' | sort
