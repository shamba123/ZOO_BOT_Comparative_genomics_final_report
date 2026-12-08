#!/bin/bash
# RECONSTRUCTED from the poster figure code (panels B and D) - check against the original.
# Are ONT indel calls trustworthy? SNPs from the same reads are the yardstick.
#   bash 04_indel_platform_check.sh FCat_joint.vcf.gz shared_callable.bed het   # panel B
#   bash 04_indel_platform_check.sh FCat_joint.vcf.gz shared_callable.bed hom   # panel D
# Complete-case sites only (all three animals genotyped). Sample order must be
# FCat_HiFi WBFC01 WBFC02 (check: bcftools query -l).
#
# het (segregating sites, panel B):
#   The Thai HiFi calls are the accurate baseline. If an Indian cat's ONT indel calls were
#   accurate, its heterozygous indels in each size class would scale with its heterozygous SNPs:
#       expected = Thai het indels x (Indian het SNPs / Thai het SNPs)
#   Reported: (observed - expected) / expected, averaged over the two Indian cats.
#
# hom (fixed differences, panel D):
#   At strictly homozygous sites, the ratio India-shared (011) / Thai-only (100) reflects
#   population history for SNPs. Indels share that history, so their ratio should match;
#   an excess means the same ONT error repeated in both Indian cats.
#
#   + = extra ONT calls, - = missed calls, 0 = indels follow the SNPs.
# Project result (Anna / leopard cat):
#   het: 1 bp +12 / +24%, 2-5 bp -1 / +1%, 6-20 bp -6 / -15%, >20 bp -38 / -37%
#   hom: 1 bp +29 / +69%, 2-5 bp +14 / +23%, 6-20 bp -9 / -10%, >20 bp -51 / -60%
#   -> trust ONT indels only at about 2-20 bp.
set -eo pipefail
VCF=$1; MASK=$2; MODE=${3:-het}
module load bcftools

bcftools view -R "$MASK" -i 'QUAL>=20' -m2 -M2 "$VCF" \
  | bcftools query -f '%REF\t%ALT[\t%GT]\n' \
  | awk -v mode="$MODE" '
    function cls(r, a,   L) { L = length(a) - length(r); if (L < 0) L = -L
      if (L == 0) return 0; if (L == 1) return 1; if (L <= 5) return 2; if (L <= 20) return 3; return 4 }
    function g(x) { gsub(/\|/, "/", x); return x }
    { a = g($3); b = g($4); c = g($5)
      if (a ~ /\./ || b ~ /\./ || c ~ /\./) next                     # complete cases only
      k = cls($1, $2)
      if (mode == "het") { het[1, k] += (a == "0/1"); het[2, k] += (b == "0/1"); het[3, k] += (c == "0/1") }
      else {
        if ((a != "0/0" && a != "1/1") || (b != "0/0" && b != "1/1") || (c != "0/0" && c != "1/1")) next
        p = (a == "1/1") (b == "1/1") (c == "1/1")
        if (p == "011") s[k]++; else if (p == "100") t[k]++ } }
    END {
      split("1 bp,2-5 bp,6-20 bp,>20 bp", N, ",")
      if (mode == "het") {
        printf "class\tThai_het\tWBFC01_het\tWBFC02_het\tdeviation_%%\n"
        printf "SNP\t%d\t%d\t%d\t(yardstick)\n", het[1,0], het[2,0], het[3,0]
        for (k = 1; k <= 4; k++) { d = 0
          for (i = 2; i <= 3; i++) { e = het[1,k] * het[i,0] / het[1,0]; d += 100 * (het[i,k] - e) / e }
          printf "%s\t%d\t%d\t%d\t%+.0f\n", N[k], het[1,k], het[2,k], het[3,k], d / 2 } }
      else {
        r = s[0] / t[0]
        printf "class\tIndia_shared_011\tThai_only_100\tratio\tdeviation_%%\n"
        printf "SNP\t%d\t%d\t%.2f\t(yardstick)\n", s[0], t[0], r
        for (k = 1; k <= 4; k++) printf "%s\t%d\t%d\t%.2f\t%+.0f\n", N[k], s[k], t[k], s[k] / t[k], 100 * (s[k] / t[k] / r - 1) } }'
