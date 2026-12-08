#!/usr/bin/env python3
"""
SyRI needs each pair of matching chromosomes to be on the same strand. If an assembly
stored a whole chromosome the other way round, SyRI sees one giant 'inversion' and can crash.

This reads a quick minimap2 PAF (query = the genome to check, target = the reference),
finds for each query chromosome the reference chromosome it matches best and which strand
most of the matched bases are on, and reverse-complements chromosomes that are mostly '-'.

    python3 orient_query.py quick.paf query.fa out_prefix

Writes:
  out_prefix.orientation.tsv   query_chr, best_ref_chr, matched_bp, frac_minus, flipped
  out_prefix.fa                query genome with flipped chromosomes reverse-complemented
                               (a symlink to query.fa when nothing needs flipping)
"""
import os
import sys
from collections import defaultdict

MIN_MAPQ = 20
COMP = str.maketrans("ACGTNacgtnRYKMSWBDHVrykmswbdhv", "TGCANtgcanYRMKSWVHDByrmkswvhdb")

paf, qfa, prefix = sys.argv[1:4]

bp = defaultdict(lambda: defaultdict(lambda: [0, 0]))      # q -> ref -> [plus, minus]
for line in open(paf):
    f = line.split("\t")
    if int(f[11]) < MIN_MAPQ:
        continue
    q, strand, t, matches = f[0], f[4], f[5], int(f[9])
    bp[q][t][0 if strand == "+" else 1] += matches

flip = set()
with open(prefix + ".orientation.tsv", "w") as out:
    out.write("query_chr\tbest_ref_chr\tmatched_bp\tfrac_minus\tflipped\n")
    for q in sorted(bp):
        t, (p, m) = max(bp[q].items(), key=lambda kv: sum(kv[1]))
        frac = m / (p + m)
        flipped = frac > 0.5
        if flipped:
            flip.add(q)
        if t != q:
            print(f"WARNING: query {q} matches reference {t} best (names differ)", file=sys.stderr)
        out.write(f"{q}\t{t}\t{p + m}\t{frac:.3f}\t{'yes' if flipped else 'no'}\n")

out_fa = prefix + ".fa"
if os.path.lexists(out_fa):
    os.remove(out_fa)
if not flip:
    os.symlink(os.path.abspath(qfa), out_fa)
    print("all query chromosomes already on the reference strand; no flips", file=sys.stderr)
    sys.exit(0)

print("reverse-complementing: " + ", ".join(sorted(flip)), file=sys.stderr)


def records(path):
    name, buf = None, []
    for line in open(path):
        if line[0] == ">":
            if name:
                yield name, "".join(buf)
            name, buf = line[1:].split()[0], []
        else:
            buf.append(line.strip())
    if name:
        yield name, "".join(buf)


with open(out_fa, "w") as out:
    for name, seq in records(qfa):
        if name in flip:
            seq = seq.translate(COMP)[::-1]
        out.write(">" + name + "\n")
        for i in range(0, len(seq), 60):
            out.write(seq[i:i + 60] + "\n")
