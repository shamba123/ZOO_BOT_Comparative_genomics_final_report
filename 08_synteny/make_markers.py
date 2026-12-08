#!/usr/bin/env python3
"""
Turn a list of regions (NCBI accession or chromosome name, original assembly coordinates)
into a plotsr markers file, using the renamed chromosome names and correcting coordinates
for any chromosome that orient_query.py reverse-complemented.

    python3 make_markers.py wildcat_features.tsv GENOME_DIR > markers.bed

GENOME_DIR is $SYN_DIR/genomes (holds NAME.chrmap.tsv and NAME.oriented.orientation.tsv).
Each region is drawn as a short horizontal bar ('_' marker) spanning the region, with its
label above; regions under 200 kb are widened to 200 kb so they stay visible genome-wide.
"""
import os
import sys

feat, gdir = sys.argv[1:3]
MIN_W = 200_000
STYLE = "mt:_;mc:black;ms:4;ts:8;tp:0.04;tf:DejaVu Sans;tc:black"


def chrmap(genome):
    acc2name, length = {}, {}
    for line in open(os.path.join(gdir, genome + ".chrmap.tsv")):
        name, acc, ln = line.rstrip("\n").split("\t")
        if name == "name":
            continue
        acc2name[acc] = name
        acc2name[name] = name
        length[name] = int(ln)
    return acc2name, length


def flipped(genome):
    p = os.path.join(gdir, genome + ".oriented.orientation.tsv")
    if not os.path.exists(p):
        return set()
    return {l.split("\t")[0] for l in open(p) if l.rstrip("\n").endswith("\tyes")}


cache = {}
print("#chr\tstart\tend\tgenome_id\ttags")
for line in open(feat):
    if not line.strip() or line.startswith("#"):
        continue
    genome, chrom, s, e, label = line.rstrip("\n").split("\t")
    if genome not in cache:
        cache[genome] = (*chrmap(genome), flipped(genome))
    acc2name, length, flip = cache[genome]
    if chrom not in acc2name:
        print(f"skipping {chrom}: not among the kept chromosomes of {genome}", file=sys.stderr)
        continue
    name = acc2name[chrom]
    s, e = int(s), int(e)
    if name in flip:                                   # coordinates on the reverse-complemented copy
        s, e = length[name] - e + 1, length[name] - s + 1
    if e - s < MIN_W:
        mid = (s + e) // 2
        s, e = max(1, mid - MIN_W // 2), min(length[name], mid + MIN_W // 2)
    print(f"{name}\t{s}\t{e}\t{genome}\ttt:{label};{STYLE}")
