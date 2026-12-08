#!/usr/bin/env python3
"""
Keep only the assembled chromosomes of each NCBI RefSeq genome and rename them to their
felid chromosome names (A1, A2, ... F2, X), so every genome uses the same names.

    python3 prep_chroms.py OUTDIR NAME1=genome1.fna[.gz] NAME2=genome2.fna[.gz] ... \
        [--alias NAME:OLD=NEW ...]

--alias renames a chromosome in one genome before matching, for assemblies that label the
same chromosome differently (e.g. --alias Leopard_cat:E4=F1).

NCBI headers look like (RefSeq NC_ or GenBank CP/CM accessions both work):
  >NC_062570.1 Prionailurus viverrinus isolate Anna chromosome D1, UM_Priviv_1.0, whole genome shotgun sequence
Kept:    records whose header says "chromosome <name>"
Dropped: unplaced / unlocalized scaffolds (NW_), mitochondrion, and any chromosome
         that is not present in every genome (e.g. a Y in only one assembly)

Writes, for each NAME:
  OUTDIR/NAME.fa          chromosomes only, renamed, 60 bp lines
  OUTDIR/NAME.chrlen      name <tab> length   (plotsr "cl" file)
  OUTDIR/NAME.chrmap.tsv  name <tab> accession <tab> length   (to convert coordinates back)
"""
import gzip
import os
import re
import sys

HDR = re.compile(r"^>(\S+)\s.*?\bchromosome\s+([A-Za-z0-9]+)\b")
SKIP = ("unlocalized", "unplaced", "mitochondri")


def opener(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def scan(path):
    """accession -> chromosome name, in file order"""
    found = {}
    with opener(path) as fh:
        for line in fh:
            if line[0] != ">":
                continue
            m = HDR.match(line)
            low = line.lower()
            if m and not any(s in low for s in SKIP):
                found[m.group(1)] = m.group(2)
    return found


def write(path, keep, out_prefix):
    """stream the FASTA once, writing renamed chromosomes in `keep` (accession -> name)"""
    lengths, cur, buf = {}, None, []
    with opener(path) as fh, open(out_prefix + ".fa", "w") as out:
        def flush():
            if cur is None:
                return
            seq = "".join(buf)
            lengths[cur] = len(seq)
            for i in range(0, len(seq), 60):
                out.write(seq[i:i + 60] + "\n")
        for line in fh:
            if line[0] == ">":
                flush()
                acc = line[1:].split()[0]
                cur = acc if acc in keep else None
                buf = []
                if cur:
                    out.write(">" + keep[acc] + "\n")
            elif cur:
                buf.append(line.strip())
        flush()
    return lengths


def main():
    if len(sys.argv) < 3:
        sys.exit(__doc__)
    outdir = sys.argv[1]
    os.makedirs(outdir, exist_ok=True)
    genomes, alias, args = [], {}, sys.argv[2:]
    i = 0
    while i < len(args):
        if args[i] == "--alias":
            g, rule = args[i + 1].split(":", 1)
            old, new = rule.split("=", 1)
            alias.setdefault(g, {})[old] = new
            i += 2
        else:
            genomes.append(args[i].split("=", 1))
            i += 1

    found = {}
    for name, path in genomes:
        found[name] = scan(path)
        for acc, chrom in found[name].items():
            if chrom in alias.get(name, {}):
                found[name][acc] = alias[name][chrom]
                print(f"  {name}: {acc} chromosome {chrom} renamed to {alias[name][chrom]}", file=sys.stderr)
        print(f"{name}: {len(found[name])} chromosomes in {path}", file=sys.stderr)
        if not found[name]:
            sys.exit(f"No NCBI-style chromosome headers found in {path}; check the header format.")
    shared = set.intersection(*(set(f.values()) for f in found.values()))
    if len(shared) < 0.5 * min(len(f) for f in found.values()):
        for name, f in found.items():
            print(f"  {name} chromosome names: {', '.join(f.values())}", file=sys.stderr)
        sys.exit("The genomes name their chromosomes differently (see above); they must share names "
                 "(A1, A2, ... X) for the comparison. Send these lines to sort out a renaming table.")
    for name, f in found.items():
        extra = sorted(set(f.values()) - shared)
        if extra:
            print(f"  {name}: dropping chromosomes not in every genome: {', '.join(extra)}", file=sys.stderr)

    for name, path in genomes:
        keep = {acc: chrom for acc, chrom in found[name].items() if chrom in shared}
        prefix = os.path.join(outdir, name)
        lengths = write(path, keep, prefix)
        with open(prefix + ".chrlen", "w") as cl, open(prefix + ".chrmap.tsv", "w") as cm:
            cm.write("name\taccession\tlength\n")
            for acc, chrom in keep.items():
                cl.write(f"{chrom}\t{lengths[acc]}\n")
                cm.write(f"{chrom}\t{acc}\t{lengths[acc]}\n")
        print(f"  wrote {prefix}.fa ({len(keep)} chromosomes, {sum(lengths.values()) / 1e9:.2f} Gb)", file=sys.stderr)


if __name__ == "__main__":
    main()
