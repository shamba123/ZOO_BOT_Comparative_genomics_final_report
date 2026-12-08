#!/usr/bin/env python3
"""
Karyotype-painting and Circos-style synteny figures (in the style of Fig. 2 of
Gordon et al. 2020, Nat Commun 11:3670), plus a table of large rearrangements,
from the SyRI output of 02_align_syri.sbatch.

    python3 synteny_figures.py --genome-dir $SYN_DIR/genomes --syri-dir $SYN_DIR/syri \
        --out $SYN_DIR/plots --chain Leopard_cat Fishing_cat [--min 100000]

Outputs (in --out):
  karyotype_painting.png/.pdf   every chromosome, one bar per genome side by side; each
                                genome painted with the colours of the matching chromosomes
                                of the genome above it in the chain; inversions hatched
  circos_<REF>_vs_<QRY>.png/.pdf  one Circos plot per neighbouring pair: reference on the
                                right half, query mirrored on the left, ribbons joining
                                syntenic blocks; inversions in orange (ribbon twists)
  large_rearrangements_<REF>_vs_<QRY>.tsv  every INV / TRANS / INVTR / DUP / INVDP >= --min,
                                with coordinates converted back to the original NCBI
                                accessions and strand (to compare with our read-based calls)
Needs only numpy-free Python 3 + matplotlib.
"""
import argparse
import math
import os
from collections import OrderedDict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, Rectangle, Patch, Wedge
from matplotlib.path import Path
from matplotlib.patches import PathPatch

INK, INK2, MUTED, SURF, BAND = "#0b0b0b", "#52514e", "#8a8984", "#fcfcfb", "#ecebe7"
REV = "#eb6834"                                   # inversions (same orange as the D1 figure)
# one colour per chromosome, as in karyotype paintings (tab20 without its greys, + 2)
CHR_COLS = ["#1f77b4", "#aec7e8", "#ff7f0e", "#ffbb78", "#2ca02c", "#98df8a", "#d62728",
            "#ff9896", "#9467bd", "#c5b0d5", "#8c564b", "#c49c94", "#e377c2", "#f7b6d2",
            "#bcbd22", "#dbdb8d", "#17becf", "#9edae5", "#393b79", "#637939", "#843c39"]
PARENT = {"SYN", "INV", "TRANS", "INVTR", "DUP", "INVDP"}
NICE = {"Leopard_cat": "Leopard cat", "Fishing_cat": "Fishing cat (Anna)",
        "Domestic_cat": "Domestic cat"}

plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10, "axes.edgecolor": MUTED,
                     "axes.labelcolor": INK2, "xtick.color": INK2, "ytick.color": INK2,
                     "figure.facecolor": SURF, "axes.facecolor": SURF, "savefig.facecolor": SURF})


def nice(g):
    return NICE.get(g, g.replace("_", " "))


def felid_key(c):
    """A1 A2 A3 B1 ... F2, then X, Y, then anything else"""
    import re
    m = re.match(r"([A-Za-z]+)(\d*)$", c)
    if not m:
        return (2, c, 0)
    letters, num = m.group(1), int(m.group(2) or 0)
    return (1 if letters in ("X", "Y") else 0, letters, num)


def read_chrlen(path):
    rows = []
    for line in open(path):
        c, n = line.split()[:2]
        rows.append((c, int(n)))
    return OrderedDict(sorted(rows, key=lambda r: felid_key(r[0])))


def read_chrmap(gdir, g):
    p = os.path.join(gdir, g + ".chrmap.tsv")
    m = {}
    if os.path.exists(p):
        for line in open(p):
            name, acc, ln = line.rstrip("\n").split("\t")
            if name != "name":
                m[name] = acc
    return m


def read_flips(gdir, g):
    p = os.path.join(gdir, g + ".oriented.orientation.tsv")
    if not os.path.exists(p):
        return set()
    return {l.split("\t")[0] for l in open(p) if l.rstrip("\n").endswith("\tyes")}


def read_syri(path):
    """parent rows only: (refchr, rs, re, qchr, qs, qe, type)"""
    rows = []
    for line in open(path):
        f = line.rstrip("\n").split("\t")
        if len(f) < 11 or f[10] not in PARENT:
            continue
        try:
            rows.append((f[0], int(f[1]), int(f[2]), f[5], int(f[6]), int(f[7]), f[10]))
        except ValueError:
            continue
    return rows


def size(r):
    return max(r[2] - r[1], abs(r[5] - r[4])) + 1


# ------------------------------------------------------------------ karyotype painting
def karyotype(chain, lens, syri, colour, out, min_sr):
    chroms = list(lens[chain[0]])
    ng = len(chain)
    bw, gap_in, gap_out = 0.26, 0.08, 0.55
    colw = ng * bw + (ng - 1) * gap_in
    fig_w = max(12, len(chroms) * (colw + gap_out) * 0.62 + 1.5)
    fig, ax = plt.subplots(figsize=(fig_w, 8.5))
    fig.subplots_adjust(left=0.06, right=0.99, top=0.84, bottom=0.06)
    ymax = max(max(l.values()) for l in lens.values()) / 1e6

    for ci, c in enumerate(chroms):
        x0 = ci * (colw + gap_out)
        for gi, g in enumerate(chain):
            x = x0 + gi * (bw + gap_in)
            L = lens[g].get(c)
            if L is None:
                continue
            Lm = L / 1e6
            ax.add_patch(Rectangle((x, 0), bw, Lm, facecolor=BAND, edgecolor="none"))
            if gi == 0:                                       # reference: its own colour
                ax.add_patch(Rectangle((x, 0), bw, Lm, facecolor=colour[c], edgecolor="none"))
            else:                                             # painted from the pair above
                for (rc, rs, re_, qc, qs, qe, t) in syri[gi - 1]:
                    if qc != c or t in ("DUP", "INVDP"):
                        continue
                    if t != "SYN" and size((rc, rs, re_, qc, qs, qe)) < min_sr:
                        continue
                    lo, hi = sorted((qs, qe))
                    ax.add_patch(Rectangle((x, lo / 1e6), bw, (hi - lo) / 1e6,
                                           facecolor=colour.get(rc, MUTED), edgecolor="none"))
                    if t in ("INV", "INVTR"):
                        ax.add_patch(Rectangle((x - 0.03, lo / 1e6), bw + 0.06, (hi - lo) / 1e6,
                                               facecolor="none", edgecolor=INK, hatch="////", lw=0.8))
            ax.add_patch(Rectangle((x, 0), bw, Lm, facecolor="none", edgecolor=INK2, lw=0.6))
        ax.text(x0 + colw / 2, -ymax * 0.035, c, ha="center", va="top", fontsize=11, color=INK)

    ax.set_xlim(-0.4, len(chroms) * (colw + gap_out))
    ax.set_ylim(ymax * 1.03, -ymax * 0.09)                    # chromosome tops aligned at 0
    ax.set_ylabel("Position (Mb)")
    ax.set_xticks([])
    ax.spines[["top", "right", "bottom"]].set_visible(False)
    order = "  |  ".join(nice(g) for g in chain)
    fig.text(0.06, 0.95, "Karyotype painting: each bar coloured by the matching chromosome "
             "of the genome to its left", fontsize=13, fontweight="bold", color=INK)
    fig.text(0.06, 0.905, f"Bars within each chromosome, left to right:  {order}", fontsize=11, color=INK2)
    ax.legend(handles=[Patch(facecolor="white", edgecolor=INK, hatch="////",
                             label=f"Inverted relative to the genome to its left (>= {min_sr / 1e3:.0f} kb)"),
                       Patch(facecolor=BAND, edgecolor=INK2, lw=0.6, label="Not aligned")],
              loc="lower right", bbox_to_anchor=(1.0, 1.0), frameon=False, ncol=2, fontsize=10)
    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(out, f"karyotype_painting.{ext}"), dpi=250)
    plt.close(fig)


# ------------------------------------------------------------------ circos
def circos(ref, qry, lref, lqry, rows, colour, out, min_syn, min_sr):
    """reference on the right half (top to bottom), query mirrored on the left half"""
    gap_deg, end_deg = 0.9, 6.0                       # gap between chromosomes, gap at top/bottom
    R_OUT, R_IN, R_LAB = 1.0, 0.94, 1.06

    def layout(lens):
        tot = sum(lens.values())
        span = 180 - 2 * end_deg - gap_deg * (len(lens) - 1)
        pos, p = {}, end_deg
        for c, L in lens.items():
            pos[c] = (p, span * L / tot)              # start offset (deg from top), width (deg)
            p += span * L / tot + gap_deg
        return pos

    pr, pq = layout(lref), layout(lqry)

    def ang(side, pos, lens, c, x):                   # degrees, matplotlib convention
        off, w = pos[c]
        d = off + w * x / lens[c]
        return 90 - d if side == "R" else 90 + d

    def xy(a, r):
        return r * math.cos(math.radians(a)), r * math.sin(math.radians(a))

    fig, ax = plt.subplots(figsize=(11, 9))
    ax.set_aspect("equal"); ax.axis("off")
    ax.set_xlim(-1.32, 1.75); ax.set_ylim(-1.32, 1.32)

    for side, lens, pos in (("R", lref, pr), ("L", lqry, pq)):
        for c in lens:
            a0, a1 = ang(side, pos, lens, c, 0), ang(side, pos, lens, c, lens[c])
            ax.add_patch(Wedge((0, 0), R_OUT, min(a0, a1), max(a0, a1), width=R_OUT - R_IN,
                               facecolor=colour.get(c, MUTED), edgecolor=SURF, lw=0.5))
            am = (a0 + a1) / 2
            x, y = xy(am, R_LAB)
            ax.text(x, y, c, ha="center", va="center", fontsize=8.5, color=INK,
                    rotation=am - 90 if side == "R" else am + 90, rotation_mode="anchor")

    def arc(side, pos, lens, c, s, e, n=24):
        return [xy(ang(side, pos, lens, c, s + (e - s) * i / n), R_IN) for i in range(n + 1)]

    def bez(p0, p1, n=30):                            # quadratic Bezier through the centre
        return [((1 - t) ** 2 * p0[0] + (t * t) * p1[0], (1 - t) ** 2 * p0[1] + (t * t) * p1[1])
                for t in (i / n for i in range(n + 1))]

    tot = sum(lref.values())

    def widen(s, e, L, w):                            # stretch a short span to >= w bp for display
        if e - s >= w:
            return s, e
        m = (s + e) / 2
        s2, e2 = max(0, m - w / 2), min(L, m + w / 2)
        return s2, e2

    def ribbon(r, face, alpha, z, min_w=0, edge="none"):
        rc, rs, re_, qc, qs, qe, t = r
        if rc not in lref or qc not in lqry:
            return
        rs, re_ = widen(rs, re_, lref[rc], min_w)
        lo, hi = widen(min(qs, qe), max(qs, qe), lqry[qc], min_w)
        qs, qe = (lo, hi) if qs <= qe else (hi, lo)
        A = arc("R", pr, lref, rc, rs, re_)
        if t in ("INV", "INVTR", "INVDP"):            # inverted: ribbon twists
            Q = arc("L", pq, lqry, qc, qs, qe)
        else:
            Q = arc("L", pq, lqry, qc, qe, qs)
        pts = A + bez(A[-1], Q[0])[1:] + Q[1:] + bez(Q[-1], A[0])[1:]
        ax.add_patch(Polygon(pts, closed=True, facecolor=face, edgecolor=edge, lw=0.6,
                             alpha=alpha, zorder=z))

    n_syn = n_sr = 0
    for r in rows:
        if r[6] == "SYN" and size(r) >= min_syn:
            ribbon(r, colour.get(r[0], MUTED), 0.25, 1); n_syn += 1
    BIG = 1_000_000          # labelled events: pieces of one event (within 1 Mb) are merged first
    PIECE = 300_000          # pieces this large are widened and outlined so they stay visible
    for r in rows:
        inv = r[6] in ("INV", "INVTR")
        if r[6] not in ("INV", "INVTR", "TRANS", "DUP", "INVDP") or size(r) < min_sr:
            continue
        face = REV if inv else INK
        if size(r) >= PIECE and r[6] in ("INV", "INVTR", "TRANS"):
            ribbon(r, face, 1.0, 4, min_w=0.006 * tot, edge=INK)
        else:
            ribbon(r, face, 0.95 if inv else 0.85, 3 if inv else 2)
        n_sr += 1

    # group large INV / INVTR / TRANS pieces on the same reference chromosome into events
    cand = sorted((r for r in rows if r[6] in ("INV", "INVTR", "TRANS") and size(r) >= PIECE),
                  key=lambda r: (r[0], r[1]))
    groups = []
    for r in cand:
        g = groups[-1] if groups else None
        if g and g["rc"] == r[0] and r[1] - g["re"] <= 1_000_000:
            g["re"] = max(g["re"], r[2]); g["rows"].append(r)
        else:
            groups.append({"rc": r[0], "rs": r[1], "re": r[2], "rows": [r]})
    for g in groups:
        span = g["re"] - g["rs"] + 1
        if span < BIG:
            continue
        types = {r[6] for r in g["rows"]}
        qcs = {r[3] for r in g["rows"]}
        L = lref[g["rc"]]
        at_end = g["rs"] < 0.03 * L or g["re"] > 0.97 * L
        if types == {"INV"}:
            what = "inversion"
        elif types <= {"INV", "INVTR"}:
            what = "end reversed" if at_end else "inverted + moved"
        elif qcs == {g["rc"]}:
            what = "end moved" if at_end else "moved"
        else:
            what = "translocation to " + "/".join(sorted(qcs - {g["rc"]}))
        am = ang("R", pr, lref, g["rc"], (g["rs"] + g["re"]) / 2)
        x0, y0 = xy(am, R_OUT + 0.01); x1, y1 = xy(am, 1.13)
        ax.plot([x0, x1], [y0, y1], color=INK, lw=0.8)
        ax.text(x1 + 0.02, y1, f"{g['rc']} {what} {span / 1e6:.1f} Mb", ha="left", va="center",
                fontsize=9, color=INK, fontweight="bold")
        print(f"  labelled {g['rc']}:{g['rs']:,}-{g['re']:,} {what} ({len(g['rows'])} piece(s))")

    ax.text(1.28, 1.26, nice(ref), ha="right", va="top", fontsize=13, fontweight="bold", color=INK)
    ax.text(-1.28, 1.26, nice(qry), ha="left", va="top", fontsize=13, fontweight="bold", color=INK)
    ax.legend(handles=[Patch(facecolor=MUTED, alpha=0.4, label=f"Syntenic block (>= {min_syn / 1e3:.0f} kb)"),
                       Patch(facecolor=REV, label=f"Inversion (>= {min_sr / 1e3:.0f} kb; events >= 1 Mb outlined + labelled)"),
                       Patch(facecolor=INK, label="Translocation / duplication")],
              loc="lower center", bbox_to_anchor=(0.5, -0.04), ncol=3, frameon=False, fontsize=9.5)
    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(out, f"circos_{ref}_vs_{qry}.{ext}"), dpi=250, bbox_inches="tight")
    plt.close(fig)
    return n_syn, n_sr


# ------------------------------------------------------------------ table
def table(ref, qry, rows, gdir, lqry, out, min_sr):
    racc, qacc, qflip = read_chrmap(gdir, ref), read_chrmap(gdir, qry), read_flips(gdir, qry)
    big = sorted((r for r in rows if r[6] != "SYN" and size(r) >= min_sr), key=size, reverse=True)
    p = os.path.join(out, f"large_rearrangements_{ref}_vs_{qry}.tsv")
    with open(p, "w") as fh:
        fh.write("type\tsize_bp\tref_chr\tref_start\tref_end\tqry_chr\tqry_start\tqry_end\t"
                 "ref_accession\tqry_accession\tqry_start_original\tqry_end_original\n")
        for rc, rs, re_, qc, qs, qe, t in big:
            lo, hi = sorted((qs, qe))
            if qc in qflip:                            # back to the strand of the NCBI assembly
                lo, hi = lqry[qc] - hi + 1, lqry[qc] - lo + 1
            fh.write(f"{t}\t{size((rc, rs, re_, qc, qs, qe))}\t{rc}\t{rs}\t{re_}\t{qc}\t{qs}\t{qe}\t"
                     f"{racc.get(rc, '-')}\t{qacc.get(qc, '-')}\t{lo}\t{hi}\n")
    return p, len(big)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--genome-dir", required=True)
    ap.add_argument("--syri-dir", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--chain", nargs="+", required=True)
    ap.add_argument("--min", type=int, default=100_000, help="min size of rearrangements drawn/listed")
    ap.add_argument("--min-syn", type=int, default=50_000, help="min size of syntenic ribbons in Circos")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)

    lens = {g: read_chrlen(os.path.join(a.genome_dir, g + ".chrlen")) for g in a.chain}
    colour = {c: CHR_COLS[i % len(CHR_COLS)] for i, c in enumerate(lens[a.chain[0]])}
    syri = []
    for r, q in zip(a.chain, a.chain[1:]):
        syri.append(read_syri(os.path.join(a.syri_dir, f"{r}_vs_{q}.syri.out")))

    karyotype(a.chain, lens, syri, colour, a.out, a.min)
    print("wrote karyotype_painting.png/.pdf")
    for (r, q), rows in zip(zip(a.chain, a.chain[1:]), syri):
        ns, nr = circos(r, q, lens[r], lens[q], rows, colour, a.out, a.min_syn, a.min)
        p, nb = table(r, q, rows, a.genome_dir, lens[q], a.out, a.min)
        print(f"{r} vs {q}: circos with {ns} syntenic ribbons, {nr} rearrangements; "
              f"{nb} rearrangements >= {a.min / 1e3:.0f} kb listed in {os.path.basename(p)}")


if __name__ == "__main__":
    main()
