#!/usr/bin/env python3
"""
Genome-wide Circos of the three wild fishing cats against Anna (UM_Priviv_1.0), from the
multi-sample Sniffles2 VCF, with the confirmed inversions drawn as arcs.

    # Anna reference (default --ref anna)
    python3 wildcat_circos.py --vcf .../sv_analysis/FCat_SV_multi.vcf.gz \
        --chrmap .../synteny_file/genomes/Fishing_cat.chrmap.tsv --out .../plots/wildcat_circos

    # leopard cat reference
    python3 wildcat_circos.py --vcf .../sv_analysis_lep_cat/FCat_SV_multi_alc.vcf.gz \
        --chrmap .../synteny_file/genomes/Leopard_cat.chrmap.tsv --out .../plots/wildcat_LC_circos \
        --ref leopard_cat

The VCF is whatever --vcf names; nothing is hard-coded. --ref only picks which set of
inversion coordinates (Anna or leopard cat) is drawn and the title.

Rings, outside to inside:
  1   Anna's 19 chromosomes (A1 ... F2, X), original NCBI orientation
  2-4 one ring per cat: number of SVs that cat carries per 1 Mb window (DEL + INS + DUP + INV,
      >= 50 bp, FILTER PASS, genotype contains a non-reference allele)
  5   sharing: SVs carried by both Indian cats but not the Thai cat (outward, orange) and
      SVs carried only by the Thai cat (inward, blue) per 1 Mb window
  arcs: confirmed inversions (two breakpoints joined); small ones drawn as ticks

Writes <out>.png, <out>.pdf and <out>_windows.tsv (the counts behind every ring).
Needs Python 3 + matplotlib only (no pysam).
"""
import argparse
import gzip
import math
import re
from collections import defaultdict, OrderedDict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Wedge, Patch, PathPatch
from matplotlib.path import Path
from matplotlib.lines import Line2D

INK, INK2, MUTED, SURF, BAND = "#0b0b0b", "#52514e", "#8a8984", "#fcfcfb", "#ecebe7"
THAI, IND1, IND2 = "#2a78d6", "#eb6834", "#a8431c"     # Thai blue; Indian cats orange / dark orange
SHARED_IN, THAI_ONLY = "#eb6834", "#2a78d6"
ARC = "#0b0b0b"
WIN = 1_000_000
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10,
                     "figure.facecolor": SURF, "axes.facecolor": SURF, "savefig.facecolor": SURF})

# confirmed inversions on Anna (NC_ accession, start, end, label, carriers)
# confirmed inversions per reference: (accession, start, end, label, {cat: "confirmed"|"predicted"})
# The carriers are the cats whose arrangement DIFFERS from that reference.
IND = {"WBFC01": "confirmed", "WBFC02": "confirmed"}
INVERSIONS = {
    # on Anna (UM_Priviv_1.0)
    "anna": [
        ("NC_062564.1", 154036653, 162179713, "B1 8.1 Mb", IND),
        ("NC_062570.1", 105250001, 111150000, "D1 5.9 Mb", IND),
        ("NC_062562.1", 138128262, 138134875, "A2 6.6 kb", IND),
        ("NC_062566.1", 88241404, 88243247, "B3 1.8 kb", IND),
        ("NC_062572.1", 48486661, 48494407, "D3 5.0+2.3 kb", IND),
    ],
    # on the Asian leopard cat (Fcat_Pben_1.1). D1 from SyRI; A2/B3/D3 from the leopard cat
    # Sniffles replication; B1 approximate (polarisation flanks 154.11 / 162.22 Mb).
    # D1: Anna and the Thai cat carry the inverted form, so against the leopard cat the Thai cat
    # is the one that differs - predicted, not yet checked in the leopard cat reads.
    "leopard_cat": [
        ("NC_057344.1", 154110000, 162219965, "B1 ~8.1 Mb", IND),
        ("NC_057346.1", 105626816, 111648967, "D1 6.0 Mb", {"Thai": "predicted"}),
        ("NC_057348.1", 137109893, 137116500, "A2 6.6 kb", IND),
        ("NC_057355.1", 93174279, 93176099, "B3 1.8 kb", IND),
        ("NC_057356.1", 47166093, 47173839, "D3 5.0+2.3 kb", IND),
    ],
}
REF_TITLE = {"anna": "the Anna reference", "leopard_cat": "the Asian leopard cat reference"}


def felid_key(c):
    m = re.match(r"([A-Za-z]+)(\d*)$", c)
    if not m:
        return (2, c, 0)
    return (1 if m.group(1) in ("X", "Y") else 0, m.group(1), int(m.group(2) or 0))


def read_chrmap(path):
    acc2name, lens = {}, {}
    for line in open(path):
        f = line.rstrip("\n").split("\t")
        if f[0] == "name":
            continue
        acc2name[f[1]] = f[0]
        lens[f[0]] = int(f[2])
    order = OrderedDict(sorted(lens.items(), key=lambda kv: felid_key(kv[0])))
    return acc2name, order


def label_samples(names):
    """map VCF sample columns to Thai / WBFC01 / WBFC02 by name"""
    out = {}
    for i, n in enumerate(names):
        u = n.upper()
        if "WBFC01" in u:
            out["WBFC01"] = i
        elif "WBFC02" in u:
            out["WBFC02"] = i
        elif "FCAT" in u or "HIFI" in u or "THAI" in u:
            out["Thai"] = i
    if len(out) != 3:
        raise SystemExit(f"Could not tell the three cats apart from the VCF sample names {names}; "
                         "edit label_samples() in this script.")
    return out


def carries(gt):
    return any(a not in (".", "0") for a in re.split(r"[/|]", gt))


def read_vcf(path, acc2name, min_len):
    op = gzip.open if path.endswith(".gz") else open
    cols, rows, skipped = None, [], defaultdict(int)
    with op(path, "rt") as fh:
        for line in fh:
            if line.startswith("##"):
                continue
            f = line.rstrip("\n").split("\t")
            if line.startswith("#"):
                cols = label_samples(f[9:])
                print("VCF samples:", {k: f[9 + v] for k, v in cols.items()})
                continue
            chrom = acc2name.get(f[0])
            if chrom is None:
                skipped["not on a kept chromosome"] += 1
                continue
            if f[6] not in ("PASS", "."):
                skipped["FILTER not PASS"] += 1
                continue
            info = dict(kv.split("=", 1) if "=" in kv else (kv, True) for kv in f[7].split(";"))
            svtype = info.get("SVTYPE", "NA")
            if svtype == "BND":
                skipped["BND"] += 1
                continue
            try:
                svlen = abs(int(info.get("SVLEN", 0)))
            except ValueError:
                svlen = 0
            if svlen and svlen < min_len:
                skipped[f"< {min_len} bp"] += 1
                continue
            gti = f[8].split(":").index("GT")
            has = {cat: carries(f[9 + col].split(":")[gti]) for cat, col in cols.items()}
            rows.append((chrom, int(f[1]), svtype, has))
    print(f"kept {len(rows):,} SVs;", ", ".join(f"skipped {n:,} {why}" for why, n in skipped.items()))
    return rows


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--vcf", required=True)
    ap.add_argument("--chrmap", required=True, help="Fishing_cat.chrmap.tsv from prep_chroms.py")
    ap.add_argument("--out", required=True, help="output prefix")
    ap.add_argument("--min-len", type=int, default=50)
    ap.add_argument("--ref", choices=["anna", "leopard_cat"], default="anna",
                    help="which reference the VCF is on (picks the inversion coordinates and title)")
    a = ap.parse_args()

    acc2name, lens = read_chrmap(a.chrmap)
    rows = read_vcf(a.vcf, acc2name, a.min_len)
    cats = ["Thai", "WBFC01", "WBFC02"]

    # ---- counts per 1 Mb window
    cnt = {k: defaultdict(int) for k in cats + ["india_shared", "thai_only"]}
    for chrom, pos, t, has in rows:
        w = (chrom, (pos - 1) // WIN)
        for c in cats:
            if has[c]:
                cnt[c][w] += 1
        if has["WBFC01"] and has["WBFC02"] and not has["Thai"]:
            cnt["india_shared"][w] += 1
        if has["Thai"] and not has["WBFC01"] and not has["WBFC02"]:
            cnt["thai_only"][w] += 1
    with open(a.out + "_windows.tsv", "w") as fh:
        fh.write("chrom\tstart\tend\t" + "\t".join(cats) + "\tindia_shared\tthai_only\n")
        for chrom, L in lens.items():
            for i in range(math.ceil(L / WIN)):
                w = (chrom, i)
                fh.write(f"{chrom}\t{i * WIN + 1}\t{min(L, (i + 1) * WIN)}\t" +
                         "\t".join(str(cnt[k][w]) for k in cats + ["india_shared", "thai_only"]) + "\n")
    for c in cats + ["india_shared", "thai_only"]:
        print(f"{c:>13}: {sum(cnt[c].values()):,} SVs")

    # ---- layout: full circle, gap at the top for ring labels
    TOP_GAP, GAP = 14.0, 1.2
    span = 360 - TOP_GAP - GAP * (len(lens) - 1)
    tot = sum(lens.values())
    start, p = {}, 90 - TOP_GAP / 2                   # clockwise from just right of the top
    for c, L in lens.items():
        start[c] = p
        p -= span * L / tot + GAP

    def ang(c, x):
        return start[c] - span * x / tot

    def xy(deg, r):
        return r * math.cos(math.radians(deg)), r * math.sin(math.radians(deg))

    fig, ax = plt.subplots(figsize=(13, 11.5))
    ax.set_aspect("equal"); ax.axis("off")
    ax.set_xlim(-1.55, 1.55); ax.set_ylim(-1.3, 1.3)

    # ring 1: chromosomes
    for c, L in lens.items():
        a0, a1 = ang(c, L), ang(c, 0)
        ax.add_patch(Wedge((0, 0), 1.0, a0, a1, width=0.045, facecolor=INK2, edgecolor="none"))
        am = (a0 + a1) / 2
        x, y = xy(am, 1.07)
        ax.text(x, y, c, ha="center", va="center", fontsize=11, fontweight="bold", color=INK,
                rotation=0)

    # rings 2-4: per-cat density; one shared scale (98th percentile) so the cats are comparable
    vals = sorted(v for c in cats for v in cnt[c].values())
    cap = max(1, vals[int(0.98 * (len(vals) - 1))] if vals else 1)
    rings = [("Thai", THAI, 0.93, 0.80), ("WBFC01", IND1, 0.78, 0.65), ("WBFC02", IND2, 0.63, 0.50)]
    for cat, col, r1, r0 in rings:
        for c, L in lens.items():
            ax.add_patch(Wedge((0, 0), r1, ang(c, L), ang(c, 0), width=r1 - r0,
                               facecolor=BAND, edgecolor="none"))
            for i in range(math.ceil(L / WIN)):
                v = cnt[cat][(c, i)]
                if v:
                    h = (r1 - r0) * min(v, cap) / cap
                    ax.add_patch(Wedge((0, 0), r0 + h, ang(c, min(L, (i + 1) * WIN)), ang(c, i * WIN),
                                       width=h, facecolor=col, edgecolor="none"))
        x, y = xy(90, (r0 + r1) / 2)
        ax.text(x, y, cat, ha="center", va="center", fontsize=9.5, color=INK, fontweight="bold")

    # ring 5: sharing (India-shared outward, Thai-only inward from a middle line)
    RM, RH = 0.415, 0.065
    sv = sorted(list(cnt["india_shared"].values()) + list(cnt["thai_only"].values()))
    cap2 = max(1, sv[int(0.98 * (len(sv) - 1))] if sv else 1)
    for c, L in lens.items():
        ax.add_patch(Wedge((0, 0), RM + RH, ang(c, L), ang(c, 0), width=2 * RH, facecolor=BAND, edgecolor="none"))
        for i in range(math.ceil(L / WIN)):
            a0, a1 = ang(c, min(L, (i + 1) * WIN)), ang(c, i * WIN)
            v = cnt["india_shared"][(c, i)]
            if v:
                h = RH * min(v, cap2) / cap2
                ax.add_patch(Wedge((0, 0), RM + h, a0, a1, width=h, facecolor=SHARED_IN, edgecolor="none"))
            v = cnt["thai_only"][(c, i)]
            if v:
                h = RH * min(v, cap2) / cap2
                ax.add_patch(Wedge((0, 0), RM, a0, a1, width=h, facecolor=THAI_ONLY, edgecolor="none"))
        ax.add_patch(Wedge((0, 0), RM + 0.002, ang(c, L), ang(c, 0), width=0.004, facecolor=SURF, edgecolor="none"))
    x, y = xy(90, RM)
    ax.text(x, y, "sharing", ha="center", va="center", fontsize=9.5, color=INK, fontweight="bold")

    # confirmed inversions: a dotted guide through all rings marks the position; a bold box is
    # drawn only in the rings of the cats whose arrangement differs from this reference
    # (dashed box = predicted). Small inversions are widened to 1.5 Mb so they stay visible.
    R_IN = RM - RH
    ring_of = {cat: (r0, r1) for cat, col, r1, r0 in rings}
    drawn = 0
    for acc, s, e, lab, carriers in INVERSIONS[a.ref]:
        c = acc2name.get(acc)
        if c is None:
            continue
        ds, de = s, e
        if de - ds < 1_500_000:
            m = (s + e) / 2
            ds, de = max(0, m - 750_000), min(lens[c], m + 750_000)
        a0, a1 = ang(c, de), ang(c, ds)
        am = (a0 + a1) / 2
        g0, g1 = xy(am, R_IN), xy(am, 1.0)
        ax.plot([g0[0], g1[0]], [g0[1], g1[1]], color=INK2, lw=0.7, ls=(0, (1, 2)), zorder=4)
        for cat, status in carriers.items():
            r0, r1 = ring_of[cat]
            ax.add_patch(Wedge((0, 0), r1 + 0.008, a0, a1, width=r1 - r0 + 0.016, facecolor="none",
                               edgecolor=INK, lw=2.0, ls="-" if status == "confirmed" else (0, (3, 1.5)),
                               zorder=6))
        q0, q1 = xy(am, 1.115), xy(am, 1.17)
        ax.plot([q0[0], q1[0]], [q0[1], q1[1]], color=INK, lw=0.8)
        right = math.cos(math.radians(am)) >= 0
        who = " + ".join(carriers) + (" (predicted)" if "predicted" in carriers.values() else "")
        ax.text(q1[0] + (0.01 if right else -0.01), q1[1], f"{lab}: {who}", ha="left" if right else "right",
                va="center", fontsize=9.5, color=INK)
        drawn += 1
    print(f"inversions drawn: {drawn} of {len(INVERSIONS[a.ref])}")

    ax.set_title(f"Structural variants in three wild fishing cats, on {REF_TITLE[a.ref]}",
                 fontsize=15, fontweight="bold", color=INK)
    ax.legend(handles=[Patch(facecolor=THAI, label="Thai (HiFi): SVs per Mb"),
                       Patch(facecolor=IND1, label="WBFC01 (India, ONT): SVs per Mb"),
                       Patch(facecolor=IND2, label="WBFC02 (India, ONT): SVs per Mb"),
                       Patch(facecolor=SHARED_IN, label="Both Indian cats, not Thai (outward)"),
                       Patch(facecolor=THAI_ONLY, label="Thai only (inward)"),
                       Patch(facecolor="none", edgecolor=INK, lw=2.0, label="Inversion: boxed in the rings of cats that differ from this reference (dashed = predicted)")],
              loc="lower center", bbox_to_anchor=(0.5, -0.06), ncol=2, frameon=False, fontsize=10)
    fig.text(0.02, 0.015, f"1 Mb windows; SVs >= {a.min_len} bp, FILTER PASS. Bar heights share one scale per ring "
             f"group (capped at {cap} and {cap2} SVs/Mb).", fontsize=9, color=INK2)
    for ext in ("png", "pdf"):
        fig.savefig(f"{a.out}.{ext}", dpi=250, bbox_inches="tight")
    print(f"wrote {a.out}.png, {a.out}.pdf, {a.out}_windows.tsv")


if __name__ == "__main__":
    main()
