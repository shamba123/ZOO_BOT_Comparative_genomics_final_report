#!/usr/bin/env python3
"""
Synteny of the end of chromosome D1: fishing cat (Anna, NC_062570.1) vs Asian leopard cat
(Fcat_Pben_1.1, NC_057346.1), from d1_synteny_scan.sh, with the wild-cat read evidence.

    python3 plot_d1_synteny.py [d1_chunk_hits.tsv] [outdir]

Writes D1_synteny.png and D1_synteny.pdf.
  A  dot plot: each 50 kb piece of Anna's D1 at its matching leopard cat position
  B  linear synteny: Anna D1 above, leopard cat D1 below, ribbons joining matching blocks;
     above Anna, the reads in our three wild cats that link the two breakpoints
"""
import os
import sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, Rectangle, Patch, Arc
from matplotlib.lines import Line2D

HERE = os.path.dirname(os.path.abspath(__file__))
TSV = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "d1_chunk_hits.tsv")
OUT = sys.argv[2] if len(sys.argv) > 2 else HERE
STEP = 50_000

FWD, REV = "#2a78d6", "#eb6834"                 # same orientation / reversed (validated pair)
INK, INK2, MUTED, SURF, BAND = "#0b0b0b", "#52514e", "#8a8984", "#fcfcfb", "#ecebe7"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 11, "axes.edgecolor": MUTED,
                     "axes.labelcolor": INK2, "xtick.color": INK2, "ytick.color": INK2,
                     "figure.facecolor": SURF, "axes.facecolor": SURF})

# ---- read the 50 kb pieces: Anna start, leopard cat chr, leopard cat start, strand, MAPQ, matches/len
pieces = []
for line in open(TSV):
    f = line.split()
    if len(f) < 6:
        continue
    a0 = int(f[0]); l0 = int(f[2]); m, L = (int(x) for x in f[5].split("/"))
    pieces.append(dict(a=a0, l=l0, s=f[3], full=m / L >= 0.70, n=L))

# ---- merge runs of the same strand into blocks (Anna start/end, leopard cat start/end)
blocks = []
for p in pieces:
    a1 = p["a"] + p["n"] - 1
    l_lo, l_hi = p["l"], p["l"] + p["n"] - 1
    if blocks and blocks[-1]["s"] == p["s"]:
        b = blocks[-1]; b["a1"] = a1; b["lmin"] = min(b["lmin"], l_lo); b["lmax"] = max(b["lmax"], l_hi)
    else:
        blocks.append(dict(s=p["s"], a0=p["a"], a1=a1, lmin=l_lo, lmax=l_hi))

inv = [b for b in blocks if b["s"] == "-"][0]
left_bp = (inv["a0"] - STEP, inv["a0"])          # the straddling piece just before the reversed run
right_bp = (inv["a1"] + 1, inv["a1"] + STEP)     # ... and just after it
size = (inv["a1"] - inv["a0"] + 1) / 1e6
print(f"reversed block in Anna: {inv['a0']:,}-{inv['a1']:,} ({size:.2f} Mb); "
      f"leopard cat {inv['lmin']:,}-{inv['lmax']:,}")
print(f"left breakpoint between {left_bp[0]:,} and {left_bp[1]:,}; right between {right_bp[0]:,} and {right_bp[1]:,}")

mb = lambda x: x / 1e6
fig = plt.figure(figsize=(15.5, 7.2))
axA = fig.add_axes([0.055, 0.12, 0.30, 0.74])
axB = fig.add_axes([0.42, 0.12, 0.56, 0.74])

# ================= A: dot plot =================
axA.axvspan(mb(inv["a0"]), mb(inv["a1"]), color=BAND, zorder=0, lw=0)
for p in pieces:
    x0, x1 = mb(p["a"]), mb(p["a"] + p["n"])
    if p["s"] == "+":
        y0, y1 = mb(p["l"]), mb(p["l"] + p["n"])
    else:
        y0, y1 = mb(p["l"] + p["n"]), mb(p["l"])
    axA.plot([x0, x1], [y0, y1], color=FWD if p["s"] == "+" else REV, lw=2.6,
             solid_capstyle="round", alpha=1.0 if p["full"] else 0.45)
axA.set_xlabel("Fishing cat (Anna) D1, NC_062570.1 (Mb)")
axA.set_ylabel("Asian leopard cat D1, NC_057346.1 (Mb)")
axA.spines[["top", "right"]].set_visible(False)
axA.set_xlim(mb(pieces[0]["a"]) - 0.3, mb(pieces[-1]["a"] + pieces[-1]["n"]) + 0.3)
axA.set_ylim(mb(min(p["l"] for p in pieces)) - 0.3, mb(max(p["l"] + p["n"] for p in pieces)) + 0.3)
axA.text(mb(inv["a0"] + inv["a1"]) / 2, axA.get_ylim()[0] + 0.6, f"{size:.1f} Mb\nreversed",
         ha="center", va="bottom", fontsize=10, color=INK)
axA.legend(handles=[Line2D([], [], color=FWD, lw=3, label="Same orientation"),
                    Line2D([], [], color=REV, lw=3, label="Reversed")],
           loc="upper left", frameon=False, fontsize=10)
axA.set_title("A  Dot plot, 50 kb pieces of Anna D1", loc="left", fontsize=13, color=INK, fontweight="bold", pad=10)

# ================= B: linear synteny + read evidence =================
xa0 = mb(pieces[0]["a"]); xa1 = mb(pieces[-1]["a"] + pieces[-1]["n"])
lmin = mb(min(b["lmin"] for b in blocks)); lmax = mb(max(b["lmax"] for b in blocks))
off = xa0 - lmin                                   # shift leopard cat coordinates under Anna's
YA, YL, H = 3.0, 0.0, 0.32                         # track centres, half-height

for b in blocks:
    ax0, ax1 = mb(b["a0"]), mb(b["a1"])
    l0, l1 = mb(b["lmin"]) + off, mb(b["lmax"]) + off
    if b["s"] == "+":
        poly = [(ax0, YA - H), (ax1, YA - H), (l1, YL + H), (l0, YL + H)]
    else:                                          # reversed: ribbon twists (crosses)
        poly = [(ax0, YA - H), (ax1, YA - H), (l0, YL + H), (l1, YL + H)]
    axB.add_patch(Polygon(poly, closed=True, facecolor=FWD if b["s"] == "+" else REV,
                          alpha=0.35, edgecolor="none"))
for y, x0, x1 in [(YA, xa0, xa1), (YL, lmin + off, lmax + off)]:
    axB.add_patch(Rectangle((x0, y - H), x1 - x0, 2 * H, facecolor="#d9d8d3", edgecolor=MUTED, lw=1))
for b in blocks:                                   # coloured blocks on each track
    c = FWD if b["s"] == "+" else REV
    axB.add_patch(Rectangle((mb(b["a0"]), YA - H), mb(b["a1"] - b["a0"]), 2 * H, facecolor=c, edgecolor=SURF, lw=1.5))
    axB.add_patch(Rectangle((mb(b["lmin"]) + off, YL - H), mb(b["lmax"] - b["lmin"]), 2 * H,
                            facecolor=c, edgecolor=SURF, lw=1.5))
axB.text(xa0 - 0.25, YA, "Fishing cat\n(Anna) D1", ha="right", va="center", fontsize=11, color=INK)
axB.text(xa0 - 0.25, YL, "Leopard cat\nD1", ha="right", va="center", fontsize=11, color=INK)

# breakpoint markers on Anna
for lo, hi in (left_bp, right_bp):
    axB.axvspan(mb(lo), mb(hi), ymin=0.05, ymax=0.97, color=INK2, alpha=0.18, lw=0)
axB.text(mb(sum(left_bp)) / 2, YA + H + 0.12, f"{mb(left_bp[0]):.2f}-{mb(left_bp[1]):.2f} Mb",
         ha="center", va="bottom", fontsize=9.5, color=INK2)
axB.text(mb(sum(right_bp)) / 2, YA + H + 0.12, f"{mb(right_bp[0]):.2f}-{mb(right_bp[1]):.2f} Mb",
         ha="center", va="bottom", fontsize=9.5, color=INK2)

# read evidence in our wild cats: arcs joining the two breakpoints (split-read scan, 100 kb bins)
cats = [("Thai (HiFi)", 0, "no linking reads"),
        ("WBFC01 (India)", 3, "3 linking reads"),
        ("WBFC02 (India)", 3, "3 linking reads")]
xL, xR = 105.25, 111.15                            # scan bins 1052 and 1111 (+ half a bin)
for i, (name, n, lab) in enumerate(cats):
    y = YA + 1.05 + i * 0.95
    axB.plot([xa0, xa1], [y, y], color=BAND, lw=6, solid_capstyle="butt", zorder=0)
    axB.text(xa0 - 0.25, y, name, ha="right", va="center", fontsize=10.5, color=INK)
    if n:
        axB.add_patch(Arc(((xL + xR) / 2, y), xR - xL, 1.2, theta1=0, theta2=180, color=INK, lw=2))
        axB.text((xL + xR) / 2, y + 0.65, lab, ha="center", va="bottom", fontsize=10, color=INK)
    else:
        axB.text((xL + xR) / 2, y + 0.12, lab, ha="center", va="bottom", fontsize=10, color=INK2)

# leopard cat sequence at each breakpoint with no Anna match (gap between neighbouring blocks)
for b1, b2 in zip(blocks, blocks[1:]):
    lo = min(b1["lmax"], b2["lmax"]) if b1["s"] == "+" else b1["lmax"]
    g0 = b1["lmax"] if b1["s"] == "+" else b1["lmax"]
    g1 = b2["lmin"]
    if b1["s"] == "-":                       # reversed block ends at its top; next forward starts after it
        g0, g1 = b1["lmax"], b2["lmin"]
    if g1 - g0 > 100_000:
        axB.text(mb((g0 + g1) / 2) + off, YL - H - 0.08,
                 f"{(g1 - g0) / 1e3:.0f} kb of leopard cat\nwith no match in Anna",
                 ha="center", va="top", fontsize=9.5, color=INK2)
        print(f"leopard cat gap {g0:,}-{g1:,} ({(g1 - g0) / 1e3:.0f} kb)")
axB.set_xlim(xa0 - 0.2, max(xa1, lmax + off) + 0.2)
axB.set_ylim(YL - 0.9, YA + 1.05 + 2 * 0.95 + 0.95)
axB.set_yticks([])
axB.spines[["top", "right", "left"]].set_visible(False)
axB.set_xlabel("Position on Anna D1 (Mb); leopard cat track shifted to align the left end")
axB.set_title("B  Linear synteny, with reads in our wild cats that link the two breakpoints",
              loc="left", fontsize=13, color=INK, fontweight="bold", pad=10)

fig.savefig(os.path.join(OUT, "D1_synteny.png"), dpi=200)
fig.savefig(os.path.join(OUT, "D1_synteny.pdf"))
print("wrote D1_synteny.png and D1_synteny.pdf")
