#!/usr/bin/env python3
# PARTIAL COPY: only panel A and the start of panel B are here (the file was truncated when
# shared). The full script, which draws all six poster panels A-F with the counts hard-coded,
# is on HiPerGator; replace this file with it. The counts below document the indel check.
"""
Fishing cat long-read WGS - all finalized poster/presentation panels.

    python3 FCat_figures.py [outdir]

Writes FCat_figures.png and FCat_figures.pdf (six panels, A-F).
Samples: FCat_HiFi = Thailand, PacBio HiFi, 9.6x

         WBFC01, WBFC02 = India, ONT R10.4.1, 8.5x / 10.1x

References: fishing cat UM_Priviv_1.0 ("Anna"); Asian leopard cat Fcat_Pben_1.1 (outgroup)

All panels: autosomes only (X, mitogenome and unplaced scaffolds excluded).

"""

import sys

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt

from matplotlib.patches import Patch



OUT = sys.argv[1].rstrip("/") if len(sys.argv) > 1 else "."



# ---- design tokens (validated categorical palette) ----

BLUE, ORANGE, AQUA, YELLOW, VIOLET = "#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#6250d6"

GREEN, MAGENTA = "#008300", "#e87ba4"
DARK, LIGHT = "#52514e", "#b9b8b1"          # fishing cat ref / leopard cat ref
INK, INK2, MUTED, SURF, BAND = "#0b0b0b", "#52514e", "#8a8984", "#fcfcfb", "#e9e8e4"

plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10, "axes.edgecolor": MUTED,
                     "axes.labelcolor": INK2, "xtick.color": INK2, "ytick.color": INK2,
                     "figure.facecolor": SURF, "axes.facecolor": SURF})
BINS = ["1 bp", "2–5 bp", "6–20 bp", ">20 bp"]

fig = plt.figure(figsize=(15, 16.5))
gs = fig.add_gridspec(3, 2, width_ratios=[1, 1.25], wspace=0.45, hspace=0.55)



# ============== A: heterozygosity on two references ==============

# bcftools stats PSC nHets / callable bp; Anna 1,801,651,894 bp; leopard cat 1,803,702,525 bp

ax = fig.add_subplot(gs[0, 0])

het = {"FCat_HiFi": [0.000836, 0.000864],

       "WBFC01":    [0.000682, 0.000699],

       "WBFC02":    [0.000691, 0.000704]}

w = 0.24

for i, (name, v) in enumerate(het.items()):

    xs = [r + (i - 1) * (w + 0.03) for r in range(2)]

    ax.bar(xs, [x * 1e3 for x in v], width=w, color=BLUE if i == 0 else ORANGE,

           edgecolor=SURF, linewidth=2, hatch="//" if i == 2 else "")

    for x, y in zip(xs, v):

        ax.text(x, y * 1e3 + 0.012, f"{y*1e3:.3f}", ha="center", va="bottom",

                fontsize=8, color=INK2, rotation=90)

ax.set_xticks([0, 1])

ax.set_xticklabels(["Fishing cat ref\n(Anna)", "Leopard cat ref\n(outgroup)"])

ax.set_ylabel("Heterozygous SNPs per kb (autosomes)")

ax.set_ylim(0, 1.12)

for r, lab in zip([0, 1], ["India/Thai\n0.82–0.83", "India/Thai\n0.81–0.82"]):

    ax.text(r, 1.0, lab, ha="center", va="bottom", fontsize=10, color=INK)

ax.legend(handles=[Patch(color=BLUE, label="Thailand (HiFi)"),

                   Patch(color=ORANGE, label="WBFC01 (ONT)"),

                   Patch(facecolor=ORANGE, hatch="//", edgecolor=SURF, label="WBFC02 (ONT)")],

          loc="upper center", fontsize=8, frameon=False, ncol=3,

          bbox_to_anchor=(0.5, -0.16), handlelength=1.2, columnspacing=0.8)

ax.spines[["top", "right"]].set_visible(False)

ax.set_title("A  Reference bias ruled out", loc="left", fontsize=11.5, color=INK, fontweight="bold")





# ============== B: het indel count vs SNP prediction ==============

# typecount on complete-case VCFs (all three animals genotyped)

hifi_het = {"anna": [76189, 71863, 17814, 4303], "leo": [77664, 68789, 20119, 5419]}
hifi_snp = {"anna": 1271885, "leo": 1267526}
ont_het = {"anna": {"WBFC01": (1115108, [75557, 62534, 14667, 2377]),
                    "WBFC02": (1122056, [74810, 62260, 14689, 2302])},
           "leo":  {"WBFC01": (1122348, [85913, 62059, 15045, 2976]),
                    "WBFC02": (1125177, [84892, 61608, 15262, 3073])}}
devB = {r: [sum(100 * (o[b] - hifi_het[r][b] * hs / hifi_snp[r]) / (hifi_het[r][b] * hs / hifi_snp[r])
                for hs, o in ont_het[r].values()) / 2 for b in range(4)] for r in ("anna", "leo")}

ax = fig.add_subplot(gs[0, 1])
ax.axhspan(-5, 5, color=BAND, zorder=0)
ax.axhline(0, color=MUTED, lw=1)
ax.text(3.45, 5.8, "±5%: matches SNPs", fontsize=10.5, color=INK2, ha="right", va="bottom")

ax.text(0.0, -0.2, "0 -> indel count matches the SNPs.\n + -> extra\n ONT calls, − -> missed calls. "
                   "\n0 -> indels follow the SNPs.", transform=ax.transAxes, fontsize=18, color=INK2)
