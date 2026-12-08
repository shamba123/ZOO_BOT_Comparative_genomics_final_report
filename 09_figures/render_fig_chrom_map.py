#!/usr/bin/env python3
"""
Re-plot the chromosome-wide SV map (poster panel D) at poster font sizes.

Run on HiPerGator, where the SV calls and the callable mask live:

    module load bcftools bedtools python
    python3 render_fig_chrom_map.py            # uses the defaults below
    python3 render_fig_chrom_map.py --windows sv_windows_5Mb.tsv   # re-plot only

It writes fig_sv_chrom_map_hires.png next to itself. Copy that file into the
poster folder; render_panels.py picks it up automatically in place of the old
low-resolution image.

Why this exists: the panel D image taken from the abstract document is a raster
whose internal fonts were sized for a small figure, so they cannot be enlarged
afterwards. The figure has to be drawn again, which is what this does, using
exactly the font sizes render_panels.py uses for every other panel.
"""
import argparse
import os
import subprocess
import sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
B = "/orange/baer/shambadeb/FCat_Long_Read"

ap = argparse.ArgumentParser()
ap.add_argument("--vcf", default=f"{B}/sv_analysis/FCat_SV_reportable.vcf.gz")
ap.add_argument("--tr", default=f"{B}/sv_analysis/tandem_repeats.bed")
ap.add_argument("--callable", default=f"{B}/callable/shared_callable_anna_auto.bed")
ap.add_argument("--genome", default=f"{B}/sv_analysis/annot/auto.genome")
ap.add_argument("--windows", default=None, help="skip counting, re-plot this TSV")
ap.add_argument("--win", type=int, default=5_000_000)
ap.add_argument("--min-callable", type=float, default=0.5)
ap.add_argument("--out", default=os.path.join(HERE, "fig_sv_chrom_map_hires.png"))
a = ap.parse_args()

# ---- font sizes: edit these two and nothing else ----
FS_LABEL = 15        # the three y-axis labels and the x-axis label
FS_TICK = 13         # the numbers on the axes
FS_LEGEND, FS_NOTE = 14, 14
CW, CH, DPI = 10.72, 7.45, 150        # exactly the image area of the panel D cell,
                                      # so render_panels.py places it 1:1 and no
                                      # font is shrunk by rescaling

RED, BLUE, GREY = "#c0392b", "#2a78d6", "#b9b8b1"
INK, INK2, MUTED, SURF = "#0b0b0b", "#52514e", "#8a8984", "#ffffff"
plt.rcParams.update({"font.family": "DejaVu Sans", "axes.edgecolor": MUTED,
                     "axes.labelcolor": INK2, "xtick.color": INK2, "ytick.color": INK2,
                     "axes.labelsize": FS_LABEL, "xtick.labelsize": FS_TICK,
                     "ytick.labelsize": FS_TICK, "legend.fontsize": FS_LEGEND,
                     "figure.facecolor": SURF, "axes.facecolor": SURF})

WIN_TSV = a.windows or os.path.join(HERE, "sv_windows_5Mb.tsv")


def sh(cmd):
    print("+", cmd, file=sys.stderr)
    return subprocess.run(cmd, shell=True, check=True, text=True,
                          capture_output=True).stdout


# ---------------------------------------------------------------- count step
if a.windows is None:
    for f in (a.vcf, a.tr, a.callable, a.genome):
        if not os.path.exists(f):
            sys.exit(f"missing input: {f}\nPass --windows if you already have the table.")

    # 1. windows, and the callable fraction of each
    sh(f"bedtools makewindows -g {a.genome} -w {a.win} > _win.bed")
    sh(f"sort -k1,1 -k2,2n {a.callable} | bedtools merge > _call.bed")
    sh("bedtools coverage -a _win.bed -b _call.bed | cut -f1-3,7 > _win_cov.bed")

    # 2. strictly homozygous SVs outside tandem repeats, classified by pattern
    sh(f"""bcftools view -T ^{a.tr} -s FCat_HiFi,WBFC01,WBFC02 {a.vcf} \
        | bcftools query -f '%CHROM\\t%POS[\\t%GT]\\n' \
        | awk 'BEGIN{{OFS="\\t"}}
               {{ q=""; ok=1
                  for(i=3;i<=5;i++){{ if($i=="1/1"||$i=="1|1") q=q"1";
                                      else if($i=="0/0"||$i=="0|0") q=q"0";
                                      else {{ok=0; break}} }}
                  if(ok && (q=="011"||q=="100"||q=="111"))
                      print $1, $2-1, $2, q }}' > _sv.bed""")

    # 3. counts per window per pattern
    sh("""for p in 011 100 111; do
            awk -v p=$p '$4==p' _sv.bed | sort -k1,1 -k2,2n \
            | bedtools intersect -a _win.bed -b - -c \
            | awk -v p=$p 'BEGIN{OFS="\\t"}{print $1,$2,$3,p,$4}'
          done > _counts.tsv""")

    rows = {}
    for line in open("_counts.tsv"):
        c, s0, e, pat, n = line.split()
        rows.setdefault((c, int(s0), int(e)), {})[pat] = int(n)
    cov = {}
    for line in open("_win_cov.bed"):
        c, s0, e, f = line.split()
        cov[(c, int(s0), int(e))] = float(f)

    with open(WIN_TSV, "w") as fh:
        fh.write("chrom\tstart\tend\tcallable\tn011\tn100\tn111\n")
        for k in sorted(rows, key=lambda k: (k[0], k[1])):
            d = rows[k]
            fh.write(f"{k[0]}\t{k[1]}\t{k[2]}\t{cov.get(k, 0):.3f}"
                     f"\t{d.get('011', 0)}\t{d.get('100', 0)}\t{d.get('111', 0)}\n")
    for f in ("_win.bed", "_call.bed", "_win_cov.bed", "_sv.bed", "_counts.tsv"):
        os.remove(f)
    print("wrote", WIN_TSV)

# ---------------------------------------------------------------- plot step
win = []
with open(WIN_TSV) as fh:
    next(fh)
    for line in fh:
        c, s0, e, cal, n011, n100, n111 = line.split()
        if float(cal) >= a.min_callable:
            win.append((c, int(s0), float(cal), int(n011), int(n100), int(n111)))
if not win:
    sys.exit("no windows passed the callable filter")

chroms = sorted({w[0] for w in win})
x, band, i = [], [], 0
for ci, c in enumerate(chroms):
    ws = [w for w in win if w[0] == c]
    ws.sort(key=lambda w: w[1])
    band.append((i, i + len(ws), ci % 2 == 1, c))
    for _ in ws:
        x.append(i); i += 1
ordered = [w for c in chroms for w in sorted([w for w in win if w[0] == c], key=lambda w: w[1])]

fig, axes = plt.subplots(3, 1, figsize=(CW, CH), sharex=True,
                         gridspec_kw={"height_ratios": [2.0, 1.0, 1.0], "hspace": 0.18})
fig.subplots_adjust(left=0.115, right=0.99, top=0.935, bottom=0.135)

for ax in axes:
    for lo, hi, shade, _ in band:
        if shade:
            ax.axvspan(lo - 0.5, hi - 0.5, color="#f0efec", lw=0, zorder=0)
    ax.spines[["top", "right"]].set_visible(False)
    ax.tick_params(labelsize=FS_TICK)
    ax.set_xlim(-0.5, len(x) - 0.5)

ax = axes[0]
ax.bar(x, [w[3] for w in ordered], width=1.0, color=RED, label="India-shared (011)", zorder=2)
ax.bar(x, [-w[4] for w in ordered], width=1.0, color=BLUE, label="Thai-specific (100)", zorder=2)
ax.axhline(0, color=INK2, lw=1.0)
ax.set_ylabel("SVs per window\n(India up / Thai down)", fontsize=FS_LABEL)
ax.legend(frameon=False, fontsize=FS_LEGEND, loc="upper right", ncol=2)

ax = axes[1]
ax.scatter(x, [w[3] / (w[3] + w[4]) if (w[3] + w[4]) else float("nan") for w in ordered],
           s=7, color=INK2, zorder=2)
ax.axhline(0.5, color=INK2, lw=1.0, ls="--")
ax.set_ylim(0, 1); ax.set_yticks([0, 0.5, 1])
ax.set_ylabel("India share\n011/(011+100)", fontsize=FS_LABEL)

ax = axes[2]
ax.bar(x, [w[5] for w in ordered], width=1.0, color=GREY, zorder=2)
ax.set_ylabel("Anna-specific\n(111)", fontsize=FS_LABEL)
ax.set_xlabel("Chromosome number (NC_0625xx)", fontsize=FS_LABEL, labelpad=6)
ax.set_xticks([(lo + hi) / 2 - 0.5 for lo, hi, _, _ in band])
ax.set_xticklabels([c.split("_")[-1].split(".")[0][-2:] for _, _, _, c in band],
                   fontsize=FS_TICK)

fig.suptitle(f"Homozygous SVs outside tandem repeats, {a.win // 10**6} Mb windows, "
             f"callable \u2265 {a.min_callable}", fontsize=FS_NOTE, color=INK2, y=0.985)

fig.savefig(a.out, dpi=DPI, bbox_inches="tight")
print("wrote", a.out)
