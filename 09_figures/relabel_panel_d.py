#!/usr/bin/env python3
"""
Panel D: keep the ORIGINAL chromosome-wide SV figure exactly as it is (every bar,
dot and window untouched) and replace only its axis labels with larger text.

    python3 relabel_panel_d.py [in.png] [out.png]

Defaults: fig_sv_chrom_map.png -> fig_sv_chrom_map_relabelled.png

What it does to the image:
  1. blanks the three original y-axis labels (the strip left of the y tick numbers)
     and the original x-axis label (the row under the chromosome numbers);
  2. widens the canvas on the left and bottom to make room;
  3. draws the new labels in DejaVu Sans, the font the figure was plotted in.

Label size: LABEL_PX is the font size in pixels. 26 px is 12 pt when the figure is
placed ~10.7 in wide (the panel D cell on the 48 x 36 in poster); 32 px is 15 pt.
"""
import os
import sys
import matplotlib
from PIL import Image, ImageDraw, ImageFont

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "fig_sv_chrom_map.png")
DST = sys.argv[2] if len(sys.argv) > 2 else os.path.join(HERE, "fig_sv_chrom_map_relabelled.png")

LABEL_PX = 26
INK = (40, 40, 40)
BG = (254, 254, 254)               # the original figure background, not pure white
FONT = ImageFont.truetype(
    os.path.join(os.path.dirname(matplotlib.__file__), "mpl-data/fonts/ttf/DejaVuSans.ttf"),
    LABEL_PX)

# ---- geometry of the original 1531 x 866 figure (measured from its pixels) ----
YLAB_STRIP = 45                    # x < 45 holds only the old y-axis labels
XLAB_ROWS = (834, 865)             # rows holding only the old x-axis label
XLAB_CENTRE = 769                  # x centre of the old x-axis label
TRACKS = [(43, 404), (428, 608), (632, 813)]   # y extent of the three tracks

# new label text; each list item is one line (first line farthest from the axis)
YLABELS = [
    ["SVs per window", "(India up / Thai down)"],
    ["India share", "011/(011+100)"],
    ["Anna-specific", "(111)"],
]
XLABEL = "Chromosome number (NC_0625xx)"

PAD_L, PAD_B = 60, 14               # canvas added on the left and at the bottom

im = Image.open(SRC).convert("RGB")
W, H = im.size
if (W, H) != (1531, 866):
    sys.exit(f"expected the 1531 x 866 original, got {W} x {H}")
im = im.crop((0, 0, W, H - 1))      # drop the 1-px grey border on the last row
H -= 1

d = ImageDraw.Draw(im)
d.rectangle([0, 0, YLAB_STRIP - 1, H - 1], fill=BG)          # old y labels
d.rectangle([0, XLAB_ROWS[0], W - 1, H - 1], fill=BG)         # old x label
# the two-line old labels in the middle and bottom tracks were wider than the
# strip; blank their tails too (rows chosen to miss the y tick numbers)
d.rectangle([YLAB_STRIP, 460, 52, 575], fill=BG)
d.rectangle([YLAB_STRIP, 700, 52, 745], fill=BG)
d.line([(0, 3), (W - 1, 3)], fill=BG)                         # stray frame line

out = Image.new("RGB", (W + PAD_L, H + PAD_B), BG)
out.paste(im, (PAD_L, 0))
d = ImageDraw.Draw(out)

line_h = int(LABEL_PX * 1.22)
right_edge = YLAB_STRIP + PAD_L - 8          # labels end just left of the y tick numbers
for lines, (y0, y1) in zip(YLABELS, TRACKS):
    w = int(max(FONT.getlength(t) for t in lines)) + 4
    h = line_h * len(lines)
    blk = Image.new("RGBA", (w, h), (255, 255, 255, 0))
    bd = ImageDraw.Draw(blk)
    for i, t in enumerate(lines):
        bd.text(((w - FONT.getlength(t)) / 2, i * line_h), t, font=FONT, fill=INK)
    blk = blk.rotate(90, expand=True)        # reads bottom to top, like matplotlib
    cy = (y0 + y1) // 2
    out.paste(blk, (right_edge - blk.width, cy - blk.height // 2), blk)

tw = FONT.getlength(XLABEL)
d.text((PAD_L + XLAB_CENTRE - tw / 2, 837), XLABEL, font=FONT, fill=INK)

out.save(DST)
print(f"wrote {DST}  ({out.width} x {out.height})")
