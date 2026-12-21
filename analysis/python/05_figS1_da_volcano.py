#!/usr/bin/env python3
"""Supplementary figure: genus-level response to waterlogging, all markers.

Shows every genus tested in results/genus_da_flooding.csv as effect size against
significance, and labels the nine genera drawn in Fig. 4f. Run from the repository
root:  python3 analysis/python/05_figS1_da_volcano.py
Output: figures/FigS1_genus_da_flooding.pdf, .png
"""
import csv
import math
from collections import defaultdict
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager

FONT = next(n for n in ["Liberation Sans", "Arial", "DejaVu Sans"]
            if n in {f.name for f in font_manager.fontManager.ttflist})
matplotlib.rcParams.update({"font.family": FONT, "pdf.fonttype": 42, "ps.fonttype": 42,
                            "text.color": "black", "axes.labelcolor": "black",
                            "xtick.color": "black", "ytick.color": "black",
                            "axes.edgecolor": "black"})
mm = 1 / 25.4
MARKERS = ["16S", "ITS", "nosZ", "acdS"]
SHOWN = {"16S": ["Bacillus", "Gaiella", "67-14"],
         "ITS": ["Trichocladium", "Ascobolus", "Humicola"],
         "acdS": ["Acidovorax", "Agromyces", "Variovorax"],
         "nosZ": []}
FILL = {"16S": "#2F6DB5", "ITS": "#8C7DC0", "nosZ": "#3F8F78", "acdS": "#C2479F"}

rows = defaultdict(list)
with open("results/genus_da_flooding.csv", encoding="utf-8-sig", newline="") as fh:
    for r in csv.DictReader(fh):
        rows[r["marker"]].append((r["genus"], float(r["slope"]), float(r["q"])))
# a q of exactly 0 is below double precision; plot it at the smallest positive q
floor = min(q for v in rows.values() for _, _, q in v if q > 0)

fig, axes = plt.subplots(1, 4, figsize=(175 * mm, 52 * mm))
for ax, mk in zip(axes, MARKERS):
    data = rows[mk]
    nsig = sum(1 for _, _, q in data if q < 0.05)
    marks = []
    for g, b, q in data:
        y = -math.log10(max(q, floor))
        sig = q < 0.05
        ax.scatter(b, y, s=7 if sig else 5, facecolor=FILL[mk] if sig else "none",
                   edgecolor=FILL[mk] if sig else "#9AA5AD", linewidth=.45, zorder=3)
        if g in SHOWN[mk]:
            marks.append((g, b, y))
    ytop = max(y for _, _, y in
               [(g, b, -math.log10(max(q, floor))) for g, b, q in data])
    ax.set_ylim(-0.04 * ytop, ytop * 1.26)
    for i, (g, b, y) in enumerate(sorted(marks, key=lambda z: -z[2])):
        dx, dy = (7, 9 - 11 * i) if b >= 0 else (-7, 9 - 11 * i)
        ax.annotate(g, (b, y), textcoords="offset points", xytext=(dx, dy),
                    ha="left" if b >= 0 else "right", fontsize=5.4,
                    fontstyle="normal" if g[0].isdigit() else "italic", color="black",
                    zorder=6, arrowprops=dict(arrowstyle="-", lw=.4, color="black",
                                              shrinkA=0, shrinkB=1.5))
    ax.axhline(-__import__("math").log10(0.05), color="black", lw=.6, ls=(0, (3, 2)), zorder=2)
    ax.axvline(0, color="black", lw=.6, zorder=2)
    name = "16S rRNA gene" if mk == "16S" else mk
    ax.set_title("%s   %d tested, %d at q < 0.05" % (name, len(data), nsig),
                 fontsize=6.4, color="black", pad=4,
                 fontstyle="italic" if mk in ("nosZ", "acdS") else "normal")
    ax.tick_params(labelsize=5.8, width=.6, length=2.4, color="black")
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_linewidth(.7)
    ax.set_xlabel("CLR effect, flooding \u2212 control", fontsize=6.2)
axes[0].set_ylabel("\u2212log\u2081\u2080 q", fontsize=6.2)
fig.tight_layout(pad=.5)
Path("figures").mkdir(exist_ok=True)
fig.savefig("figures/FigS1_genus_da_flooding.pdf", facecolor="white")
fig.savefig("figures/FigS1_genus_da_flooding.png", dpi=600, facecolor="white")
print("wrote figures/FigS1_genus_da_flooding.pdf and .png")
