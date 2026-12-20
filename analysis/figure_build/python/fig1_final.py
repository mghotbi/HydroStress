#!/usr/bin/env python3
"""Figure 1 | Rhizosphere redox chemistry along the domestication panel under control, flooding and dual stress.
Usage: Rscript gradient_gams.R && python fig1_final.py   ->  out/Fig1_soil_final.*"""
from gamfig_common import *
fig = plt.figure(figsize=(W_MM * S.MM, 62 * S.MM)); gs = fig.add_gridspec(1, 4, left=0.068, right=0.99, top=0.83, bottom=0.3, wspace=0.46)
SOIL = [("Iron.Fe.", "Fe", "Fe (ppm)", (0, 900), [0, 300, 600]), ("Manganese.Mn..", "Mn", "Mn (ppm)", (0, 375), [0, 100, 200]),
        ("Ammonium.Nitrogen", "NH4", "NH$_4$–N (ppm)", (0, 24), [0, 5, 10, 15]), ("Nitrate.Nitrogen.NO3N.", "NO3", "NO$_3$–N (ppm)", (0, 17.5), [0, 4, 8, 12])]
for k, (col, var, yl, ylim, ticks) in enumerate(SOIL):
    ax = fig.add_subplot(gs[0, k])
    for t, off in zip(TRTS, (-0.2, 0, 0.2)): series(ax, soil, col, var, t, off, 9)
    frame(ax, yl, ylim, ticks, "abcd"[k], False); stat_rows(ax, var, TRTS, dy=0.1)
fig.text(0.53, 0.2, "Genotype (wild → modern)", ha="center", va="center", fontsize=FS)
treatment_key(fig); class_key(fig, 0.01); save(fig, "Fig1_soil_final")
