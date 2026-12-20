#!/usr/bin/env python3
"""Figure 2 | Leaf chlorophyll along the domestication panel under control, flooding and dual stress.
Usage: Rscript gradient_gams.R && python fig_plant_final.py   ->  out/Fig2_plant_final.*"""
from gamfig_common import *
fig = plt.figure(figsize=(W_MM * S.MM, 66 * S.MM)); ax = fig.add_gridspec(1, 1, left=0.068, right=0.99, top=0.88, bottom=0.33).subplots()
for t, off in zip(TRTS, (-0.22, 0, 0.22)): series(ax, plant, "SPAD", "SPAD", t, off)
frame(ax, "Leaf chlorophyll (SPAD)", (0, 50), [0, 15, 30, 45], "", True); ax.set_xlabel("Genotype (wild → modern)", labelpad=3); stat_rows(ax, "SPAD", TRTS, x0=0.815, dy=0.09, gap=0.014)
treatment_key(fig); class_key(fig, 0.01); save(fig, "Fig2_plant_final")
