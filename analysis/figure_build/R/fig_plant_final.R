#!/usr/bin/env Rscript
# Figure 2 | Leaf chlorophyll along the domestication panel under control, flooding and dual stress.
# Usage: Rscript gradient_gams.R && LC_ALL=C.UTF-8 Rscript fig_plant_final.R   ->  out/Fig2_plant_final_R.*
source("gamfig_common.R")
pe <- panel(plant, "SPAD", "SPAD", TRTS, c(-0.22, 0, 0.22), "Leaf chlorophyll (SPAD)", c(0, 50), c(0, 15, 30, 45), numbers = TRUE, msize = 1.4, sx = 0.815, dy = 0.09, gap = 0.014) + labs(x = "Genotype (wild → modern)")
fig <- lg / pe / class_key() + plot_layout(heights = c(0.1, 1, 0.24))
save_fig(fig, "Fig2_plant_final", W_MM, 66); cat("Fig 2 plant (R) written\n")
