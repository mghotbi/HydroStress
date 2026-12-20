#!/usr/bin/env Rscript
# Figure 1 | Rhizosphere redox chemistry along the domestication panel under control, flooding and dual stress.
# Usage: Rscript gradient_gams.R && LC_ALL=C.UTF-8 Rscript fig1_final.R   ->  out/Fig1_soil_final_R.*
source("gamfig_common.R")
SOIL <- list(list("Iron.Fe.", "Fe", "Fe (ppm)", c(0, 900), c(0, 300, 600)), list("Manganese.Mn..", "Mn", "Mn (ppm)", c(0, 375), c(0, 100, 200)),
             list("Ammonium.Nitrogen", "NH4", expression(NH[4]*"–N (ppm)"), c(0, 24), c(0, 5, 10, 15)), list("Nitrate.Nitrogen.NO3N.", "NO3", expression(NO[3]*"–N (ppm)"), c(0, 17.5), c(0, 4, 8, 12)))
tops <- lapply(SOIL, function(v) panel(soil, v[[1]], v[[2]], c("Control", "Flooding", "Dual stress"), c(-0.2, 0, 0.2), v[[3]], v[[4]], v[[5]], msize = 0.95, dy = 0.1))
fig <- lg / wrap_plots(tops, nrow = 1) / xl / class_key() + plot_layout(heights = c(0.1, 1, 0.1, 0.24)) + plot_annotation(tag_levels = list(c("", "a", "b", "c", "d", "", "")))
save_fig(fig, "Fig1_soil_final", W_MM, 62); cat("Fig 1 soil (R) written\n")
