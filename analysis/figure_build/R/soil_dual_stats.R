#!/usr/bin/env Rscript
# Soil variables: effect of flooding and of dual stress against control, and dual stress against flooding (mixed models on log pot values,
# genotype and genotype x treatment as random effects; Kenward-Roger). Usage: Rscript soil_dual_stats.R -> fig_data/soil_dual_stats.csv
suppressMessages({library(lme4); library(lmerTest); library(emmeans)})
soil <- read.csv("fig_data/soil_data.csv", row.names = 1, check.names = TRUE); soil <- soil[soil$Class. != "Bulk" & soil$Treatment != "Herbivory", ]
soil$Treatment <- factor(sub("DualStress", "Dual stress", soil$Treatment), c("Control", "Flooding", "Dual stress")); out <- list()
for (v in c(Fe = "Iron.Fe.", Mn = "Manganese.Mn..", NH4 = "Ammonium.Nitrogen", NO3 = "Nitrate.Nitrogen.NO3N.")) { x <- soil[!is.na(soil[[v]]), ]; x$y <- log(x[[v]])
  m <- lmer(y ~ Treatment + (1 | Genotype) + (1 | Genotype:Treatment), data = x); e <- emmeans(m, ~ Treatment)
  k <- as.data.frame(contrast(e, list(`Flooding - Control` = c(-1, 1, 0), `Dual stress - Control` = c(-1, 0, 1), `Dual stress - Flooding` = c(0, -1, 1))), infer = TRUE)
  out[[v]] <- data.frame(variable = v, contrast = k$contrast, pct = 100 * (exp(k$estimate) - 1), lo = 100 * (exp(k$lower.CL) - 1), hi = 100 * (exp(k$upper.CL) - 1), P = k$p.value) }
O <- do.call(rbind, out); write.csv(O, "fig_data/soil_dual_stats.csv", row.names = FALSE); print(O, digits = 3, row.names = FALSE)
