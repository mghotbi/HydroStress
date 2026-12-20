#!/usr/bin/env Rscript
# Statistics for the soil (Fig. 1) and plant (Fig. 2) figures: does the baseline, and does the response to flooding, follow the domestication ranking?
# GAMs with at most one bend (k = 3) and genotype as random effect; flooding effect and its interaction with the ranking from mixed models.
# Usage: Rscript fig1_stats.R   ->  fig_data/fig1_flood_effects.csv, fig_data/fig1_gam_pred.csv, fig_data/fig1_gam_stats.csv, fig_data/fig1_response_pots.csv
suppressMessages(library(mgcv))
rk <- read.csv("fig_data/genotype_rank.csv")
soil <- read.csv("fig_data/soil_data.csv", row.names = 1, check.names = TRUE); soil <- soil[soil$Class. != "Bulk", ]
plant <- read.csv("fig_data/plant_data.csv", row.names = 1); plant <- plant[trimws(plant$Class) != "Bulk", ]
VARS <- list(Fe = list(soil, "Iron.Fe."), Mn = list(soil, "Manganese.Mn.."), NH4 = list(soil, "Ammonium.Nitrogen"), NO3 = list(soil, "Nitrate.Nitrogen.NO3N."), SPAD = list(plant, "SPAD"))
grid <- data.frame(rank = seq(0, 6, length.out = 61)); eff <- list(); pred <- list(); st <- list(); pots <- list()
smooth_fit <- function(dd, v, what) { g <- gam(y ~ s(rank, k = 3) + s(Genotype, bs = "re"), data = dd, method = "REML"); sm <- summary(g)$s.table
  p <- predict(g, cbind(grid, Genotype = dd$Genotype[1]), exclude = "s(Genotype)", se.fit = TRUE)
  pred[[paste(v, what)]] <<- data.frame(variable = v, what = what, rank = grid$rank, fit = p$fit, lo = p$fit - 1.96 * p$se.fit, hi = p$fit + 1.96 * p$se.fit)
  st[[paste(v, what)]] <<- data.frame(variable = v, what = what, n = nrow(dd), edf = sm[1, "edf"], P_smooth = sm[1, "p-value"], dev_expl = summary(g)$dev.expl) }
for (v in names(VARS)) {
  d <- merge(VARS[[v]][[1]], rk); d <- d[d$Treatment %in% c("Control", "Flooding"), ]; d$y <- d[[VARS[[v]][[2]]]]; d <- d[!is.na(d$y), ]; d$Genotype <- factor(d$Genotype); d$fl <- as.numeric(d$Treatment == "Flooding")
  m <- gam(log(y) ~ fl + s(Genotype, bs = "re") + s(Genotype, fl, bs = "re"), data = d, method = "REML"); s <- summary(m)$p.table["fl", ]
  mi <- gam(log(y) ~ fl * rank + s(Genotype, bs = "re") + s(Genotype, fl, bs = "re"), data = d, method = "REML")
  eff[[v]] <- data.frame(variable = v, n = nrow(d), log2fc = s[1] / log(2), lo = (s[1] - 1.96 * s[2]) / log(2), hi = (s[1] + 1.96 * s[2]) / log(2), pct = 100 * (exp(s[1]) - 1), pct_lo = 100 * (exp(s[1] - 1.96 * s[2]) - 1),
                         pct_hi = 100 * (exp(s[1] + 1.96 * s[2]) - 1), P = s[4], P_interaction_rank = summary(mi)$p.table["fl:rank", 4])
  smooth_fit(d[d$Treatment == "Control", ], v, "control"); smooth_fit(d[d$Treatment == "Flooding", ], v, "flooding")
  cm <- tapply(d$y[d$fl == 0], d$Genotype[d$fl == 0], mean); r <- d[d$fl == 1, c("Genotype", "rank", "y")]; r$y <- log2(r$y / cm[as.character(r$Genotype)])      # response of each flooded pot: log2 fold change against its genotype's control mean
  smooth_fit(r, v, "response"); pots[[v]] <- data.frame(variable = v, Genotype = r$Genotype, rank = r$rank, log2fc = r$y) }
E <- do.call(rbind, eff); S <- do.call(rbind, st)
write.csv(E, "fig_data/fig1_flood_effects.csv", row.names = FALSE); write.csv(do.call(rbind, pred), "fig_data/fig1_gam_pred.csv", row.names = FALSE); write.csv(S, "fig_data/fig1_gam_stats.csv", row.names = FALSE)
write.csv(do.call(rbind, pots), "fig_data/fig1_response_pots.csv", row.names = FALSE); print(E[, c("variable", "pct", "pct_lo", "pct_hi", "P", "P_interaction_rank")], digits = 3, row.names = FALSE); print(S, digits = 3, row.names = FALSE)
