#!/usr/bin/env Rscript
# Plant responses (SPAD, shoot dry biomass) to flooding, herbivory and their combination across the domestication ranking.
# Pot-level linear mixed models on the log scale: genotype as random intercept with a random treatment effect; Satterthwaite tests; the
# treatment x ranking terms test whether the response changes from wild to modern. Genotype-level Spearman and exact-permutation checks are added.
# Usage: Rscript plant_stats.R  ->  fig_data/plant_stats_effects.csv, fig_data/plant_stats_retained.csv
suppressMessages({library(lme4); library(lmerTest); library(emmeans)})
rk <- read.csv("fig_data/genotype_rank.csv"); d <- read.csv("fig_data/plant_data.csv", row.names = 1); d <- d[trimws(d$Class) != "Bulk", ]; d <- merge(d, rk)
d$Treatment <- factor(sub("FloodingHerbivory", "Dual stress", d$Treatment), c("Control", "Flooding", "Herbivory", "Dual stress")); d$Genotype <- factor(d$Genotype); d$rc <- d$rank - mean(rk$rank)
out <- list(); ret <- list()
for (v in c("SPAD", "Dry.Biomass")) {
  x <- d[!is.na(d[[v]]) & d[[v]] > 0, ]; x$y <- log(x[[v]])
  m <- lmer(y ~ Treatment * rc + (1 | Genotype) + (1 | Genotype:Treatment), data = x)        # genotype-by-treatment variance = random treatment effect
  a <- anova(m); co <- summary(m)$coefficients
  em <- as.data.frame(contrast(emmeans(m, ~ Treatment, at = list(rc = 0)), "trt.vs.ctrl", adjust = "dunnett"), infer = TRUE)
  ds <- as.data.frame(contrast(emmeans(m, ~ Treatment, at = list(rc = 0)), list(dual_vs_flooding = c(0, -1, 0, 1))), infer = TRUE)
  tr <- as.data.frame(emtrends(m, ~ Treatment, var = "rc"), infer = TRUE)
  cat("\n==", v, "==\n"); print(a, digits = 3); print(em, digits = 3); print(ds, digits = 3); print(tr, digits = 3)
  for (i in seq_len(nrow(em))) out[[paste(v, i)]] <- data.frame(variable = v, contrast = em$contrast[i], pct = 100 * (exp(em$estimate[i]) - 1), lo = 100 * (exp(em$lower.CL[i]) - 1), hi = 100 * (exp(em$upper.CL[i]) - 1), P = em$p.value[i])
  out[[paste(v, "ds")]] <- data.frame(variable = v, contrast = "Dual stress - Flooding", pct = 100 * (exp(ds$estimate) - 1), lo = 100 * (exp(ds$lower.CL) - 1), hi = 100 * (exp(ds$upper.CL) - 1), P = ds$p.value)
  out[[paste(v, "int")]] <- data.frame(variable = v, contrast = "Treatment x ranking (F test)", pct = NA, lo = NA, hi = NA, P = a["Treatment:rc", "Pr(>F)"])
  g <- tapply(x[[v]], list(x$Genotype, x$Treatment), mean); g <- g[rk$Genotype, ]
  for (t in c("Flooding", "Herbivory", "Dual stress")) { r <- g[, t] / g[, "Control"]; ok <- !is.na(r); s <- suppressWarnings(cor.test(rk$rank[ok], r[ok], method = "spearman"))
    set.seed(1); pp <- mean(abs(replicate(9999, cor(sample(rk$rank[ok]), r[ok], method = "spearman"))) >= abs(s$estimate) - 1e-12)
    ret[[paste(v, t)]] <- data.frame(variable = v, treatment = t, n = sum(ok), mean_retained_pct = 100 * mean(r[ok]), min = 100 * min(r[ok]), max = 100 * max(r[ok]), rho = unname(s$estimate), P = s$p.value, P_perm = pp) } }
E <- do.call(rbind, out); R <- do.call(rbind, ret); write.csv(E, "fig_data/plant_stats_effects.csv", row.names = FALSE); write.csv(R, "fig_data/plant_stats_retained.csv", row.names = FALSE)
cat("\n"); print(E, digits = 3, row.names = FALSE); print(R, digits = 3, row.names = FALSE)
