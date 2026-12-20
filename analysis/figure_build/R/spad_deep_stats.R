#!/usr/bin/env Rscript
# SPAD along the domestication ranking: (1) control trend with 95% band for the figure, (2) how precisely the data bound a change of the
# stress response along the ranking (interval for the difference in slopes), (3) leave-one-genotype-out robustness, (4) variance components.
# Usage: Rscript spad_deep_stats.R  ->  fig_data/spad_trend_control.csv, fig_data/spad_deep_stats.csv
suppressMessages({library(lme4); library(lmerTest); library(emmeans)})
rk <- read.csv("fig_data/genotype_rank.csv"); d <- read.csv("fig_data/plant_data.csv", row.names = 1); d <- d[trimws(d$Class) != "Bulk" & !is.na(d$SPAD), ]; d <- merge(d, rk)
d$Treatment <- factor(sub("FloodingHerbivory", "Dual stress", d$Treatment), c("Control", "Flooding", "Herbivory", "Dual stress")); d$Genotype <- factor(d$Genotype); d$y <- log(d$SPAD)
# 1. control trend (pots, genotype as random effect); back-transformed prediction with Kenward-Roger interval
mc <- lmer(y ~ rank + (1 | Genotype), data = d[d$Treatment == "Control", ]); p <- as.data.frame(emmeans(mc, ~ rank, at = list(rank = seq(0, 6, 0.25))))
write.csv(data.frame(rank = p$rank, fit = exp(p$emmean), lo = exp(p$lower.CL), hi = exp(p$upper.CL)), "fig_data/spad_trend_control.csv", row.names = FALSE)
co <- coef(summary(mc, ddf = "Kenward-Roger"))["rank", ]; out <- list(data.frame(item = "control: change per class (%)", est = 100 * (exp(co[1]) - 1), lo = 100 * (exp(co[1] - qt(.975, co[3]) * co[2]) - 1), hi = 100 * (exp(co[1] + qt(.975, co[3]) * co[2]) - 1), P = co[5]))
# 2. difference in slope between each stress and control: the interval bounds how much the response could change per class
m <- lmer(y ~ Treatment * rank + (1 | Genotype) + (1 | Genotype:Treatment), data = d); tr <- as.data.frame(contrast(emtrends(m, ~ Treatment, var = "rank"), "trt.vs.ctrl", adjust = "none"), infer = TRUE)
for (i in 1:3) out[[length(out) + 1]] <- data.frame(item = paste0("response slope, ", tr$contrast[i], " (% per class)"), est = 100 * (exp(tr$estimate[i]) - 1), lo = 100 * (exp(tr$lower.CL[i]) - 1), hi = 100 * (exp(tr$upper.CL[i]) - 1), P = tr$p.value[i])
for (i in 1:3) out[[length(out) + 1]] <- data.frame(item = paste0("same, over the whole gradient (6 classes), ", tr$contrast[i], " (%)"), est = 100 * (exp(6 * tr$estimate[i]) - 1), lo = 100 * (exp(6 * tr$lower.CL[i]) - 1), hi = 100 * (exp(6 * tr$upper.CL[i]) - 1), P = tr$p.value[i])
# 3. leave one genotype out: control slope and its P value
loo <- t(sapply(levels(d$Genotype), function(g) { f <- lmer(y ~ rank + (1 | Genotype), data = d[d$Treatment == "Control" & d$Genotype != g, ]); k <- coef(summary(f, ddf = "Kenward-Roger"))["rank", ]; c(100 * (exp(k[1]) - 1), k[5]) }))
out[[length(out) + 1]] <- data.frame(item = "control slope, leave-one-genotype-out range (% per class); P = largest", est = NA, lo = min(loo[, 1]), hi = max(loo[, 1]), P = max(loo[, 2]))
# 4. variance components of the full model (share of random variance)
vc <- as.data.frame(VarCorr(m)); vc$share <- 100 * vc$vcov / sum(vc$vcov)
for (i in seq_len(nrow(vc))) out[[length(out) + 1]] <- data.frame(item = paste0("variance share, ", vc$grp[i], " (%)"), est = vc$share[i], lo = NA, hi = NA, P = NA)
O <- do.call(rbind, out); write.csv(O, "fig_data/spad_deep_stats.csv", row.names = FALSE); print(O, digits = 3, row.names = FALSE)
# 5. GAM per treatment for the figure: SPAD ~ s(ranking, k = 3) + genotype random effect (REML); smooth without the genotype effect, 95% band
suppressMessages(library(mgcv)); gp <- list(); gs <- list(); grid <- data.frame(rank = seq(-0.6, 6.4, length.out = 71))   # slightly beyond 0-6 because genotypes are drawn around their class position
for (t in c("Control", "Flooding", "Dual stress")) { x <- d[d$Treatment == t, ]; x$Genotype <- droplevels(x$Genotype); g <- gam(SPAD ~ s(rank, k = 3) + s(Genotype, bs = "re"), data = x, method = "REML")
  p <- predict(g, cbind(grid, Genotype = x$Genotype[1]), exclude = "s(Genotype)", se.fit = TRUE); sm <- summary(g)$s.table
  gp[[t]] <- data.frame(Treatment = t, rank = grid$rank, fit = p$fit, lo = p$fit - 1.96 * p$se.fit, hi = p$fit + 1.96 * p$se.fit)
  gs[[t]] <- data.frame(Treatment = t, n = nrow(x), edf = sm[1, "edf"], P_smooth = sm[1, "p-value"], dev_expl = summary(g)$dev.expl) }
write.csv(do.call(rbind, gp), "fig_data/spad_gam_pred.csv", row.names = FALSE); write.csv(do.call(rbind, gs), "fig_data/spad_gam_stats.csv", row.names = FALSE); print(do.call(rbind, gs), digits = 3, row.names = FALSE)
