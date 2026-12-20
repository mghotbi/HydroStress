#!/usr/bin/env Rscript
# Richness along the domestication ranking under control: sample-level mixed model (genotype as random effect, Kenward-Roger test)
# next to the genotype-level Spearman correlation with a permutation P value and a bootstrap 95% interval.
# Usage: Rscript microbiome_stats.R  ->  fig_data/microbiome_stats.csv
suppressMessages({library(lme4); library(lmerTest)})
rk <- read.csv("fig_data/genotype_rank.csv"); out <- list(); set.seed(1)
for (m in c("16S", "ITS", "nosZ", "acdS")) for (cond in c("control", "flooded")) {
  a <- merge(read.csv(sprintf("fig_data/alpha_%s.csv", m)), rk); a <- a[if (cond == "control") a$Treatment == "control" else a$Treatment %in% c("flooding", "floodingherbivory"), ]
  f <- lmer(log(richness) ~ rank + (1 | Genotype), data = a); co <- coef(summary(f, ddf = "Kenward-Roger"))["rank", ]
  g <- tapply(a$richness, a$Genotype, mean)[rk$Genotype]; r <- cor(rk$rank, g, method = "spearman")
  pp <- mean(abs(replicate(9999, cor(sample(rk$rank), g, method = "spearman"))) >= abs(r) - 1e-12)
  bs <- replicate(4999, { i <- sample(10, replace = TRUE); if (length(unique(rk$rank[i])) < 3) NA else cor(rk$rank[i], g[i], method = "spearman") })
  out[[paste(m, cond)]] <- data.frame(marker = m, condition = cond, n_samples = nrow(a), pct_per_class = 100 * (exp(co[1]) - 1), lo = 100 * (exp(co[1] - 1.96 * co[2]) - 1), hi = 100 * (exp(co[1] + 1.96 * co[2]) - 1), P_mixed = co[5],
                                      rho = r, P_perm = pp, rho_lo = quantile(bs, 0.025, na.rm = TRUE), rho_hi = quantile(bs, 0.975, na.rm = TRUE)) }
O <- do.call(rbind, out); O$P_mixed_BH <- p.adjust(O$P_mixed, "BH"); write.csv(O, "fig_data/microbiome_stats.csv", row.names = FALSE); print(O, digits = 3, row.names = FALSE)
