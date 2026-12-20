#!/usr/bin/env Rscript
# Figure 2 | Domestication shapes the rhizosphere microbiome, its redox-related guilds and its resistance to flooding.
# Usage: LC_ALL=C.UTF-8 Rscript fig2_final.R   ->  out/Fig2_microbiome_final_R.*   (run 01_functional_gene_alpha.R first)
source("prelim_common.R")
# a: variance partition for the four markers (all samples; sequential PERMANOVA); b: bacterial shift on flooding
MARK <- c("16S", "ITS", "nosZ", "acdS"); FLOODC <- FLOOD
PM <- do.call(rbind, lapply(MARK, function(m) { L <- load_marker(m); pm <- permanova(L$D, L$meta, 999); data.frame(marker = m, term = names(pm$r2), R2 = pm$r2, P = pm$p[names(pm$r2)]) }))
write.csv(PM, "out/Fig2_permanova_table_R.csv", row.names = FALSE)
TERMS <- c(Flooding = FLOOD, Herbivory = unname(TRT["Herbivory"]), `Flooding × herbivory` = DUAL, `Domestication class` = "#3F8F78", `Class × flooding` = "#86B88F")
pa <- hatch_bars(PM[PM$term != "Residual", ], TERMS, MARK) +
  scale_y_continuous(breaks = 4:1, labels = c("Bacteria and\narchaea (16S)", "Fungi (ITS)", expression(italic(nosZ)), expression(italic(acdS))), limits = c(0.55, 4.45), expand = c(0, 0)) +
  labs(x = "Variation in community composition explained (%)", y = NULL) + coord_cartesian(xlim = c(0, 46)) + th + theme(legend.position = c(1, 0), legend.justification = c(1, 0), legend.key.size = unit(2.6, "mm"))
D16 <- displacement("16S")
pb <- by_class(D16, NULL, "Bray–Curtis dissimilarity,\ncontrol vs flooded (16S)", right = FALSE)
# c-e: variant richness under control: all bacteria, and the redox-related genes nosZ and acdS
rich <- function(m, ylab, right) { a <- al(m, "control"); by_class(a$mean, a$se, ylab, right = right, ymax = max(a$mean + a$se) * 1.28) }
pc <- rich("16S", "16S richness (ASVs)", FALSE) + labs(x = NULL); pd2 <- rich("nosZ", expression(italic(nosZ)*" richness (variants)"), TRUE) + labs(x = "Domestication class"); pe <- rich("acdS", expression(italic(acdS)*" richness (variants)"), TRUE) + labs(x = NULL)
fr <- if (exists("free", where = asNamespace("patchwork"), inherits = FALSE)) patchwork::free else identity   # keep panel a's labels from widening panel c
fig <- ((fr(pa) | pb) + plot_layout(widths = c(1.6, 1))) / (pc | pd2 | pe) / class_key() + plot_layout(heights = c(1, 1, 0.16)) + plot_annotation(tag_levels = list(c("a", "b", "c", "d", "e", "")))
save_fig(fig, "Fig2_microbiome_final", W_MM, 112); cat("Fig 2 final (R) written\n")
