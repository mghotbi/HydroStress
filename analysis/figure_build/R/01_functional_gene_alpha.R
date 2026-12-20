# Rarefied richness and Shannon diversity per sample for all four markers -> fig_data/alpha_{16S,ITS,nosZ,acdS}.csv
# Usage: Rscript 01_functional_gene_alpha.R <dir with the phyloseq .rds files>   (needs phyloseq and vegan)
suppressMessages({library(phyloseq); library(vegan)}); set.seed(1)
args <- commandArgs(trailingOnly = TRUE); IN <- if (length(args)) args[1] else "/home/claude/data_h"
MARK <- c(`16S` = "ps_16s_clean\\.rds$", ITS = "ps_its\\.rds$", nosZ = "ps_nosz\\.rds$", acdS = "ps_acdS\\.rds$"); MIN_DEPTH <- c(`16S` = 10000, ITS = 5000, nosZ = 2000, acdS = 2000)
for (m in names(MARK)) {
  ps <- readRDS(list.files(IN, pattern = MARK[[m]], full.names = TRUE)[1])
  otu <- as(slot(ps, "otu_table"), "matrix"); if (!isTRUE(slot(slot(ps, "otu_table"), "taxa_are_rows"))) otu <- t(otu)
  sd <- as.data.frame(as(slot(ps, "sam_data"), "data.frame")); tr <- tolower(gsub("[^A-Za-z]", "", as.character(sd$Treatment))); tr[tr == "dualstress"] <- "floodingherbivory"
  keep <- as.character(sd$Genotype) %in% paste0("G", 1:10) & tr %in% c("control", "flooding", "herbivory", "floodingherbivory") & colSums(otu) >= MIN_DEPTH[[m]]
  otu <- otu[, keep]; sd <- sd[keep, ]; tr <- tr[keep]
  r <- rrarefy(t(otu), min(colSums(otu)))
  write.csv(data.frame(sample = colnames(otu), Genotype = as.character(sd$Genotype), Flooding = ifelse(tr %in% c("flooding", "floodingherbivory"), "Flooded", "Drained"),
                       Treatment = tr, richness = rowSums(r > 0), shannon = diversity(r), reads = colSums(otu)), sprintf("fig_data/alpha_%s.csv", m), row.names = FALSE)
  cat(m, "samples", ncol(otu), "rarefied to", min(colSums(otu)), "\n")
}
