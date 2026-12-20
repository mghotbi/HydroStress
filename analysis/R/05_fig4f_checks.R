#!/usr/bin/env Rscript
# Statistics behind Fig. 4f and the acdS sentence of section 1.2 of the proposal.
# Method follows 01_microbiome.R: control and flooding rhizosphere samples of the ten
# genotypes with at least 1,000 reads; genus level; centred log-ratio abundances.
# Usage (from the repository root): Rscript analysis/R/05_fig4f_checks.R
suppressMessages({library(phyloseq); library(lme4); library(lmerTest)})
GEN <- paste0("G", 1:10)
ps  <- readRDS("data/sequences/ps_acdS.rds")
otu <- as(slot(ps, "otu_table"), "matrix")
if (!isTRUE(slot(slot(ps, "otu_table"), "taxa_are_rows"))) otu <- t(otu)
tax <- as(slot(ps, "tax_table"), "matrix")
sd  <- as.data.frame(as(slot(ps, "sam_data"), "data.frame"))
tr  <- tolower(gsub("[^A-Za-z]", "", as.character(sd$Treatment))); geno <- as.character(sd$Genotype)
keep <- tr %in% c("control", "flooding") & geno %in% GEN & colSums(otu) >= 1000
o <- otu[, keep]; trt <- tr[keep]; gt <- geno[keep]; cls <- as.character(sd$Class)[keep]
gen <- tax[rownames(o), "Genus"]
a   <- rowsum(o, group = gen)
rel <- sweep(a, 2, colSums(a), "/") * 100
cl  <- log(a + 0.5); cl <- sweep(cl, 2, colMeans(cl), "-")

cat("== acdS genera averaging >= 1% of reads: control vs flooding ==\n")
sel <- rownames(cl)[rowMeans(rel) >= 1]
res <- do.call(rbind, lapply(sel, function(g) {
  d <- data.frame(y = cl[g, ], trt = factor(trt, c("control", "flooding")), gt = factor(gt))
  co <- summary(suppressMessages(lmer(y ~ trt + (1 | gt), data = d)))$coefficients
  data.frame(genus = g, clr_effect = co[2, 1], P = co[2, 5])
}))
res$q <- p.adjust(res$P, "BH")
print(res[order(res$q), ], row.names = FALSE, digits = 3)

cat("\n== class-weighted means drawn in Fig. 4f (%) ==\n")
ord <- c("Wild Progenitor", "Wild", "Mexican landrace", "American landrace",
         "Inbred landrace", "InbredModern", "Conventional hybrid")
for (g in c("Acidovorax", "Methylibium", "Variovorax", "Agromyces", "Saccharopolyspora")) {
  C <- mean(sapply(ord, function(k) mean(rel[g, trt == "control"  & cls == k])))
  F <- mean(sapply(ord, function(k) mean(rel[g, trt == "flooding" & cls == k])))
  cat(sprintf("%-18s control %6.2f  flooding %6.2f  ratio %.2f\n", g, C, F, C / F))
}

cat("\n== Saccharopolyspora along the gradient, control, CLR genotype means ==\n")
i  <- trt == "control"
gm <- tapply(cl["Saccharopolyspora", i], factor(gt[i], GEN), mean)
ct <- suppressWarnings(cor.test(seq_along(gm), gm, method = "spearman", exact = TRUE))
cat(sprintf("rho %+.3f  P %.4f  (n = %d genotypes)\n", unname(ct$estimate), ct$p.value, length(gm)))
