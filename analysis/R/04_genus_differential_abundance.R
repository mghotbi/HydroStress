#!/usr/bin/env Rscript
# Genus-level differential abundance between drained control and waterlogged rhizospheres,
# per marker. Linear mixed models on centred log-ratio abundances with genotype as a random
# effect; genera present in at least 20% of samples. Feeds the selection shown in Fig. 4f.
# Usage (from the repository root): Rscript analysis/R/04_genus_differential_abundance.R
# Output: results/genus_da_flooding.csv
suppressMessages({library(lme4); library(lmerTest)})
gt <- read.csv("data/genotypes.csv", stringsAsFactors = FALSE)
files  <- file.path("data/sequences",
           c("16S"="ps_16s.rds","ITS"="ps_its.rds","nosZ"="ps_nosz.rds","acdS"="ps_acdS.rds"))
names(files) <- c("16S","ITS","nosZ","acdS")
rank7 <- c("Wild progenitor"=1,"Wild relative"=2,"Mexican landrace"=3,"American landrace"=4,
           "Inbred landrace"=5,"Modern inbred"=6,"Conventional hybrid"=7)
bad <- "Incertae_sedis|_gen_|^unidentified|^NA$|uncultured|metagenome"
allres <- list()
for (mk in names(files)) {
  p <- readRDS(files[mk]); ot <- p@otu_table@.Data; if (!p@otu_table@taxa_are_rows) ot <- t(ot)
  tt <- p@tax_table@.Data; g <- tt[rownames(ot),"Genus"]
  sd0 <- as.data.frame(p@sam_data)
  tr <- as.character(sd0$Treatment)
  cl <- gt$class[match(as.character(sd0$Genotype), gt$genotype)]
  ok <- !is.na(cl) & tr %in% c("Control","Flooding")        # <- ONLY these two
  sd0 <- sd0[ok,,drop=FALSE]; ot <- ot[,ok,drop=FALSE]; cl <- cl[ok]; tr <- tr[ok]
  g <- g[rownames(ot)]; keep <- !is.na(g) & g!="" & !grepl(bad,g)
  G <- rowsum(ot[keep,,drop=FALSE], group=g[keep])
  prev <- rowMeans(G>0); G <- G[prev>=0.20,,drop=FALSE]
  clr <- log(G+0.5); clr <- sweep(clr,2,colMeans(clr),"-")
  dat <- data.frame(rank=rank7[cl], trt=factor(tr,levels=c("Control","Flooding")),
                    gtp=factor(as.character(sd0$Genotype)))
  est <- pv <- rep(NA_real_, nrow(clr))
  for (i in seq_len(nrow(clr))) {
    dd <- dat; dd$y <- clr[i,]
    m <- try(suppressMessages(lmer(y ~ rank + trt + (1|gtp), data=dd)), silent=TRUE)
    if (!inherits(m,"try-error")) { s <- summary(m)$coefficients
      if ("trtFlooding" %in% rownames(s)) { est[i]<-s["trtFlooding","Estimate"]; pv[i]<-s["trtFlooding","Pr(>|t|)"] } }
  }
  q <- p.adjust(pv,"BH")
  allres[[mk]] <- data.frame(marker=mk, genus=rownames(clr), slope=est, P=pv, q=q)
  cat(sprintf("%-5s n=%d (C %d / F %d)  %d genera  q<0.05: %d  (down %d, up %d)\n",
      mk, ncol(clr), sum(tr=="Control"), sum(tr=="Flooding"), nrow(clr),
      sum(q<0.05,na.rm=TRUE), sum(q<0.05 & est<0,na.rm=TRUE), sum(q<0.05 & est>0,na.rm=TRUE)))
}
r <- do.call(rbind,allres); write.csv(r, "results/genus_da_flooding.csv", row.names = FALSE)
cat("\nacdS significant:\n")
s <- r[r$marker=="acdS" & !is.na(r$q) & r$q<0.05,]; s <- s[order(s$slope),]
for(k in seq_len(nrow(s))) cat(sprintf("  %-22s %+0.2f  q=%.4f\n", s$genus[k], s$slope[k], s$q[k]))
cat("\nITS significant:\n")
s <- r[r$marker=="ITS" & !is.na(r$q) & r$q<0.05,]; s <- s[order(s$slope),]
for(k in seq_len(nrow(s))) cat(sprintf("  %-22s %+0.2f  q=%.4f\n", s$genus[k], s$slope[k], s$q[k]))
