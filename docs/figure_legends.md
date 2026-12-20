# Figure legends (round 7; original figure layout restored 2 Dec)

**Fig. 1 | Rhizosphere redox chemistry along the domestication panel under control, flooding and dual stress.** a–d, Extractable Fe (a), Mn (b), NH₄–N (c) and NO₃–N (d) in rhizosphere soil under control, flooding, and combined flooding + herbivory (dual stress). Small dots, pots; symbols, genotype means ± s.e.m. (n = 4–6 pots). Lines and bands, GAMs of pot values along the domestication ranking (thin-plate regression spline, k = 3, genotype as random effect, REML; edf 1.0–1.9) with 95% confidence intervals; solid lines, significant trend (P < 0.05); dashed, not significant. The control is drawn as a filled reference area from zero to its fitted level. P, approximate significance of the smooth; R², share of the variance among genotype means explained by the smooth.

**Fig. 2 | Leaf chlorophyll along the domestication panel under control, flooding and dual stress.** Leaf chlorophyll index (SPAD) of genotypes 1–10, ordered from wild to modern; dual stress was not measured in genotype 4. Symbols, lines, bands and statistics as in Fig. 1.

**Fig. 3 | Domestication shapes the rhizosphere microbiome, its redox-related guilds and its resistance to flooding.** a, Variation in community composition explained by each factor for bacteria and archaea (16S rRNA gene), fungi (ITS), nosZ and acdS (hatched, P ≥ 0.05). b, Bray–Curtis dissimilarity between control and flooded 16S communities of each genotype. c–e, Variant richness under control of the 16S community (c), nosZ (d) and acdS (e).

**Fig. 4 | Experimental design.** Created in BioRender. Ghotbi, M. (2026) https://BioRender.com/zo90yjw.

## Statistics scripts
- soil_dual_stats.R: flooding and dual-stress effects on soil variables (mixed models).
- gradient_gams.R: GAM per variable and treatment for every curve of Fig. 1 (P and R² in the keys).
- spad_deep_stats.R: control trend, bounds on the change of the stress response, leave-one-genotype-out.
- fig1_stats.R: soil flooding effects and flooding × ranking (mixed models, pot values).
- plant_stats.R: SPAD and biomass, four treatments × ranking (lmer, Kenward–Roger, Dunnett), retained fractions with permutation P.
- microbiome_stats.R: richness vs ranking (lmer on samples, BH-adjusted), Spearman with permutation P and bootstrap interval.
