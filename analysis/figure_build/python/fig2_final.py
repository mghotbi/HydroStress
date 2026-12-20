#!/usr/bin/env python3
"""Figure 2 | Domestication shapes the rhizosphere microbiome, its redox-related guilds and its resistance to flooding.
Usage: python fig2_final.py   ->  out/Fig2_microbiome_final.*   (run 01_functional_gene_alpha.R first)"""
from prelim_common import *
from scipy.spatial.distance import pdist, squareform
NPERM = 999
import os
fig = plt.figure(figsize=(W_MM * S.MM, 112 * S.MM)); gs = fig.add_gridspec(2, 1, hspace=0.52, left=0.08, right=0.985, top=0.95, bottom=0.2)
r1 = gs[0].subgridspec(1, 2, width_ratios=[1.45, 1], wspace=0.36); r2 = gs[1].subgridspec(1, 3, wspace=0.42)

# a: variance partition for the four markers (all samples; sequential PERMANOVA)
from permanova import permanova
MARK = ["16S", "ITS", "nosZ", "acdS"]; cache = "out/Fig2_permanova_table.csv"
if not os.path.exists(cache):
    rows = []
    for m in MARK:
        D, meta = load_marker(m); r2, p = permanova(D.to_numpy(), meta, nperm=NPERM, seed=11); rows += [dict(marker=m, term=t, R2=r2[t], P=p.get(t, np.nan)) for t in r2]
    pd.DataFrame(rows).to_csv(cache, index=False)
PM = pd.read_csv(cache); ax = fig.add_subplot(r1[0, 0]); pos = ax.get_position(); ax.set_position([pos.x0 + 0.04, pos.y0, pos.width - 0.04, pos.height])
TERMS = [("Flooding", FLOOD), ("Herbivory", S.TRT["Herbivory"]), ("Flooding × herbivory", DUAL), ("Domestication class", "#3F8F78"), ("Class × flooding", "#86B88F")]
for r, m in enumerate(MARK):
    left = 0
    for t, colr in TERMS:
        q = PM[(PM.marker == m) & (PM.term == t)].iloc[0]; sig = q.P < 0.05
        ax.barh(r, 100 * q.R2, left=left, color=colr if sig else "white", edgecolor=colr, lw=0.7, height=0.6, hatch=None if sig else "/////"); left += 100 * q.R2
ax.set_yticks(range(4)); ax.set_yticklabels(["Bacteria and\narchaea (16S)", "Fungi (ITS)", "$\\it{nosZ}$", "$\\it{acdS}$"]); ax.invert_yaxis(); ax.set_xlim(0, 46); ax.set_xlabel("Variation in community composition explained (%)", labelpad=2)
hand = [plt.Rectangle((0, 0), 1, 1, fc=c_, ec=c_) for _, c_ in TERMS] + [plt.Rectangle((0, 0), 1, 1, fc="white", ec=S.INK, lw=0.6, hatch="/////")]
ax.legend(hand, [t for t, _ in TERMS] + ["hatched: P ≥ 0.05"], loc="lower right", fontsize=FS, handlelength=1.1, handletextpad=0.4, labelspacing=0.25, borderpad=0); fig.text(0.012, 0.963, "a", fontsize=9, fontweight="bold")

# b: dissimilarity between the control and flooded bacterial communities of each genotype
DISP = {m: displacement(m) for m in ("16S", "ITS")}
ax = fig.add_subplot(r1[0, 1]); by_class(ax, DISP["16S"], None, "Bray–Curtis dissimilarity,\ncontrol vs flooded (16S)", where="left")
ax.set_xlabel("Domestication class (wild → modern)", labelpad=2); lab(ax, "b", -44)

# c-e: variant richness under control: all bacteria, and the redox-related genes nosZ and acdS
rows = []
for k, (m, ylab_, letter, where) in enumerate((("16S", "16S richness (ASVs)", "c", "left"), ("nosZ", "$\\it{nosZ}$ richness (variants)", "d", "right"), ("acdS", "$\\it{acdS}$ richness (variants)", "e", "right"))):
    y, e = alpha(m, "control"); ax = fig.add_subplot(r2[0, k]); by_class(ax, y, e, ylab_, where=where, ymax=np.nanmax(y + e) * 1.28); lab(ax, letter, -32)
    if k == 1: ax.set_xlabel("Domestication class (wild → modern)", labelpad=2)
    else: ax.set_xlabel("")
    for cond, trt in (("control", ["control"]), ("flooded", ["flooding", "floodingherbivory"])):
        a_ = pd.read_csv(f"fig_data/alpha_{m}.csv"); v = a_[a_.Treatment.isin(trt)].groupby("Genotype").richness.mean().reindex(G).to_numpy(); r_, p_ = spear(v); rows.append((m, cond, r_, p_))
pd.DataFrame(rows, columns=["marker", "condition", "rho", "P"]).to_csv("out/Fig2_final_richness_table.csv", index=False)

# flooding responses against domestication rank: table for the text (not drawn)
def shift(col): c, _ = ms(soil, col, "Control"); f, _ = ms(soil, col, "Flooding"); return np.abs(np.log(f / c))
def lost(df, col): return 1 - ms(df, col, "Flooding")[0] / ms(df, col, "Control")[0]
def rich_lost(m): return 1 - alpha(m, "flooding")[0] / alpha(m, "control")[0]
M = [("Soil", "Fe change", shift("Iron.Fe.")), ("Soil", "Mn change", shift("Manganese.Mn..")), ("Soil", "NH4-N change", shift("Ammonium.Nitrogen")), ("Soil", "NO3-N change", shift("Nitrate.Nitrogen.NO3N.")),
     ("Plant", "SPAD loss", lost(plant, "SPAD")), ("Plant", "Biomass loss", lost(plant, "Dry.Biomass")), ("Microbiome", "Bacterial community change", DISP["16S"]), ("Microbiome", "Bacterial richness loss", rich_lost("16S")),
     ("Microbiome", "Fungal community change", DISP["ITS"]), ("Microbiome", "Fungal richness loss", rich_lost("ITS")), ("Microbiome", "nosZ richness loss", rich_lost("nosZ")), ("Microbiome", "acdS richness loss", rich_lost("acdS"))]
pd.DataFrame([(c, n, *spear(v)) for c, n, v in M], columns=["compartment", "response", "rho", "P"]).to_csv("out/Fig2_final_resistance_table.csv", index=False)
class_key(fig, 0.008); save(fig, "Fig2_microbiome_final"); print(pd.read_csv("out/Fig2_final_richness_table.csv").round(3).to_string(index=False))
