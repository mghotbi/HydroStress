"""Shared data loading and panel helpers for the soil, plant, microbiome and resistance figures."""
import os, numpy as np, pandas as pd, matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from scipy import stats
import figstyle as S
from permanova import gower, pcoa, dummies, r2_terms
S.apply()
FS = 7.0; W_MM = 166                                   # one font size for all figure text; figures are drawn at their printed width
import matplotlib as mpl
mpl.rcParams.update({k: FS for k in ('font.size', 'axes.labelsize', 'axes.titlesize', 'xtick.labelsize', 'ytick.labelsize', 'legend.fontsize')})
G = S.ORDER; rank = np.array([S.RANK[S.CLASS_OF[g]] for g in G]); gcol = [S.CLASS_COL[S.CLASS_OF[g]] for g in G]
ABBR = ["WP", "WR", "ML", "AL", "IL", "IM", "CH"]; MIN_READS = 1000
xpos = np.arange(len(G)) + np.cumsum(np.r_[0, np.diff(rank) > 0]) * 0.35
CTRL, FLOOD, DUAL, LINE = S.TRT["Control"], S.TRT["Flooding"], S.TRT["Dual stress"], "#B8C2CA"
NETS = [("Wild", "#1F5A4E"), ("Landrace", "#B39B3E"), ("Inbred", "#C96A35"), ("Hybrid", "#7A2A3A")]
JIT = np.array([-0.12, 0.12, -0.12, 0.12, 0, -0.12, 0.12, 0, 0, 0])

soil = pd.read_csv("fig_data/soil_data.csv", index_col=0); soil = soil[soil["Class."] != "Bulk"]
plant = pd.read_csv("fig_data/plant_data.csv", index_col=0); plant = plant[plant["Class"].str.strip() != "Bulk"].copy()
plant["Treatment"] = plant["Treatment"].replace({"FloodingHerbivory": "Dual stress"})

def ms(df, col, trt):
    g = df[df.Treatment == trt].groupby("Genotype")[col]; return g.mean().reindex(G).to_numpy(), g.sem().reindex(G).to_numpy()
def spear(y):
    y = np.asarray(y, float); ok = ~np.isnan(y); return stats.spearmanr(rank[ok], y[ok])
def rho(y): r, p = spear(y); return f"ρ = {r:+.2f}, {S.fmt_p(p)}"
def lab(ax, s, off=-26): ax.annotate(s, (0, 1), xytext=(off, 5), xycoords="axes fraction", textcoords="offset points", fontsize=9, fontweight="bold", va="bottom", ha="left")
def class_strip(ax):
    for x, c in zip(xpos, gcol):
        ax.add_patch(plt.Rectangle((x - 0.5, -0.075), 1.0, 0.045, transform=ax.get_xaxis_transform(), color=c, clip_on=False, lw=0))
    ax.set_xticks(xpos); ax.set_xticklabels([g[1:] for g in G]); ax.tick_params(axis="x", length=0, pad=6); ax.set_xlabel("Genotype (wild → modern)", labelpad=2)
def class_key(fig, y=0.005):
    hand = [plt.Rectangle((0, 0), 1, 1, fc=S.CLASS_COL[c], ec="none") for c in S.CLASSES]
    fig.legend(hand, [f"{c} ({a})" for c, a in zip(S.CLASSES, ABBR)], loc="lower center", ncol=4, fontsize=FS, handlelength=1, handletextpad=0.4, columnspacing=1.1, borderpad=0, bbox_to_anchor=(0.53, y))

def pools(ax, pair, ylabel, water_key=True):
    """Two soil pools in one panel: control (open) and flooding (filled) for each genotype."""
    hand, top, st = [], 0, []
    for (col, nm, mk), off in zip(pair, (-0.16, 0.16)):
        c, ce = ms(soil, col, "Control"); f, fe = ms(soil, col, "Flooding"); x = xpos + off; top = max(top, np.nanmax(np.r_[c + ce, f + fe]))
        for xi, a, b in zip(x, c, f): ax.plot([xi, xi], [a, b], color="#C9D3DB", lw=0.9, zorder=1)
        ax.errorbar(x, c, ce, fmt="none", ecolor=CTRL, elinewidth=0.5, zorder=2); ax.errorbar(x, f, fe, fmt="none", ecolor=FLOOD, elinewidth=0.5, zorder=2)
        ax.scatter(x, c, s=11, marker=mk, facecolor="white", edgecolor=CTRL, lw=0.8, zorder=3); ax.scatter(x, f, s=11, marker=mk, color=FLOOD, zorder=3)
        hand.append(Line2D([], [], marker=mk, ls="", mfc="white", mec=S.INK, mew=0.8, ms=3.6, label=nm)); st.append(f"{nm}: {rho(np.abs(np.log(f / c)))}")
    hand += [Line2D([], [], marker="s", ls="", mfc="white", mec=CTRL, mew=0.8, ms=3.6, label="Control"), Line2D([], [], marker="s", ls="", color=FLOOD, ms=3.6, label="Flooding")]
    ax.set_ylim(0, top * 1.22); ax.margins(x=0.04); class_strip(ax); ax.set_ylabel(ylabel, labelpad=2)
    ax.legend(handles=hand, loc="upper left", ncol=4, borderpad=0, handletextpad=0, columnspacing=0.8, fontsize=FS, bbox_to_anchor=(-0.02, 1.04))

def by_class(ax, y, ye, ylabel, fit=True, where="right", text=None, ymax=None):
    """Genotype means against domestication class, with Spearman rho."""
    if fit: ax.plot([-0.3, 6.3], np.polyval(np.polyfit(rank[~np.isnan(y)], y[~np.isnan(y)], 1), [-0.3, 6.3]), color=LINE, lw=1, zorder=1)
    if ye is not None: ax.errorbar(rank + JIT, y, ye, fmt="none", ecolor=S.MUTED, elinewidth=0.6, zorder=2)
    ax.scatter(rank + JIT, y, s=20, c=gcol, edgecolor="white", lw=0.5, zorder=3)
    ax.set_xticks(range(7)); ax.set_xticklabels(ABBR, fontsize=FS); ax.set_xlim(-0.5, 6.5); ax.set_xlabel("Domestication class", labelpad=2); ax.set_ylabel(ylabel, labelpad=2)
    ax.set_ylim(0, ymax if ymax else np.nanmax(y + (ye if ye is not None else 0)) * 1.3)
    ax.text(0.97 if where == "right" else 0.04, 0.97, rho(y) if text is None else text, transform=ax.transAxes, ha=where, va="top", fontsize=FS, linespacing=1.2)

def regimes(ax, sp, ylabel, ymax, legend=True, stat=None):
    """Control, flooding and dual stress for each genotype (mean ± s.e.m.)."""
    for xi, a, b, d_ in zip(xpos, sp[0][0], sp[1][0], sp[2][0]):
        ax.plot([xi - 0.2, xi], [a, b], color="#C9D3DB", lw=0.9, zorder=1)
        if not np.isnan(d_): ax.plot([xi, xi + 0.2], [b, d_], color="#C9D3DB", lw=0.9, zorder=1)
    for (y, e), colr, off, nm in zip(sp, (CTRL, FLOOD, DUAL), (-0.2, 0, 0.2), ("Control", "Flooding", "Dual stress")):
        ax.errorbar(xpos + off, y, e, fmt="none", ecolor=colr, elinewidth=0.6, zorder=2)
        ax.scatter(xpos + off, y, s=13, facecolor="white" if nm == "Control" else colr, edgecolor=colr, lw=0.9, zorder=3, label=nm)
    ax.set_ylim(0, ymax); ax.margins(x=0.03); class_strip(ax); ax.set_ylabel(ylabel, labelpad=2)
    if legend: ax.legend(loc="upper left", ncol=3, borderpad=0, handletextpad=-0.3, columnspacing=0.4, fontsize=FS, bbox_to_anchor=(-0.02, 1.04))
    if stat is True: stat = f"Correlation with domestication\ncontrol: {rho(sp[0][0])}\nfraction retained on flooding: {rho(sp[1][0] / sp[0][0])}"
    if stat: ax.text(0.99, 0.875 if legend else 0.98, stat, transform=ax.transAxes, ha="right", va="top", fontsize=FS, linespacing=1.25)

def load_marker(m, level="genus"):
    D = pd.read_csv(f"fig_data/bray_{'genus_' if level == 'genus' else ''}{m}.csv", index_col=0); meta = pd.read_csv(f"fig_data/meta_{m}.csv")
    k = (meta.reads >= MIN_READS).to_numpy(); return D.iloc[k, k], meta[k].reset_index(drop=True)
def displacement(m):
    """Bray-Curtis distance between the non-flooded and flooded centroids of each genotype (genus level)."""
    D, meta = load_marker(m); D2 = D.to_numpy() ** 2; out = []
    for g in G:
        a = np.where((meta.Genotype == g) & (meta.Flooding == "Drained"))[0]; b = np.where((meta.Genotype == g) & (meta.Flooding == "Flooded"))[0]
        out.append(np.sqrt(max(D2[np.ix_(a, b)].mean() - 0.5 * D2[np.ix_(a, a)].sum() / len(a) ** 2 - 0.5 * D2[np.ix_(b, b)].sum() / len(b) ** 2, 0)))
    return np.array(out)
def class_test(D, meta, nperm=999, seed=5):
    """R2 of domestication class, tested by permuting class labels among genotypes."""
    rng = np.random.default_rng(seed); Gm = gower(D); obs = r2_terms(Gm, [("c", dummies(meta.Class))])["c"]
    ug = meta.Genotype.unique(); cls = meta.drop_duplicates("Genotype").set_index("Genotype").Class; cnt = 0
    for _ in range(nperm):
        mp = dict(zip(ug, cls.loc[rng.permutation(ug)].values)); cnt += r2_terms(Gm, [("c", dummies(meta.Genotype.map(mp)))])["c"] >= obs
    return obs, (1 + cnt) / (nperm + 1)
def alpha(m, trt, col="richness"):
    a = pd.read_csv(f"fig_data/alpha_{m}.csv"); a = a[a.Treatment == trt].groupby("Genotype")[col]; return a.mean().reindex(G).to_numpy(), a.sem().reindex(G).to_numpy()
def save(fig, stem):
    for ext in ("pdf", "png", "svg"): fig.savefig(f"out/{stem}.{ext}")
    print(stem, "written")
