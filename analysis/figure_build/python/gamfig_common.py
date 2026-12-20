"""Shared drawing code for the soil (Fig. 1) and plant (Fig. 2) figures: one variable per panel; small dots, pots; symbols, genotype means ± s.e.m.;
curves, GAMs along the domestication ranking (gradient_gams.R) with 95% bands, solid where P < 0.05 and dashed otherwise; control as a filled reference area."""
from prelim_common import *
from scipy.interpolate import PchipInterpolator
GP = pd.read_csv("fig_data/gradient_gam_pred.csv"); GS = pd.read_csv("fig_data/gradient_gam_stats.csv").set_index(["variable", "Treatment"])
cx = [xpos[rank == k].mean() for k in range(7)]; tx = np.linspace(xpos[0] - 0.3, xpos[-1] + 0.3, 300); trk = PchipInterpolator(cx, range(7), extrapolate=True)(tx)   # drawing position -> class rank
soil = soil.assign(Treatment=soil.Treatment.replace({"DualStress": "Dual stress"}))
COL = {"Control": "#7F8891", "Flooding": "#2F6DB5", "Dual stress": "#B23A55"}; XG = dict(zip(G, xpos)); rng = np.random.default_rng(3)
def stat(var, trt): q = GS.loc[(var, trt)]; return f"R² = {q.R2:.2f}, {S.fmt_p(q.P)}"
def series(ax, df, col, var, trt, off, ms_=17):
    c_ = COL[trt]; g = GP[(GP.variable == var) & (GP.Treatment == trt)]; f, lo, hi = (np.interp(trk, g["rank"], g[k]) for k in ("fit", "lo", "hi")); sig = GS.loc[(var, trt)].P < 0.05
    if trt == "Control": ax.fill_between(tx, 0, f, color=c_, alpha=0.13, lw=0, zorder=0.5)                # control as the reference area, from zero to its fitted level
    ax.fill_between(tx, lo, hi, color=c_, alpha=0.14 if sig else 0.07, lw=0, zorder=1)
    ax.plot(tx, f, color=c_, lw=1.3 if sig else 0.9, ls="-" if sig else (0, (3.5, 2)), zorder=3, solid_capstyle="round")
    d = df[(df.Treatment == trt) & df[col].notna() & df.Genotype.isin(G)]; ax.scatter(d.Genotype.map(XG) + off + rng.uniform(-0.09, 0.09, len(d)), d[col], s=2.2, color=c_, alpha=0.32, lw=0, zorder=2)   # pots
    y, e = ms(df, col, trt); ax.errorbar(xpos + off, y, e, fmt="none", ecolor=c_, elinewidth=0.7, zorder=4)
    ax.scatter(xpos + off, y, s=ms_, facecolor="white" if trt == "Control" else c_, edgecolor=c_ if trt == "Control" else "white", lw=0.9 if trt == "Control" else 0.45, zorder=5)
def stat_rows(ax, var, trts, names=False, x0=0.035, dy=0.115, gap=0.055):
    for k, t in enumerate(trts):
        y = 0.955 - dy * k; ax.scatter([x0], [y], s=13, transform=ax.transAxes, facecolor="white" if t == "Control" else COL[t], edgecolor=COL[t], lw=0.9, clip_on=False, zorder=6)
        ax.text(x0 + (0.018 if names else gap), y, (f"{t}:  " if names else "") + stat(var, t), transform=ax.transAxes, ha="left", va="center", fontsize=FS)
def frame(ax, ylabel, ylim, ticks, letter, numbers):
    ax.set_ylim(*ylim); ax.set_yticks(ticks); ax.spines["left"].set_bounds(ticks[0], ticks[-1]); ax.set_ylabel(ylabel, labelpad=2); ax.set_xlim(xpos[0] - 0.75, xpos[-1] + 0.75); ax.spines["bottom"].set_visible(False)
    tr = ax.get_xaxis_transform(); h = 0.05 if numbers else 0.06
    for x, c_ in zip(xpos, gcol): ax.add_patch(plt.Rectangle((x - 0.5, -h), 1.0, h, transform=tr, color=c_, clip_on=False, lw=0))
    ax.set_xticks(xpos if numbers else []); ax.set_xticklabels([g[1:] for g in G] if numbers else []); ax.tick_params(axis="x", length=0, pad=7); lab(ax, letter, -27)

def treatment_key(fig, y=1.0):
    hand = [Line2D([], [], marker="o", ls="-", lw=1.2, color=COL[t], mfc="white" if t == "Control" else COL[t], mec=COL[t], mew=0.9, ms=3.8, label=t) for t in COL]
    fig.legend(handles=hand, loc="upper center", ncol=3, fontsize=FS, handlelength=2.2, handletextpad=0.5, columnspacing=2.2, borderpad=0, bbox_to_anchor=(0.53, y))
TRTS = ("Control", "Flooding", "Dual stress")
