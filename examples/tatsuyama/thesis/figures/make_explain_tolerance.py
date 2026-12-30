"""解説資料 explain_tolerance.md の図 A、図 B と、本文に使う数値。既存の crm_edfid_all.tsv と修論の式(2.11)だけを使う(新しい数値計算はしない)。"""
from pathlib import Path
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
H = Path(__file__).resolve().parent
plt.rcParams.update({"font.family": ["Hiragino Sans"], "font.size": 10, "axes.unicode_minus": False, "axes.spines.top": False, "axes.spines.right": False})
BLUE, ORANGE, GREEN, GRID = "#2a78d6", "#eb6834", "#1baf7a", "#e4e3df"
NM = 100
def gain(x, y): vs = 9*(1-x*x)/NM; return (8*x*x+vs)/(8*(x-y)**2+vs)
d = pd.read_csv(H.parents[1] / "crm_edfid_all.tsv", sep="\t")
d = d[(d.exact == "yes") & (d.dim == "1D") & d.observable.isin(["ZZ onsite", "ZZ up-up nb"])].copy()
d["ax"] = d.true.abs(); d["t"] = 2*d.D_supp/d.ax; d["uhf"] = d.prior == "UHF"; d["on"] = d.observable == "ZZ onsite"

# 図 A: G と y/x(x を 3 通り)。|y|<=1 の範囲だけを線で描く
fig, ax = plt.subplots(figsize=(6.6, 3.6), constrained_layout=True)
ax.axvspan(0, 2, color="#eef4fc", zorder=0); ax.axhline(1, color="#555", lw=1)
for x, c, ls, lab in ((-.93, BLUE, "-", "|x|=0.93"), (-.60, ORANGE, "--", "|x|=0.60"), (-.40, GREEN, "-.", "|x|=0.40")):
    r = np.linspace(-1, 1/abs(x), 1500); ax.plot(r, gain(x, r*x), color=c, ls=ls, lw=2, label=lab)
    ax.plot(1/abs(x), gain(x, np.sign(x)), "o", color=c, ms=7, mec="white")
ax.set_yscale("log"); ax.set_xlim(-1, 2.6); ax.set_ylim(.2, 900); ax.set_xlabel("参照状態の値 ÷ 真の値  $y/x$"); ax.set_ylabel("分散低減率 $G$($n_m=100$)")
ax.text(.04, .23, "この範囲なら得をする($0<y/x<2$)", fontsize=9, color="#444"); ax.grid(axis="y", color=GRID, lw=.6); ax.set_axisbelow(True)
ax.legend(frameon=False, loc="upper left"); fig.savefig(H / "explain_tol_ratio.png", dpi=220)

# 図 B: G と 2D_A/|x|
fig, ax = plt.subplots(figsize=(6.6, 3.8), constrained_layout=True)
ax.axvspan(1e-3, 1, color="#eef4fc", zorder=0); ax.axvline(1, color="#555", lw=1, ls="--"); ax.axhline(1, color="#555", lw=1)
for m, c, k, lab in ((~d.uhf, BLUE, "o", "切断 MPS"), (d.uhf & d.on, ORANGE, "s", "UHF・オンサイト"), (d.uhf & ~d.on, GREEN, "^", "UHF・隣接")):
    q = d[m & (d.t > 1e-3)]; ax.scatter(q.t, q.G, s=22, color=c, marker=k, alpha=.65, edgecolors="none", label=lab, zorder=3)
ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlim(1e-3, 6); ax.set_ylim(.08, 1200)
ax.set_xlabel("$2D_A/|x|$(1 より左が条件 A を満たす範囲)"); ax.set_ylabel("分散低減率 $G$($n_m=100$)")
ax.text(1.3e-3, .3, "条件 A を満たすのに損をする点は、ここに入るはず\n(1 つもない)", fontsize=9, color="#444")
ax.grid(color=GRID, lw=.6); ax.set_axisbelow(True); ax.legend(frameon=False, loc="lower center", bbox_to_anchor=(.5, 1), ncol=3)
fig.savefig(H / "explain_tol_data.png", dpi=220)

if __name__ == "__main__":
    print("図 B の点", int((d.t > 1e-3).sum()), "全", len(d))
    d["cF"] = d.global_fid > 1-d.true**2/4; d["cFA"] = d.F_supp > 1-d.true**2/4; d["cA"] = 2*d.D_supp < d.ax-1e-6
    d["cB"] = (d.ax > .5) & (d.true*d.prior_val > 0); d["win"] = d.G > 1+1e-9
    print(d.groupby(["on", "uhf"])[["cF", "cFA", "cA", "cB", "win"]].sum().assign(n=d.groupby(["on", "uhf"]).size()))
    for c in ("cF", "cFA", "cA", "cB"): print(c, int(d[c].sum()), "うち損", int((d[c] & ~d.win).sum()), int((d[c] & (d.G < .99)).sum()))
    print("UHF オンサイト B(U ごと)", d[d.uhf & d.on].groupby("U").cB.sum().to_dict(), "隣接", d[d.uhf & ~d.on].groupby("U").cB.sum().to_dict())
    print("負けた点の |x| 最大", d[d.G < .99].groupby(["on", "uhf"]).ax.max().to_dict(), "符号違いの損", int(((d.true*d.prior_val < 0) & (d.G < .99)).sum()))
    print("|x| の範囲", d[d.uhf].groupby(["on", "U"]).ax.agg(["min", "median", "max"]).round(3))
    for x, n in ((-.60, "U4"), (-.929, "U12")):
        gm = gain(x, x); print(n, "Gmax", round(gm, 1), "y=-1:", round(gain(x, -1), 1), "総ショット比 n_m=100 y=-1:", round((8*x*x+9*(1-x*x))/(NM*8*(x+1)**2+9*(1-x*x)), 2), "|x|/10", abs(x)/10, "|Δ|", 1+x)
        for g in (1, 2, 10, 25, 100):
            if g < gm: e = np.sqrt((gm/g-1)/(gm-1)); print("  G>=", g, "eps", round(e, 3), "D_A", round(e*abs(x)/2, 3), "|d-d'|", round(e*abs(x)/4, 3))
