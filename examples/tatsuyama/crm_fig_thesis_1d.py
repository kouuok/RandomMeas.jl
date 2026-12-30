"""
図 3.3・図 3.4 の 1 次元版。既存の計算結果のファイルだけから描く(新しい数値計算はしない)。
  1 次元の 56 系(14 通りの鎖 × U=2,4,8,12)だけを使う。元の図は crm_fig_thesis_v3.py が描く。
  図 3.3 には、忠実度から得られる上界 2*sqrt(1-F)、2*sqrt(1-F_A) の線も加えた。
  データ: crm_edfid_all.tsv(dim=1D、exact=yes)、crm_varsym_compare_1d.out(crm_varsym_compare_1d.py の出力)
"""
import csv, re
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams.update({
    "font.family": ["Hiragino Sans", "sans-serif"],
    "font.size": 9, "axes.linewidth": 0.6, "axes.edgecolor": "#52514e",
    "axes.labelcolor": "#0b0b0b", "xtick.color": "#52514e", "ytick.color": "#52514e",
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.grid": True, "grid.color": "#e4e3df", "grid.linewidth": 0.5,
    "legend.frameon": False, "figure.facecolor": "white", "axes.facecolor": "white",
})
C = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#8a5cd1"]
MK = ["o", "s", "^", "D", "v"]; LS = ["-", "--", "-.", ":", (0, (5, 1))]
INK2 = "#52514e"
NM = 100
def gmax(x, nA=2, nm=NM):
    return 1 + nm*(3.0**nA - 1)*x**2/(3.0**nA*(1 - x**2))

# ================= fig_indicators =================
d = pd.read_csv("crm_edfid_all.tsv", sep="\t"); d = d[(d.exact == "yes") & (d.dim == "1D")]
d = d[d.observable.isin(["ZZ onsite", "ZZ up-up nb"])].copy()
d["absD"] = d.Delta.abs().clip(lower=1e-9)
groups = [("オンサイト $Z_\\uparrow Z_\\downarrow$(切断 MPS)", (d.observable == "ZZ onsite") & (d.prior != "UHF"), 0, "o"),
          ("オンサイト $Z_\\uparrow Z_\\downarrow$(UHF)", (d.observable == "ZZ onsite") & (d.prior == "UHF"), 1, "s"),
          ("隣接 $Z_\\uparrow Z_\\uparrow$(全種類)", (d.observable == "ZZ up-up nb"), 2, "^")]
xs = [("1 - global_fid", "$1-F$(大域的)", "(a) 大域的な忠実度"),
      ("1 - F_supp", "$1-F_A$(部分系 $A$)", "(b) 局所的な忠実度"),
      ("2*D_supp", "$2D_A$(部分系 $A$)", "(c) 局所的なトレース距離")]
fig, ax = plt.subplots(1, 3, figsize=(7.4, 3.2), constrained_layout=True)
for j, (expr, xl, ttl) in enumerate(xs):
    xv = d.eval(expr).clip(lower=1e-9)
    for lab, m, ci, mk in groups:
        ax[j].scatter(xv[m], d.absD[m], s=7, marker=mk, color=C[ci], alpha=0.55, linewidths=0, label=lab)
    ax[j].set_xscale("log"); ax[j].set_yscale("log")
    ax[j].set_xlim(1e-9, 3); ax[j].set_ylim(1e-9, 3)
    ax[j].set_xlabel(xl); ax[j].set_title(ttl, loc="left", fontsize=9)
ax[0].set_ylabel("期待値誤差 $|\\Delta|$")
ax[2].plot([1e-9, 3], [1e-9, 3], "-", color=INK2, lw=0.8, label="$|\\Delta|=2D_A$")
xx = np.logspace(-9, 0, 200)
for j in (0, 1):
    ax[j].plot(xx, 2*np.sqrt(xx), "--", color=INK2, lw=0.8, label="忠実度による上界 $2\\sqrt{1-F}$、$2\\sqrt{1-F_A}$")
h, l = ax[2].get_legend_handles_labels()
h0, l0 = ax[0].get_legend_handles_labels(); h.append(h0[-1]); l.append(l0[-1])
fig.legend(h, l, loc="outside lower center", ncol=3, fontsize=8, markerscale=2)
fig.savefig("thesis/figures/fig_indicators_1d.png", dpi=300)

# ================= fig_priors_U =================
out = open("crm_varsym_compare_1d.out").read()
blockA = out.split("[A]")[1].split("\n[")[0]
med = {}
cur = None
for line in blockA.splitlines():
    t = line.strip()
    if t in ("オンサイト ZZ", "隣接 Z↑Z↑", "単一サイト Z↑", "二重占有 4項"):
        cur = t; continue
    mU = re.match(r"U=\s*([\d.]+):", t)
    if mU: U = float(mU.group(1))
    for lab, val in re.findall(r"(UHF-sym|UHF|変分χ\d+-sym|変分χ\d+)\s+([\d.]+)\[", t):
        med[(cur, U, lab)] = float(val)
Us = [2.0, 4.0, 8.0, 12.0]
def edmed(obs, prior, col="G"):
    t = d[(d.observable == obs) & (d.prior == prior)]
    return [t[t.U == U][col].median() for U in Us]
fig, ax = plt.subplots(1, 2, figsize=(6.6, 3.2), constrained_layout=True)
for j, (obs_ed, obs_out, ttl) in enumerate([("ZZ onsite", "オンサイト ZZ", "(a) オンサイト $Z_\\uparrow Z_\\downarrow$(電荷)"),
                                           ("ZZ up-up nb", "隣接 Z↑Z↑", "(b) 隣接 $Z_\\uparrow Z_\\uparrow$(スピン)")]):
    a = ax[j]
    a.plot(Us, edmed(obs_ed, "UHF", "G_max"), ":", color=INK2, lw=1.0, label="上限値 $G_{\\max}$")
    a.plot(Us, edmed(obs_ed, "UHF"), linestyle=LS[0], marker=MK[0], color=C[0], lw=1.5, ms=4.5, label="UHF")
    a.plot(Us, [med[(obs_out, U, "UHF-sym")] for U in Us], linestyle=LS[1], marker=MK[1], color=C[1], lw=1.5, ms=4.5, label="UHF-sym")
    a.plot(Us, edmed(obs_ed, "chi4"), linestyle=LS[2], marker=MK[2], color=C[2], lw=1.5, ms=4.5, label="切断 MPS($\\chi=4$)")
    a.plot(Us, [med[(obs_out, U, "変分χ8")] for U in Us], linestyle=LS[3], marker=MK[3], color=C[3], lw=1.5, ms=4.5, label="変分 MPS($\\chi=8$)")
    a.axhline(1, color=INK2, lw=0.6)
    a.set_yscale("log"); a.set_xticks(Us, [f"{U:g}" for U in Us])
    a.set_xlabel("$U/t$"); a.set_ylabel("分散低減率 $G$(14 系の中央値)")
    a.set_title(ttl, loc="left", fontsize=9)
h, l = ax[0].get_legend_handles_labels()
fig.legend(h, l, loc="outside lower center", ncol=5, fontsize=8)
fig.savefig("thesis/figures/fig_priors_U_1d.png", dpi=300)
for obs in ("オンサイト ZZ", "隣接 Z↑Z↑"):
    print(obs, {U: (med[(obs, U, "UHF-sym")], med[(obs, U, "変分χ8")]) for U in Us})
print("saved fig_indicators_1d.png, fig_priors_U_1d.png")
