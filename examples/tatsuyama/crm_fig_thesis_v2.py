"""
修士論文(章立て変更後)の図を作る。crm_fig_locality_exact.py と同じデータから、
用語を「近似参照状態」「分散低減率」にそろえ、節ごとに 2 枚に分けて描く。
  fig_nm.png     : 分散低減率 G と 1 設定あたりのショット数 n_m(L=8、U=4)。線は厳密な式、点はモンテカルロ。
                   点線は近似参照状態が完全なときの上限(天井)G_max。第 3.1 節。
  fig_global.png : (a) 切断 MPS の大域的な忠実度 F と系の長さ L、(b) 分散低減率 G と L。第 3.2 節。
忠実度と分散低減率は尺度の違う量なので、2 本の縦軸で重ねず別の図にする。
配色は dataviz の既定パレットの slot 1〜4 を固定順で使い、線種とマーカーでも系列を区別する。
"""
import csv
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams.update({
    "font.family": ["Hiragino Sans", "Hiragino Kaku Gothic Pro", "sans-serif"],
    "font.size": 9, "axes.linewidth": 0.6, "axes.edgecolor": "#52514e",
    "axes.labelcolor": "#0b0b0b", "xtick.color": "#52514e", "ytick.color": "#52514e",
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.grid": True, "grid.color": "#e4e3df", "grid.linewidth": 0.5,
    "legend.frameon": False, "figure.facecolor": "white", "axes.facecolor": "white",
})
C = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100"]
MK = ["o", "s", "^", "D"]; LS = ["-", "--", "-.", ":"]

rows = list(csv.DictReader(open("crm_mps_scaling_results.tsv"), delimiter="\t"))
def get(L, chi, obs, col):
    for r in rows:
        if int(r["L"]) == L and int(r["chi_prior"]) == chi and r["observable"] == obs:
            return float(r[col])
Ls = [8, 16, 32]

# ---------------- fig_global ----------------
fig, ax = plt.subplots(1, 2, figsize=(6.0, 3.3), constrained_layout=True)
for k, chi in enumerate([2, 4, 8]):
    F = [get(L, chi, "ZZ onsite(i0)", "prior_fid") for L in Ls]
    ax[0].plot(Ls, F, LS[k], marker=MK[k], color=C[k], lw=1.5, ms=5, label=f"$\\chi_p={chi}$")
ax[0].set_xscale("log", base=2); ax[0].set_yscale("log")
ax[0].set_xticks(Ls, [str(L) for L in Ls]); ax[0].set_xlabel("系の長さ $L$")
ax[0].set_ylabel("大域的な忠実度 $F$")
ax[0].set_title("(a) 近似参照状態の大域的な忠実度", loc="left", fontsize=9)
ax[0].legend(fontsize=7, loc="upper center", bbox_to_anchor=(0.5, -0.25), ncol=3)

series = [("ZZ onsite(i0)", 16, "オンサイト $ZZ$($\\chi_p=16$)"),
          ("ZZ up-up r=1", 2, "隣接 $Z_\\uparrow Z_\\uparrow$($\\chi_p=2$)"),
          ("SzSz r=1", 2, "隣接 $S^zS^z$($\\chi_p=2$)"),
          ("DoubleOcc(i0)", 16, "二重占有($\\chi_p=16$)")]
for k, (obs, chi, lab) in enumerate(series):
    G = [get(L, chi, obs, "G_exact") for L in Ls]
    ax[1].plot(Ls, G, LS[k], marker=MK[k], color=C[k], lw=1.5, ms=5, label=lab)
ax[1].set_xscale("log", base=2); ax[1].set_yscale("log")
ax[1].set_xticks(Ls, [str(L) for L in Ls]); ax[1].set_xlabel("系の長さ $L$")
ax[1].set_ylabel("分散低減率 $G$($n_m=100$)")
ax[1].set_title("(b) 分散低減率は $L$ によらない", loc="left", fontsize=9)
ax[1].set_ylim(4, 90); ax[1].legend(fontsize=7, loc="upper center", bbox_to_anchor=(0.5, -0.25), ncol=1)
fig.savefig("thesis/figures/fig_global.png", dpi=300)

# ---------------- fig_nm ----------------
nmr = list(csv.DictReader(open("crm_sweep_nm.tsv"), delimiter="\t"))
def nrep(nm): return 50 if nm >= 1000 else (400 if nm <= 3 else 100)
def gain(x, d, nA, nm):
    K = 3.0**nA - 1; vs = 3.0**nA*(1 - x*x)/nm
    return (K*x*x + vs)/(K*d*d + vs)
nmc = np.logspace(0, 3, 200)
fig, a = plt.subplots(1, 1, figsize=(3.9, 3.5), constrained_layout=True)
for k, (obs, chi, lab) in enumerate([("ZZ onsite(i0)", 32, "オンサイト $Z_\\uparrow Z_\\downarrow$($\\chi_p=32$)"),
                                      ("ZZ onsite(i0)", 4, "オンサイト $Z_\\uparrow Z_\\downarrow$($\\chi_p=4$)"),
                                      ("ZZ up-up r=1", 32, "隣接 $Z_\\uparrow Z_\\uparrow$($\\chi_p=32$)")]):
    sel = [r for r in nmr if r["observable"] == obs and int(r["chi_prior"]) == chi]
    x, d = float(sel[0]["true"]), float(sel[0]["Delta"])
    a.plot(nmc, gain(x, d, 2, nmc), LS[k], color=C[k], lw=1.5, label=lab)
    if k == 0:
        a.plot(nmc, gain(x, 0.0, 2, nmc), ":", color="#52514e", lw=1.0, label="上限値 $G_{\\max}$(オンサイト $Z_\\uparrow Z_\\downarrow$)")
    nm = np.array([int(r["nm"]) for r in sel]); ge = np.array([float(r["G_emp"]) for r in sel])
    # 誤差棒は掲載しない。sqrt(4/(n_rep-1)) は標準・CRM の推定量が独立で正規分布に従う場合の近似で、
    # 実際は同一データから計算するため相関があり、点ごとに過大にも過小にもなる(thesis/review_fig31.md)。
    a.plot(nm, ge, MK[k], color=C[k], ms=4, mfc="white", mew=1.2)
    for m in (1, 10, 100, 1000):
        print(f"{lab:40s} nm={m:5d} G={gain(x, d, 2, m):8.2f} Gmax={gain(x, 0.0, 2, m):8.2f} x={x:.4f} Delta={d:.2e}")
a.set_xscale("log"); a.set_yscale("log")
a.set_xlabel("1 設定あたりのショット数 $n_m$"); a.set_ylabel("分散低減率 $G$($L=8$、$U=4$)")
a.legend(fontsize=7, loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=1)
fig.savefig("thesis/figures/fig_nm.png", dpi=300)
print("saved thesis/figures/fig_global.png, thesis/figures/fig_nm.png")
